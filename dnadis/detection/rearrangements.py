#!/usr/bin/env python3
"""
Rearrangement detection module for dnadis.

Classifies structural variants (translocations, inversions, fusions,
fissions) per contig from macro_block alignment evidence.  All detection is pure Python
analysis of existing macro_block data — no external tools are required.

Detection inherits the pipeline's existing macro_block minimum span
(controlled by --min-synteny-span, default 50 kb).  Any macro_block that
survived chain parsing is already credible alignment evidence.  Confidence
tiers describe trust in the biological interpretation, not the alignment
quality.
"""
from __future__ import annotations

import re
from bisect import bisect_left, bisect_right
from collections import defaultdict
from typing import Callable, Dict, List, Optional, Set, Tuple

from dnadis.models import RearrangementCall
from dnadis.utils.io_utils import merge_intervals
from dnadis.utils.reference_utils import (
    get_min_nuclear_chrom_length,
    is_nuclear_chromosome,
    is_sex_chromosome,
    normalize_organelle_id,
    split_chrom_subgenome,
)
from dnadis.utils.logging_config import get_logger

logger = get_logger("rearrangements")

# Minimum off-target query span (bp) to consider as translocation evidence.
# Span here is genomic (qend - qstart, merged across chains); in protein mode
# this is inflated by introns, so it is paired with the union/gene/segment
# gates below to require real aligned content.
_MIN_OFF_TARGET_SPAN_BP = 50_000
# A run's reference bp must be at least this fraction of its query bp, on
# the run partner, both over its chains' ranges and over their alignment
# blocks (_clears_ref_span).  Copies of one short reference repeat (a
# satellite array or retrotransposon the reference holds a few kb of, with
# minimizers unique there) chain into runs of 0.07-5 Mb on a query that
# assembles the array, over 10-35 kb of reference.  A single-copy segment
# covers about as much reference as query, whatever its divergence; a
# tandem duplicate made after the move sits at 0.5 and passes (copies apart
# on the query fail the chain-range measure).
_MIN_REF_SPAN_RATIO = 0.5
# Minimum aligned content (sum of chain union_bp) on the off-target reference.
# Guards against single intron-spanning protein hits whose qspan_bp is large
# but whose actual matched/aligned content is tiny.
_MIN_OFF_TARGET_UNION_BP = 10_000
# Minimum number of distinct genes (summed gene_count across off-target chains)
# required to call a translocation.  Single- or two-gene off-target evidence
# is too thin to support a structural-variant interpretation.
_MIN_OFF_TARGET_GENES = 3
# Minimum number of underlying segments (summed n_segments across off-target
# chains).  Genuine arm-scale evidence produces many segments.
_MIN_OFF_TARGET_SEGMENTS = 3
# Whole-arm terminal test: off-target evidence must start (5') or end (3')
# within this distance of the contig terminus.  Capped at an absolute distance
# so long chromosome-scale contigs do not get a multi-Mb permissive window,
# and floored at a small fraction so short contigs are not over-constrained.
_TERMINAL_MAX_DISTANCE_BP = 100_000
_TERMINAL_MAX_FRACTION = 0.02
# Minimum span (bp) for high-confidence calls.
_HIGH_CONFIDENCE_SPAN_BP = 1_000_000
# Fusions (``_detect_fusions``).  Each nuclear chromosome on the contig
# has a *side*: its runs (``_cluster_along_query``) of at least this
# fraction of its largest run.  On a repeat-rich genome one chromosome
# aligns as a few runs of 10-95 Mb, split where repeat-dense stretches
# break the density floor.
_FUSION_SIDE_RUN_FRAC = 0.10
# The assigned chromosome's side and the partner's may overlap along the
# contig by at most this fraction of the shorter side's extent.  Protein
# mode homeolog sides interleave along the whole contig (overlap ~1.0), as
# do a chromosome and a segment inserted into it.  The same fraction of
# the other side's span bounds a chromosome's runs on the far side of the
# junction.
_FUSION_MAX_OVERLAP = 0.10
# Runs of other nuclear chromosomes inside a side's extent may cover at most
# this fraction of the side's own span.  Inside the sides of the called
# fusions they cover <= 10%; a side that reaches over a third chromosome's
# segment is not one chromosome.  In protein mode runs to a homeolog of the
# side's chromosome do not count (best hits switch between homeologs).
_FUSION_MAX_OTHER_FRAC = 0.25
# The two sides together must span at least this fraction of the contig,
# so each reaches toward one end and they meet at one junction.  Called
# fusions span 0.71-1.0 of the contig; a third chromosome between the two
# sides, or a long stretch beyond one of them, leaves less.
_FUSION_MIN_FILL = 0.67
# A side's reference footprint (merged reference intervals) must be at
# least this fraction of its contig span.  Sides of >= 300 kb on
# chromosome contigs have a median ratio of 0.97-1.0 (5th percentile
# 0.56-0.81); on rDNA contigs, whose arrays align to a few tens of kb of
# reference, the median is 0.08-0.25.
_FUSION_MIN_REF_RATIO = 0.25
# A side is chromosome-scale when the reference positions at its two ends
# lie at least this fraction of the reference chromosome apart.  It joins
# at a chromosome end when the reference position at the junction lies
# within ``_FUSION_REF_END_FRAC`` of one end of the chromosome, nearer to
# it than the side's outer end.  A side that is neither joins the other
# inside its chromosome: an exchange of chromosome segments, which the
# translocation calls report.  Chromosome-scale sides of the called
# fusions span 0.56-0.85 of their chromosome; the sides of rejected
# segment exchanges, at most 0.46.
_FUSION_CHROM_SCALE_FRAC = 0.50
_FUSION_REF_END_FRAC = 0.05
# Reference sequences that never count as a fusion chromosome: organelles,
# and unplaced or unlocalized sequences recognised by name (chrUn_*,
# *_random, scaffold_*, contig/tig names, alternate loci) or, when the
# reference has chromosomes matching a nuclear pattern, by length (shorter
# than this fraction of the smallest autosome among them).  Other names
# count, so Roman-numbered and linkage-group names do too; sex chromosomes
# (chrX, chrZ) match a nuclear pattern.
_UNPLACED_REF_RE = re.compile(
    r"(?:^|[_.|-])(?:chr)?(?:un|unknown|unk|unplaced|unlocalized|unloc|random|scaffold"
    r"|scaf|contig|ctg|tig|utg|ptg|alt|fix|decoy)(?:$|[_.|-]|\d)"
    r"|^(?:NW|NT)_",
    re.IGNORECASE,
)
_FUSION_MIN_UNPATTERNED_FRAC = 0.5
# A side is one collinear segment only when the reference distance between
# its two end positions is at most this multiple of its extent on the
# contig.  The ratio follows the chromosome-size ratio between reference and
# assembly, not divergence: a chromosome contig's own side has a median of
# 0.7-1.0 per assembly against references of its own species, section or
# genus, and 2.1-2.3 for an assembly from another genus whose chromosomes
# are about half the reference's size (own sides up to 3.1, and fusion
# sides up to 2.5).  The one fusion side of scattered blocks in these sets,
# 60 kb of contig whose ends lie 17 Mb apart on the reference, had ~99.
# A fixed limit covers references with chromosomes up to about three times
# the assembly's.
_FUSION_MAX_REF_STRETCH = 5.0
# Fraction of a side's aligned bp, nearest one of its ends, whose weighted
# median reference position is taken as the reference position at that end.
# Repeat-copy blocks inside a side align anywhere on the chromosome, so the
# first and last block alone can sit far from where the side starts or ends.
_FUSION_END_WINDOW_FRAC = 0.10
# Off-target (and inverted) blocks are grouped into runs along the query
# (``_cluster_along_query``), and each run is sized, gated and scored on its
# own.  Summing all blocks to one reference anywhere on a contig adds up
# scattered repeat-copy hits: on repeat-rich genomes a few hundred short
# hits spread over 100+ Mb pass 1 Mb with no segment behind them.
#
# Join gap: between neighbouring blocks of contiguous evidence (query
# extent <= 5x the aligned span), 85-95% of gaps are <= 500 kb; between
# scattered hits on repeat-rich genomes, three quarters are longer.
# Segments of several Mb that align as pieces of a few hundred kb with
# 300-500 kb between them stay whole at 500 kb and split at 200-300 kb.
_CLUSTER_MAX_GAP_BP = 500_000
# Density floor: no join may leave less than this fraction of a run's query
# extent aligned (extent <= 5x the aligned span), so short hits a few
# hundred kb apart do not chain into one run.  Off-target segments > 1 Mb
# on a less repetitive genome have density >= 0.57 (5th percentile); a
# floor of 0.33 already splits multi-Mb segments of density 0.5-0.6 that
# recur across assemblies, because joins are tested piece by piece.  The
# floor holds for the run so far, so in nucleotide mode sparse ends are
# split off afterwards (_trim_sparse_ends).  Testing each join on its own
# gap instead splits multi-Mb segments bridged by small hits.
_MIN_RUN_DENSITY = 0.2
# A gap ends a run when sequence aligned elsewhere on the contig (its own
# reference or a third one) covers >= this fraction of it (and >= 50 kb):
# the contig returns to other sequence between two separate segments.
# Inside off-target segments > 1 Mb, such sequence fills <= 7% of gaps
# (90th percentile); in protein mode, off-target hits to a homeolog lie
# between the contig's own chains, which fill a median 40% of the gaps.
_GAP_MAX_OTHER_FRACTION = 0.25

# Assembly artifacts that can mimic each rearrangement type
_MISASSEMBLY_MIMICS = {
    "reciprocal_translocation": (
        "Misjoins in both contigs at a shared repetitive or homologous region, "
        "or scaffolding errors joining wrong chromosome arms"
    ),
    "whole_arm_translocation": (
        "Scaffolding misjoin at a single breakpoint, typically at a repeat-rich "
        "region (centromere, rDNA, subtelomere)"
    ),
    "translocation": (
        "Collapsed segmental duplication placed on the wrong contig, or a "
        "misassembled repeat-mediated insertion"
    ),
    "inversion": (
        "Misassembly at inverted repeat boundaries or an uncorrected chimeric "
        "read spanning an inversion"
    ),
    "fusion": (
        "Scaffolding error joining two chromosomes end-to-end, especially if "
        "both lack telomeres at the join"
    ),
    "fission": (
        "Assembly break inside an interstitial telomeric repeat array whose "
        "two halves point outward (head-to-head, as left by an ancestral "
        "fusion), so that both new contig ends read as telomeres"
    ),
}


def _block_bounds(blocks: List[dict]) -> Tuple[int, int, int, int]:
    """Return (q_min, q_max, r_min, r_max) for a list of block dicts."""
    return (
        min(b["qstart"] for b in blocks),
        max(b["qend"] for b in blocks),
        min(b["ref_start"] for b in blocks),
        max(b["ref_end"] for b in blocks),
    )


def _ref_query_bp(blocks: List[dict]) -> Optional[Tuple[int, int, int, int]]:
    """Reference and query bp of *blocks* on their run partner
    (``_run_partner``): (reference, query) over the merged chain ranges
    (``ref_start``-``ref_end``, ``qstart``-``qend``), then (reference,
    query) over the merged intervals of the chains' alignment blocks.
    None when no block carries reference coordinates (17-field rows).

    Only the partner's blocks count: in protein mode a run holds
    homeologs (``_partner_key``), and a stretch aligned to two of them
    would count its reference twice.
    """
    with_ref = [b for b in blocks if b["ref_ivs"]]
    if not with_ref:
        return None
    partner = _run_partner(with_ref)
    own = [b for b in with_ref if b["ref_id"] == partner]

    def bp(intervals):
        return merge_intervals(intervals)[1]

    return (
        bp([(b["ref_start"], b["ref_end"]) for b in own]),
        bp([(b["qstart"], b["qend"]) for b in own]),
        bp([iv for b in own for iv in b["ref_ivs"]]),
        bp([iv for b in own for iv in b["query_ivs"]]),
    )


def clears_ref_span(ref_bp: int, query_bp: int) -> bool:
    """Whether *ref_bp* of reference is at least ``_MIN_REF_SPAN_RATIO`` of
    *query_bp*: copies of a short reference repeat pile onto a few kb of
    reference, a single-copy segment covers about as much reference as
    query.  Also used for the runs of ``dnadis misjoin``
    (``misjoin/junctions.py``)."""
    return ref_bp >= _MIN_REF_SPAN_RATIO * query_bp


def _clears_ref_span(blocks: List[dict]) -> bool:
    """Whether *blocks* cover at least ``_MIN_REF_SPAN_RATIO`` as much
    reference as query, over both their chain ranges and their alignment
    blocks (``_ref_query_bp``), or the reference is unknown.

    Each measure misses repeat copies the other rejects.  Chain ranges
    are density-blind on both sides, so copies aligned sparsely along the
    query over a short stretch of reference fail them even when each copy
    lands on another part of that stretch; but a chain can join copies
    whose hits lie megabases apart on the reference, and its reference
    range then spans them all.  Alignment blocks count only the reference
    the hits cover.
    """
    bp = _ref_query_bp(blocks)
    if bp is None:
        return True
    ref_range, query_range, ref_aligned, query_aligned = bp
    return clears_ref_span(ref_range, query_range) and clears_ref_span(ref_aligned, query_aligned)


def _union_query_span(blocks: List[dict]) -> int:
    """Return the merged (non-overlapping) query span of a list of blocks."""
    _, total = merge_intervals([(b["qstart"], b["qend"]) for b in blocks])
    return total


class _QueryCoverage:
    """Merged query intervals with fast aligned-bp lookups over a window."""

    def __init__(self, intervals: List[Tuple[int, int]]) -> None:
        merged, _ = merge_intervals(intervals)
        self.starts = [s for s, _ in merged]
        self.ends = [e for _, e in merged]
        self.cum = [0]
        for s, e in merged:
            self.cum.append(self.cum[-1] + (e - s))

    def bp(self, a: int, b: int) -> int:
        """Aligned bp within [a, b)."""
        if b <= a or not self.starts:
            return 0
        i = bisect_right(self.ends, a)        # first interval ending after a
        j = bisect_left(self.starts, b)       # first interval starting at/after b
        if i >= j:
            return 0
        total = self.cum[j] - self.cum[i]
        total -= max(0, a - self.starts[i])
        total -= max(0, self.ends[j - 1] - b)
        return total


def _gap_holds_other_sequence(other: Optional[_QueryCoverage],
                              a: int, b: int) -> bool:
    """True when [a, b) holds enough sequence aligned elsewhere to end a run."""
    if other is None or b - a < _MIN_OFF_TARGET_SPAN_BP:
        return False
    bp = other.bp(a, b)
    return (bp >= _MIN_OFF_TARGET_SPAN_BP
            and bp >= _GAP_MAX_OTHER_FRACTION * (b - a))


def _cluster_along_query(
    blocks: List[dict],
    other: Optional[_QueryCoverage] = None,
    trim_sparse_ends: bool = True,
) -> List[List[dict]]:
    """Group blocks into runs along the query.

    A block joins the run before it when the gap is at most
    ``_CLUSTER_MAX_GAP_BP``.  Two runs then also join, with any runs between
    them, when the gap is no longer than the merged query span of either
    run, so a long segment broken by a centromere or another unaligned
    stretch (with small hits inside it) stays one run.  No join may leave
    less than ``_MIN_RUN_DENSITY`` of the run's query extent aligned, or
    cross a gap holding sequence aligned elsewhere on the contig
    (``other``; see ``_GAP_MAX_OTHER_FRACTION``).  The floor is tested on
    the whole run, so with ``trim_sparse_ends`` sparse ends are then split
    off (``_trim_sparse_ends``): a dense segment does not carry scattered
    hits beyond it.  Protein mode leaves trimming out: its blocks are gene
    chains a few genes long, with gene-poor stretches between them even at
    a segment's ends, and there the contig's own genes between scattered
    hits end a run instead (``other``).

    Returns the runs in query order, each sorted by ``qstart``.
    """
    clusters: List[List[dict]] = []
    run_start = run_end = run_bp = 0
    for b in sorted(blocks, key=lambda x: (x["qstart"], x["qend"])):
        if clusters:
            gap = b["qstart"] - run_end
            new_end = max(run_end, b["qend"])
            new_bp = run_bp + max(0, b["qend"] - max(b["qstart"], run_end))
            if gap <= 0:
                clusters[-1].append(b)
                run_end, run_bp = new_end, new_bp
                continue
            if (
                gap <= _CLUSTER_MAX_GAP_BP
                and new_bp >= _MIN_RUN_DENSITY * (new_end - run_start)
                and not _gap_holds_other_sequence(other, run_end, b["qstart"])
            ):
                clusters[-1].append(b)
                run_end, run_bp = new_end, new_bp
                continue
        clusters.append([b])
        run_start, run_end, run_bp = b["qstart"], b["qend"], b["qend"] - b["qstart"]

    # Join run i with the furthest run j whose gap from i is no longer than
    # the span of either; runs lying between them are absorbed.
    merged = True
    while merged and len(clusters) > 1:
        merged = False
        spans = [_union_query_span(c) for c in clusters]
        starts = [c[0]["qstart"] for c in clusters]
        ends = [max(b["qend"] for b in c) for c in clusters]
        out: List[List[dict]] = []
        i = 0
        while i < len(clusters):
            k = i
            bp = spans[i]
            for j in range(i + 1, len(clusters)):
                gap = starts[j] - ends[i]
                if gap > spans[i]:
                    break
                bp += spans[j]
                if (
                    gap <= spans[j]
                    and bp >= _MIN_RUN_DENSITY * (ends[j] - starts[i])
                    and not _gap_holds_other_sequence(other, ends[i], starts[j])
                ):
                    k = j
            if k > i:
                merged = True
            out.append([b for c in clusters[i:k + 1] for b in c])
            i = k + 1
        clusters = out
    if trim_sparse_ends:
        clusters = [piece for c in clusters for piece in _trim_sparse_ends(c)]
    return clusters


def _trim_sparse_ends(run: List[dict]) -> List[List[dict]]:
    """Split off sparse stretches at either end of a run.

    An end interval (merged blocks) whose span is less than
    ``_MIN_RUN_DENSITY`` of its span plus the gap to its neighbour, and
    less than ``_MIN_RUN_DENSITY`` of the rest of the run, is split off as
    a run of its own, repeatedly, so a dense segment does not carry
    scattered hits beyond it.  Small events of a few similar pieces stay
    whole.  Gaps inside the run are left alone: pieces
    of a few hundred kb with small hits between them stay one segment.
    """
    if len(run) < 2:
        return [run]
    blocks = sorted(run, key=lambda x: (x["qstart"], x["qend"]))
    # Merged intervals with their blocks
    ivs: List[List] = []
    for b in blocks:
        if ivs and b["qstart"] <= ivs[-1][1]:
            ivs[-1][1] = max(ivs[-1][1], b["qend"])
            ivs[-1][2].append(b)
        else:
            ivs.append([b["qstart"], b["qend"], [b]])

    core_bp = sum(iv[1] - iv[0] for iv in ivs)

    def sparse(iv, gap):
        span = iv[1] - iv[0]
        return (span < _MIN_RUN_DENSITY * (span + gap)
                and span < _MIN_RUN_DENSITY * (core_bp - span))

    head: List[List[dict]] = []
    tail: List[List[dict]] = []
    while len(ivs) > 1 and sparse(ivs[-1], ivs[-1][0] - ivs[-2][1]):
        core_bp -= ivs[-1][1] - ivs[-1][0]
        tail.append(ivs.pop()[2])
    while len(ivs) > 1 and sparse(ivs[0], ivs[1][0] - ivs[0][1]):
        core_bp -= ivs[0][1] - ivs[0][0]
        head.append(ivs.pop(0)[2])
    core = [b for iv in ivs for b in iv[2]]
    return head + [core] + tail[::-1]


def _passing_runs(runs: List[List[dict]], *,
                  ref_span_gate: bool = True) -> List[List[dict]]:
    """Runs that clear the query span (``_MIN_OFF_TARGET_SPAN_BP``) and
    aligned content (``_MIN_OFF_TARGET_UNION_BP``) gates and, with
    ``ref_span_gate``, the reference span gate (``_clears_ref_span``).

    Fusion sides leave the reference gate out: they have their own, the
    reference footprint (chain ranges) as a fraction of the contig span
    (``_FUSION_MIN_REF_RATIO``), which rejects repeat-copy runs over a
    short stretch of reference but not a chain joining distant hits.
    """
    return [
        r for r in runs
        if _union_query_span(r) >= _MIN_OFF_TARGET_SPAN_BP
        and sum(b["union_bp"] for b in r) >= _MIN_OFF_TARGET_UNION_BP
        and (not ref_span_gate or _clears_ref_span(r))
    ]


# ---------------------------------------------------------------------------
# Helper: unpack a macro_block row tuple
# ---------------------------------------------------------------------------

def _unpack_row(row: Tuple) -> dict:
    """Unpack a macro_block_rows tuple into a labelled dict.

    Supports both 17-field (legacy) and 19-field (with ref_start/ref_end)
    tuple formats.
    """
    if len(row) >= 19:
        (
            contig, contig_len, ref_id, chrom_id, subgenome, strand, chain_id,
            qstart, qend, qspan_bp, union_bp, matches, aln_len, identity,
            score, n_segments, gene_count_chain, ref_start, ref_end,
        ) = row[:19]
    else:
        (
            contig, contig_len, ref_id, chrom_id, subgenome, strand, chain_id,
            qstart, qend, qspan_bp, union_bp, matches, aln_len, identity,
            score, n_segments, gene_count_chain,
        ) = row[:17]
        ref_start = 0
        ref_end = 0
    qstart, qend = int(qstart), int(qend)
    ref_start = int(ref_start) if ref_start != "" else 0
    ref_end = int(ref_end) if ref_end != "" else 0
    # Merged alignment-block intervals (chain parsing appends them after
    # the TSV columns); rows without them fall back to the chain ranges.
    if len(row) >= 21:
        ref_ivs, query_ivs = list(row[19]), list(row[20])
    else:
        ref_ivs = [(ref_start, ref_end)] if ref_end > ref_start else []
        query_ivs = [(qstart, qend)]
    return {
        "contig": contig,
        "contig_len": int(contig_len),
        "ref_id": ref_id,
        "strand": strand,
        "qstart": qstart,
        "qend": qend,
        "qspan_bp": int(qspan_bp),
        "union_bp": int(union_bp),
        "ref_start": ref_start,
        "ref_end": ref_end,
        "ref_ivs": ref_ivs,
        "query_ivs": query_ivs,
        "score": float(score),
        "identity": float(identity),
        "n_segments": int(n_segments) if n_segments != "" else 0,
        "gene_count_chain": int(gene_count_chain) if gene_count_chain != "" else 0,
    }


# ---------------------------------------------------------------------------
# Confidence scoring
# ---------------------------------------------------------------------------

def _is_homeolog(ref_a: str, ref_b: str) -> bool:
    """True for two nuclear chromosomes with one chromosome number and
    different subgenomes (chr5A / chr5B).  Never true with a reference
    that has no subgenome suffixes."""
    return (
        ref_a != ref_b
        and is_nuclear_chromosome(ref_a)
        and is_nuclear_chromosome(ref_b)
        and split_chrom_subgenome(ref_a)[0] == split_chrom_subgenome(ref_b)[0]
    )


def _is_gametolog(ref_a: str, ref_b: str) -> bool:
    """True for two different sex chromosomes (chrX / chrY, chrZ / chrW).
    Their pseudoautosomal regions are one sequence, and other gametologous
    stretches (on chrY, those transposed from chrX) are nearly identical,
    so a contig of either aligns to both there."""
    return ref_a != ref_b and is_sex_chromosome(ref_a) and is_sex_chromosome(ref_b)


def _partner_key(ref_id: str, synteny_mode: str) -> str:
    """Key under which off-target blocks are grouped into runs.

    In protein mode, homeologs share one key (their chromosome number):
    a protein aligns about equally well to both, so best hits inside one
    moved segment alternate between them.  Otherwise each reference is
    its own key.
    """
    if synteny_mode == "protein" and is_nuclear_chromosome(ref_id):
        return split_chrom_subgenome(ref_id)[0]
    return ref_id


def _run_partner(blocks: List[dict]) -> str:
    """Reference with the most aligned bp (``union_bp``) in a run."""
    aligned: Dict[str, int] = defaultdict(int)
    for b in blocks:
        aligned[b["ref_id"]] += b["union_bp"]
    return max(sorted(aligned), key=lambda r: aligned[r])


def _best_hit_alternate(ref_id: str, run_ref: str, assigned_ref: str,
                        synteny_mode: str) -> bool:
    """True when, in protein mode, blocks to ``ref_id`` inside a run to
    ``run_ref`` are best hits alternating between homeologs rather than
    other sequence: ``ref_id`` is a homeolog of ``run_ref``.  The assigned
    chromosome always counts as other sequence (the contig returning to its
    own chromosome).  Used for inversion runs on the assigned chromosome
    and for fusion sides (``_fusion_runs``)."""
    return (
        synteny_mode == "protein"
        and ref_id != assigned_ref
        and _is_homeolog(ref_id, run_ref)
    )


def _score_confidence(span_bp: int, *, reciprocal: bool = False,
                      collinear: bool = False) -> str:
    """Assign confidence level for a rearrangement call.

    Rules (from the plan):
    - high: >1 Mb AND (reciprocal or collinear)
    - medium: 50 kb–1 Mb if reciprocal/collinear, OR >1 Mb but one-sided
    - low: everything else (near threshold or ambiguous)
    """
    if span_bp > _HIGH_CONFIDENCE_SPAN_BP:
        if reciprocal or collinear:
            return "high"
        return "medium"
    if span_bp >= _MIN_OFF_TARGET_SPAN_BP:
        if reciprocal or collinear:
            return "medium"
    return "low"


# ---------------------------------------------------------------------------
# Per-contig translocation detection
# ---------------------------------------------------------------------------

def _detect_translocations(
    contig: str,
    contig_len: int,
    assigned_ref: str,
    runs_by_ref: Dict[str, List[List[dict]]],
    reciprocal_partners: Set[str],
    synteny_mode: str = "protein",
) -> List[RearrangementCall]:
    """Detect translocation events for a single contig.

    ``runs_by_ref`` holds, per off-target partner key (``_partner_key``),
    the blocks grouped into runs along the query (``_cluster_along_query``).
    In protein mode one key holds all homeologs of a chromosome number, so
    a moved segment whose best hits alternate between homeologs is one run,
    reported against the homeolog with the most aligned bp.  Each run is one
    candidate call, with its own span, query/reference coordinates and
    confidence.  Each run must clear:
    - genomic span (``_MIN_OFF_TARGET_SPAN_BP``)
    - aligned content / union_bp (``_MIN_OFF_TARGET_UNION_BP``)
    - reference bp >= ``_MIN_REF_SPAN_RATIO`` of the query bp, on the run
      partner, over chain ranges and over alignment blocks
      (``_clears_ref_span``): copies of a short reference repeat align
      along a long stretch of the query only

    In protein mode, two additional gates apply, summed over the runs to
    that reference that clear the span and union gates (a segment in a
    gene-poor region can split into runs of one or two genes each):
    - gene count (``_MIN_OFF_TARGET_GENES``) — single- or two-gene off-target
      evidence is too thin to support a structural-variant interpretation.
    - segment count (``_MIN_OFF_TARGET_SEGMENTS``) — guards against single
      intron-spanning protein hits whose qspan_bp is large but whose actual
      matched content is tiny.

    These gates are skipped in nucleotide mode.  Nucleotide-mode
    macro-blocks come from minimap2 PAF, which carries no gene IDs
    (chain_parsing sets ``gene_id=None`` for every block), so
    ``gene_count_chain`` is always 0 even when ``--ref-gff3`` is supplied
    (the GFF3 is used downstream for ref-side gene density only).
    Segment counts are also unreliable in nucleotide mode because a
    single perfect alignment can produce just one segment.  The
    ``union_bp`` gate alone provides strong evidence in nucleotide mode
    (10 kb of actual aligned sequence).

    For a run that clears the gates, classification is:
    - whole-arm if the run is anchored to one contig terminus and no other
      run to the same reference that clears the gates reaches the other
      terminus
    - reciprocal if the partner contig shows reciprocal off-target evidence
    - generic translocation otherwise

    In protein mode, a run to a homeolog of the assigned chromosome (same
    chromosome number, other subgenome) is at most ``low``.  In either mode,
    so is a run from one sex chromosome to the other (``_is_gametolog``):
    sequence the two share aligns to either, and which one it lands on says
    nothing about an exchange.
    """
    calls: List[RearrangementCall] = []

    terminal_threshold = min(
        _TERMINAL_MAX_DISTANCE_BP, int(contig_len * _TERMINAL_MAX_FRACTION)
    )
    apply_gene_segment_gates = synteny_mode == "protein"

    for key, runs in runs_by_ref.items():
        passing = _passing_runs(runs)
        if not passing:
            continue
        if apply_gene_segment_gates:
            total_genes = sum(b["gene_count_chain"] for r in passing for b in r)
            total_segments = sum(b["n_segments"] for r in passing for b in r)
            if (
                total_genes < _MIN_OFF_TARGET_GENES
                or total_segments < _MIN_OFF_TARGET_SEGMENTS
            ):
                continue
        group_refs = sorted({b["ref_id"] for r in passing for b in r})
        group_name = "/".join(group_refs)

        # Whole-arm test: a run must reach within terminal_threshold bp of
        # one contig terminus, and no run to the same reference may reach
        # the other terminus (XOR).
        bounds = [_block_bounds(r) for r in passing]
        ref_at_start = any(qb[0] < terminal_threshold for qb in bounds)
        ref_at_end = any(contig_len - qb[1] < terminal_threshold for qb in bounds)

        for blocks, (q_min, q_max, _, _) in zip(passing, bounds):
            total_span = _union_query_span(blocks)
            # Partner: the reference with the most aligned bp in the run
            # (in protein mode a run can hold several homeologs).
            ref_id = _run_partner(blocks)
            run_refs = sorted({b["ref_id"] for b in blocks})
            own = [b for b in blocks if b["ref_id"] == ref_id]
            r_min = min(b["ref_start"] for b in own)
            r_max = max(b["ref_end"] for b in own)
            strand = own[0]["strand"]

            is_reciprocal = ref_id in reciprocal_partners

            # A protein aligns about equally well to both homeologs, so in
            # protein mode a run to a homeolog of the assigned chromosome
            # is mostly best hits switching between them, not an exchange:
            # runs of 45-90 genes still align in nucleotide mode to the
            # contig's own chromosome.  Such runs stay low; nucleotide mode
            # separates homeologs by sequence identity.
            homeolog_cap = (
                apply_gene_segment_gates and _is_homeolog(assigned_ref, ref_id)
            )

            at_start = q_min < terminal_threshold
            at_end = (contig_len - q_max) < terminal_threshold
            is_terminal = (
                (at_start and not ref_at_end) or (at_end and not ref_at_start)
            )

            if is_reciprocal:
                rtype = "reciprocal_translocation"
                evidence = (f"Off-target blocks to {ref_id} ({total_span:,} bp) "
                            f"with reciprocal pattern from partner contig")
            elif is_terminal:
                rtype = "whole_arm_translocation"
                end_label = "5'" if at_start else "3'"
                evidence = (f"Terminal off-target blocks to {ref_id} at "
                            f"{end_label} end ({total_span:,} bp)")
            else:
                rtype = "translocation"
                evidence = (f"Off-target blocks to {ref_id} ({total_span:,} bp)")
            if len(run_refs) > 1:
                evidence += ("; partner homeologs not separated: "
                             + ", ".join(run_refs))
            if len(passing) > 1:
                evidence += (f"; 1 of {len(passing)} separate runs of blocks "
                             f"to {group_name} on this contig")

            confidence = _score_confidence(total_span, reciprocal=is_reciprocal,
                                           collinear=is_terminal)
            if homeolog_cap:
                confidence = "low"
                evidence += ("; homeolog partner; protein mode does not "
                             "separate homeologs")
            elif _is_gametolog(assigned_ref, ref_id):
                confidence = "low"
                evidence += ("; other sex chromosome; pseudoautosomal and "
                             "gametologous sequence aligns to either")

            calls.append(RearrangementCall(
                contig=contig,
                original_name=contig,  # will be updated later if renamed
                assigned_ref_id=assigned_ref,
                rearrangement_type=rtype,
                partner_ref_id=ref_id,
                query_start=q_min,
                query_end=q_max,
                ref_start=r_min,
                ref_end=r_max,
                span_bp=total_span,
                strand=strand,
                confidence=confidence,
                evidence=evidence,
                misassembly_mimic=_MISASSEMBLY_MIMICS.get(rtype, ""),
            ))

    return calls


# ---------------------------------------------------------------------------
# Inversion detection
# ---------------------------------------------------------------------------

def _detect_inversions(
    contig: str,
    assigned_ref: str,
    on_target_blocks: List[dict],
    off_target: Optional[_QueryCoverage] = None,
    synteny_mode: str = "nucleotide",
) -> List[RearrangementCall]:
    """Detect inversions as strand flips within on-target blocks.

    Groups consecutive same-strand blocks and identifies strand-flip
    boundaries as inversion breakpoints.  A run of inverted blocks is split
    further into runs along the query (``_cluster_along_query``), with
    ``off_target`` (the contig's blocks to other references) as the
    sequence aligned elsewhere.
    """
    if len(on_target_blocks) < 2:
        return []

    # Sort by query start
    sorted_blocks = sorted(on_target_blocks, key=lambda b: b["qstart"])

    # Determine majority strand (the "expected" orientation)
    plus_bp = sum(b["qspan_bp"] for b in sorted_blocks if b["strand"] == "+")
    minus_bp = sum(b["qspan_bp"] for b in sorted_blocks if b["strand"] == "-")
    majority_strand = "+" if plus_bp >= minus_bp else "-"
    inverted_strand = "-" if majority_strand == "+" else "+"

    # Find runs of inverted-strand blocks
    calls: List[RearrangementCall] = []
    inv_run: List[dict] = []

    def _flush_inv_run() -> None:
        # A long stretch without on-target blocks also splits a run, so
        # scattered inverted hits do not add up to one inversion.
        for run in _cluster_along_query(
                inv_run, off_target,
                trim_sparse_ends=synteny_mode != "protein"):
            _emit_inversion(run)

    def _emit_inversion(run: List[dict]) -> None:
        total_span = _union_query_span(run)
        if total_span < _MIN_OFF_TARGET_SPAN_BP or not _clears_ref_span(run):
            return
        q_min, q_max, r_min, r_max = _block_bounds(run)
        confidence = _score_confidence(total_span, collinear=True)
        evidence = (f"Strand flip ({inverted_strand}) within {assigned_ref} "
                    f"({total_span:,} bp, {len(run)} block(s))")
        calls.append(RearrangementCall(
            contig=contig,
            original_name=contig,
            assigned_ref_id=assigned_ref,
            rearrangement_type="inversion",
            partner_ref_id=None,
            query_start=q_min,
            query_end=q_max,
            ref_start=r_min,
            ref_end=r_max,
            span_bp=total_span,
            strand=inverted_strand,
            confidence=confidence,
            evidence=evidence,
            misassembly_mimic=_MISASSEMBLY_MIMICS["inversion"],
        ))

    for block in sorted_blocks:
        if block["strand"] == inverted_strand:
            inv_run.append(block)
        else:
            _flush_inv_run()
            inv_run = []
    _flush_inv_run()

    return calls


# ---------------------------------------------------------------------------
# Fusion detection
# ---------------------------------------------------------------------------

def _ref_pos_at_end(blocks: List[dict], at_start: bool) -> int:
    """Reference position at the start (or end) of a side along the query.

    Weighted median, over the blocks holding the first (or last)
    ``_FUSION_END_WINDOW_FRAC`` of the side's aligned bp, of each block's
    reference coordinate at that query end (strand-aware).
    """
    ordered = sorted(blocks, key=(lambda b: b["qstart"]) if at_start
                     else (lambda b: -b["qend"]))
    total = sum(b["qend"] - b["qstart"] for b in ordered)
    window: List[Tuple[int, int]] = []
    acc = 0
    for b in ordered:
        forward = b["strand"] != "-"
        pos = (b["ref_start"] if forward else b["ref_end"]) if at_start \
            else (b["ref_end"] if forward else b["ref_start"])
        w = b["qend"] - b["qstart"]
        window.append((pos, w))
        acc += w
        if acc >= _FUSION_END_WINDOW_FRAC * total:
            break
    window.sort()
    half = sum(w for _, w in window) / 2
    acc = 0
    for pos, w in window:
        acc += w
        if acc >= half:
            return pos
    return window[-1][0]


class _FusionSide:
    """One reference's share of a contig: its major runs along the query.

    ``gated`` covers all of the reference's runs that pass the gates, major
    or not.
    """

    def __init__(self, ref_id: str, blocks: List[dict],
                 gated: _QueryCoverage) -> None:
        self.ref_id = ref_id
        self.gated = gated
        self.q_start = min(b["qstart"] for b in blocks)
        self.q_end = max(b["qend"] for b in blocks)
        self.span_bp = _union_query_span(blocks)
        _, self.ref_bp = merge_intervals(
            [(b["ref_start"], b["ref_end"]) for b in blocks]
        )
        self.genes = sum(b["gene_count_chain"] for b in blocks)
        self.segments = sum(b["n_segments"] for b in blocks)
        self.ref_at_start = _ref_pos_at_end(blocks, at_start=True)
        self.ref_at_end = _ref_pos_at_end(blocks, at_start=False)


def _fusion_side(
    ref_id: str,
    passing: List[List[dict]],
    gated: _QueryCoverage,
    protein_gates: bool,
) -> Optional[_FusionSide]:
    """Build a reference's side from its runs that pass the gates
    (``_passing_runs``; ``gated`` covers them), or None.

    The side keeps the runs of at least ``_FUSION_SIDE_RUN_FRAC`` of the
    largest.  In protein mode it must hold ``_MIN_OFF_TARGET_GENES`` genes
    and ``_MIN_OFF_TARGET_SEGMENTS`` segments.  Its reference footprint must
    be at least ``_FUSION_MIN_REF_RATIO`` of its contig span (no tandem
    arrays).
    """
    if not passing:
        return None
    spans = [_union_query_span(r) for r in passing]
    largest = max(spans)
    side = _FusionSide(ref_id, [
        b for r, s in zip(passing, spans)
        if s >= _FUSION_SIDE_RUN_FRAC * largest
        for b in r
    ], gated)
    if protein_gates and (side.genes < _MIN_OFF_TARGET_GENES
                          or side.segments < _MIN_OFF_TARGET_SEGMENTS):
        return None
    if side.ref_bp < _FUSION_MIN_REF_RATIO * side.span_bp:
        return None
    return side


def _fusion_chromosomes(ref_lengths: Dict[str, int]) -> Set[str]:
    """Reference sequences that can be one side of a fusion.

    Nuclear-pattern chromosomes, and other names that are neither an
    organelle nor an unplaced sequence (``_UNPLACED_REF_RE``, or shorter
    than ``_FUSION_MIN_UNPATTERNED_FRAC`` of the smallest nuclear-pattern
    chromosome when there is one).
    """
    min_nuclear = get_min_nuclear_chrom_length(ref_lengths)
    out: Set[str] = set()
    for ref_id, length in ref_lengths.items():
        if normalize_organelle_id(ref_id) is not None:
            continue
        if not is_nuclear_chromosome(ref_id):
            if _UNPLACED_REF_RE.search(ref_id):
                continue
            if min_nuclear and length < _FUSION_MIN_UNPATTERNED_FRAC * min_nuclear:
                continue
        out.add(ref_id)
    return out


def _detect_fusions(
    contig: str,
    contig_len: int,
    assigned_ref: str,
    runs_by_ref: Dict[str, List[List[dict]]],
    ref_lengths: Dict[str, int],
    synteny_mode: str = "protein",
    exchange: Optional[Callable[[Dict[str, Tuple[int, int]]], Optional[str]]] = None,
    chromosomes: Optional[Set[str]] = None,
) -> Optional[Tuple[RearrangementCall, Tuple[int, int]]]:
    """Detect a fusion: the contig holds two chromosomes joined end to end.

    ``runs_by_ref`` holds, per reference, the contig's blocks grouped into
    runs along the query.  Only ``chromosomes`` count (default:
    ``_fusion_chromosomes(ref_lengths)``; no organelles or unplaced
    sequences).  Each reference's *side* is its major runs
    (``_fusion_side``).  The partner is the largest other side that
    overlaps the assigned reference's side by at most
    ``_FUSION_MAX_OVERLAP``; the two sides together must span
    ``_FUSION_MIN_FILL`` of the contig, so one lies toward each end with a
    single junction between them.  A third chromosome between the two
    sides breaks this layout.  Only the junction beside the assigned
    chromosome is tested, so a contig gets at most one call.  Neither
    chromosome may have runs on the far side of the junction, and other
    chromosomes' runs inside a side must stay small
    (``_FUSION_MAX_OTHER_FRAC``).

    Each side must be chromosome-scale or join the other at an end of its
    reference chromosome (``_FUSION_CHROM_SCALE_FRAC``,
    ``_FUSION_REF_END_FRAC``).  Otherwise the two meet inside both
    chromosomes, which is an exchange of segments: the translocation calls
    report it.

    Two chromosome-scale sides can still meet inside both chromosomes.
    ``exchange`` is given, per side, the reference interval beyond the
    junction (the rest of that chromosome) and names another contig that
    carries the rest of both (``_carries_rest``); then the two contigs
    exchanged segments, which the reciprocal translocation calls report,
    and no fusion is called.

    Confidence is ``high`` when both sides span > 1 Mb of the contig and
    ``low`` otherwise.  In protein mode a homeolog partner is ``low``, as
    for translocations.

    Returns the call and the partner side's query extent, or None.
    """
    if chromosomes is None:
        chromosomes = _fusion_chromosomes(ref_lengths)
    if contig_len <= 0 or assigned_ref not in chromosomes:
        return None
    protein = synteny_mode == "protein"
    gated: Dict[str, List[Tuple[int, int]]] = {}
    sides: Dict[str, _FusionSide] = {}
    for ref_id, runs in runs_by_ref.items():
        if ref_id not in chromosomes:
            continue
        passing = _passing_runs(runs, ref_span_gate=False)
        gated[ref_id] = [(b["qstart"], b["qend"]) for r in passing for b in r]
        side = _fusion_side(ref_id, passing, _QueryCoverage(gated[ref_id]),
                            protein)
        if side is not None:
            sides[ref_id] = side
    own = sides.get(assigned_ref)
    if own is None:
        return None

    partner: Optional[_FusionSide] = None
    for side in sorted(sides.values(), key=lambda s: -s.span_bp):
        if side.ref_id == assigned_ref:
            continue
        overlap = max(0, min(own.q_end, side.q_end)
                      - max(own.q_start, side.q_start))
        shorter = min(own.q_end - own.q_start, side.q_end - side.q_start)
        if overlap <= _FUSION_MAX_OVERLAP * shorter:
            partner = side
            break
    if partner is None:
        return None
    left, right = sorted(
        (own, partner), key=lambda s: s.q_start + s.q_end
    )
    overlap = max(0, left.q_end - right.q_start)
    fill = (left.q_end - left.q_start) + (right.q_end - right.q_start) - overlap
    if fill < _FUSION_MIN_FILL * contig_len:
        return None
    # Neither reference may have runs that pass the gates on the other's
    # side of the junction, beyond _FUSION_MAX_OVERLAP of the other side
    # (for example, the assigned chromosome on both sides of a segment
    # inserted near a contig end).  Where the sides overlap, the overlap
    # (bounded above) does not count.
    junction = (left.q_end + right.q_start) // 2
    if (left.gated.bp(max(junction, left.q_end), contig_len)
            > _FUSION_MAX_OVERLAP * right.span_bp
            or right.gated.bp(0, min(junction, right.q_start))
            > _FUSION_MAX_OVERLAP * left.span_bp):
        return None
    # Each side is one chromosome: other chromosomes' runs inside it stay
    # small.
    for side in (left, right):
        other = _QueryCoverage([
            iv for ref_id, ivs in gated.items()
            if ref_id != side.ref_id
            and not (protein and _is_homeolog(ref_id, side.ref_id))
            for iv in ivs
        ])
        if other.bp(side.q_start, side.q_end) > _FUSION_MAX_OTHER_FRAC * side.span_bp:
            return None

    # Reference positions where each side meets the junction and at its
    # outer end.
    ends = {
        left.ref_id: (left.ref_at_end, left.ref_at_start),
        right.ref_id: (right.ref_at_start, right.ref_at_end),
    }
    notes: List[str] = []
    beyond: Dict[str, Tuple[int, int]] = {}
    for side in (left, right):
        at_junction, outer = ends[side.ref_id]
        ref_len = ref_lengths.get(side.ref_id, 0)
        if ref_len <= 0:
            return None
        beyond[side.ref_id] = ((at_junction, ref_len) if outer <= at_junction
                               else (0, at_junction))
        if (abs(at_junction - outer)
                > _FUSION_MAX_REF_STRETCH * (side.q_end - side.q_start)):
            return None
        chrom_scale = abs(at_junction - outer) >= _FUSION_CHROM_SCALE_FRAC * ref_len
        # The side must run inward from that chromosome end, so the junction
        # lies nearer the end than the side's outer end does.
        to_end = min(at_junction, ref_len - at_junction)
        outer_to_end = outer if at_junction <= ref_len - at_junction \
            else ref_len - outer
        at_ref_end = (to_end <= _FUSION_REF_END_FRAC * ref_len
                      and to_end < outer_to_end)
        if not (chrom_scale or at_ref_end):
            return None
        basis = " and ".join(
            b for b, ok in (("chromosome-scale", chrom_scale),
                            ("joins at a chromosome end", at_ref_end)) if ok
        )
        notes.append(
            f"{side.ref_id} {side.span_bp:,} bp, ref "
            f"{outer:,}-{at_junction:,} toward the junction ({basis})"
        )

    if exchange is not None and exchange(beyond) is not None:
        return None

    total_span = left.span_bp + right.span_bp
    # A sub-Mb piece of another chromosome at a contig end is as much the
    # signature of a small terminal translocation or of subtelomeric
    # sequence shared between chromosome ends as of a fusion.
    confidence = ("high" if min(left.span_bp, right.span_bp)
                  > _HIGH_CONFIDENCE_SPAN_BP else "low")
    evidence = (f"{left.ref_id} then {right.ref_id} end to end, junction "
                f"near {junction:,}: " + "; ".join(notes))
    if protein and _is_homeolog(assigned_ref, partner.ref_id):
        confidence = "low"
        evidence += "; homeolog partner; protein mode does not separate homeologs"

    p_junction, p_outer = ends[partner.ref_id]
    return RearrangementCall(
        contig=contig,
        original_name=contig,
        assigned_ref_id=assigned_ref,
        rearrangement_type="fusion",
        partner_ref_id=partner.ref_id,
        query_start=left.q_start,
        query_end=right.q_end,
        ref_start=min(p_junction, p_outer),
        ref_end=max(p_junction, p_outer),
        span_bp=total_span,
        strand="+",
        confidence=confidence,
        evidence=evidence,
        misassembly_mimic=_MISASSEMBLY_MIMICS["fusion"],
        junction_pos=junction,
    ), (partner.q_start, partner.q_end)


_CONFIDENCE_RANK = {"low": 0, "medium": 1, "high": 2}


def _carries_rest(
    own_blocks: List[dict],
    other_runs: List[List[dict]],
    own_ref: str,
    other_ref: str,
    beyond: Dict[str, Tuple[int, int]],
) -> bool:
    """True when a contig assigned to ``own_ref`` carries the rest of both
    chromosomes of a fusion candidate: >= ``_MIN_OFF_TARGET_SPAN_BP`` of
    its own chromosome, and a run of ``other_ref`` that passes the
    translocation gates, each centred in the reference interval
    ``beyond`` the candidate's junction on that chromosome.  The run's
    reference footprint must be >= ``_FUSION_MIN_REF_RATIO`` of its contig
    span, as for a fusion side (a repeat array aligning to a few kb of
    reference does not count).

    A run of the partner chromosome that lies inside the candidate's own
    side (a shared repeat, or a duplicated segment) does not count: the
    candidate does not lack that sequence.
    """
    lo, hi = beyond[own_ref]
    own = [(b["qstart"], b["qend"]) for b in own_blocks
           if lo <= (b["ref_start"] + b["ref_end"]) // 2 <= hi]
    if merge_intervals(own)[1] < _MIN_OFF_TARGET_SPAN_BP:
        return False
    lo, hi = beyond[other_ref]
    for run in _passing_runs(other_runs, ref_span_gate=False):
        blocks = [b for b in run if b["ref_id"] == other_ref]
        if not blocks:
            continue
        _, ref_bp = merge_intervals([(b["ref_start"], b["ref_end"])
                                     for b in blocks])
        if ref_bp < _FUSION_MIN_REF_RATIO * _union_query_span(blocks):
            continue
        mids = sorted(((b["ref_start"] + b["ref_end"]) // 2, b["union_bp"])
                      for b in blocks)
        half, acc = sum(w for _, w in mids) / 2, 0
        for mid, w in mids:
            acc += w
            if acc >= half:
                break
        if lo <= mid <= hi:
            return True
    return False


def _fusion_runs(
    ref_blocks: Dict[str, List[dict]],
    assigned: str,
    runs_by_key: Dict[str, List[List[dict]]],
    synteny_mode: str,
    chromosomes: Set[str],
) -> Dict[str, List[List[dict]]]:
    """Runs along the query for each of ``chromosomes`` on a contig,
    the assigned one included, for ``_detect_fusions``.

    Fusion sides are per reference, so a homeolog partner can be told from
    the assigned chromosome.  In nucleotide mode each reference is its own
    partner key and the translocation runs are reused.  In protein mode
    each reference is clustered on its own; hits to its homeologs (other
    than the assigned chromosome) do not end a run, since best hits
    alternate between homeologs inside one segment.
    """
    out: Dict[str, List[List[dict]]] = {}
    for ref_id, blocks in ref_blocks.items():
        if ref_id not in chromosomes:
            continue
        if (synteny_mode != "protein" and ref_id != assigned
                and ref_id in runs_by_key):
            out[ref_id] = runs_by_key[ref_id]
            continue
        if len(blocks) == 1:
            out[ref_id] = [blocks]
            continue
        other = _QueryCoverage([
            (b["qstart"], b["qend"])
            for rid, bl in ref_blocks.items()
            if rid != ref_id
            and not _best_hit_alternate(rid, ref_id, assigned, synteny_mode)
            for b in bl
        ])
        out[ref_id] = _cluster_along_query(
            blocks, other, trim_sparse_ends=synteny_mode != "protein")
    return out


def _exchange_contig(
    contig: str,
    beyond: Dict[str, Tuple[int, int]],
    best_ref: Dict[str, str],
    contigs_by_ref: Dict[str, Set[str]],
    contig_ref_blocks: Dict[str, Dict[str, List[dict]]],
    contig_runs: Dict[str, Dict[str, List[List[dict]]]],
    synteny_mode: str,
) -> Optional[str]:
    """Another contig, assigned to one of a fusion candidate's two
    chromosomes, that carries the rest of both (``_carries_rest``)."""
    refs = list(beyond)
    for own_ref, other_ref in (refs, refs[::-1]):
        for other in sorted(contigs_by_ref.get(own_ref, ())):
            if other == contig or other not in contig_runs:
                continue
            if _carries_rest(
                contig_ref_blocks[other].get(own_ref, []),
                contig_runs[other].get(_partner_key(other_ref, synteny_mode), []),
                own_ref, other_ref, beyond,
            ):
                return other
    return None


def _fold_into_fusion(
    calls: List[RearrangementCall],
    fusion: RearrangementCall,
    partner_extent: Tuple[int, int],
    synteny_mode: str,
) -> List[RearrangementCall]:
    """Drop a contig's translocation calls that the fusion call describes.

    A translocation run to the fusion partner (in protein mode, to any
    homeolog of it: ``_partner_key``) with at least half of its
    query extent inside the partner's side is that side, seen as an
    off-target segment of the assigned chromosome.  It is dropped when the
    fusion is at least as confident; otherwise it is kept (with a note in
    ``evidence``), so the contig still reports the event at the confidence
    the run reached.
    """
    side_start, side_end = partner_extent
    kept: List[RearrangementCall] = []
    for c in calls:
        if (c.rearrangement_type.endswith("translocation")
                and c.partner_ref_id is not None
                and _partner_key(c.partner_ref_id, synteny_mode)
                == _partner_key(fusion.partner_ref_id, synteny_mode)):
            extent = c.query_end - c.query_start
            inside = min(c.query_end, side_end) - max(c.query_start, side_start)
            if extent > 0 and inside >= 0.5 * extent:
                if (_CONFIDENCE_RANK[c.confidence]
                        <= _CONFIDENCE_RANK[fusion.confidence]):
                    continue
                c.evidence += (f"; partner side of a {fusion.confidence}-"
                               f"confidence fusion with {fusion.partner_ref_id}")
        kept.append(c)
    return kept


# ---------------------------------------------------------------------------
# Fission (one reference chromosome held by several complete chromosomes)
# ---------------------------------------------------------------------------

# End blocks of a footprint span at least this much of the contig.  Measured
# on the contig, not by aligned bp: protein-mode blocks align a few kb of
# exons per 100 kb, so an aligned-bp floor leaves one or two end candidates
# and the footprint can shrink to a single block.
_FISSION_END_BLOCK_BP = 20_000
# Fission pieces share at most this fraction of the shorter footprint.  On
# saved multi-assembly runs (both synteny modes, 395 pairs), every pair of
# two-telomere contigs assigned to one reference overlapped by >= 0.91 of the
# shorter footprint, since such pairs are homeolog or haplotype copies; the
# one exception had a shorter footprint of 0.3% of the reference
# (_FISSION_MIN_PIECE_FRAC).  The pieces of a fission abut, sharing at most
# the sequence at the break (e.g. a split centromere).
_FISSION_MAX_OVERLAP = 0.2
# Each piece's footprint spans at least this fraction of the reference: a
# piece carries its own centromere, and a contig whose end blocks align near
# one reference position has no stretch of the reference to complement
# another piece.  On the same runs, 99% of two-telomere contigs had
# footprints >= 0.5 of their reference.
_FISSION_MIN_PIECE_FRAC = 0.1
# The pieces' footprints together span at least this fraction of the
# reference by default; classify_all_contigs() passes --chr-scale-ref-coverage,
# the fraction at which one contig counts as chromosome-scale by reference
# span (default 0.70).  On the same runs 92% of single two-telomere contigs
# spanned >= 0.86 of their reference, and 97% >= 0.7.
_FISSION_MIN_COVER = 0.70


def end_to_end_footprints(
    macro_block_rows: List[Tuple],
    pairs: Optional[Set[Tuple[str, str]]] = None,
) -> Dict[Tuple[str, str], Tuple[int, int]]:
    """(contig, ref_id) -> the reference span between the contig's two ends.

    The span runs between the reference positions of the contig's first and
    last macro blocks along the contig (as ``scaffolding._footprints``), so
    blocks inside the contig that align elsewhere on the chromosome (a
    transposed segment, a repeat hit) do not widen it.  End blocks are taken
    among blocks spanning >= ``_FISSION_END_BLOCK_BP`` of the contig (all
    blocks if none does).  ``pairs`` limits the result to those keys.
    """
    blocks: Dict[Tuple[str, str], List[Tuple[int, int, int, int]]] = defaultdict(list)
    for row in macro_block_rows or ():
        if len(row) < 19 or row[17] in (None, "") or row[18] in (None, ""):
            continue
        key = (row[0], row[2])
        if pairs is not None and key not in pairs:
            continue
        rs, re_ = int(row[17]), int(row[18])
        blocks[key].append((int(row[7]), int(row[8]), min(rs, re_), max(rs, re_)))
    out: Dict[Tuple[str, str], Tuple[int, int]] = {}
    for key, bl in blocks.items():
        ends = [b for b in bl if b[1] - b[0] >= _FISSION_END_BLOCK_BP] or bl
        first = min(ends, key=lambda b: (b[0], -(b[1] - b[0]), b[2]))
        last = max(ends, key=lambda b: (b[1], b[1] - b[0], -b[2]))
        out[key] = (min(first[2], last[2]), max(first[3], last[3]))
    return out


def _has_outward_telomeres(clf, telomere_results: Optional[Dict]) -> bool:
    """Telomeres at both ends of a contig, pointing out of it.

    Without telomere results (unit tests) the ``has_*_telomere`` flags
    decide.  With them, both arrays must point out of the contig: an
    assembly break inside an interstitial telomeric array in head-to-tail
    orientation leaves one side ending in an array that points inward.
    """
    if not (clf.has_5p_telomere and clf.has_3p_telomere):
        return False
    if telomere_results is None:
        return True
    telo = telomere_results.get(clf.original_name)
    return bool(telo and telo.telomere_5p_outward and telo.telomere_3p_outward)


def mark_fission_pieces(
    classifications: List,
    macro_block_rows: List[Tuple],
    ref_lengths: Dict[str, int],
    telomere_results: Optional[Dict] = None,
    min_cover: float = _FISSION_MIN_COVER,
) -> List[List]:
    """Find copies of a reference chromosome held by several complete
    chromosomes and set ``ref_piece`` on their pieces.

    A copy (``ref_copy``, see ``classifier.assign_ref_copies``: contigs that
    tile the reference share one) is a fission copy when at least two of its
    ``chrom_assigned`` contigs have telomeres at both ends, pointing out of
    the contig (:func:`_has_outward_telomeres`), and their end-to-end
    footprints (:func:`end_to_end_footprints`) each span
    >= ``_FISSION_MIN_PIECE_FRAC`` of the reference, pairwise share at most
    ``_FISSION_MAX_OVERLAP`` of the shorter one, and together span
    >= ``min_cover`` of it.  Two-telomere contigs below the piece
    floor are not pieces; other pieces of the copy (telomere-less) are left
    as they are.  ``ref_piece`` numbers the pieces by footprint start
    (1 = leftmost); it is cleared on every other contig.

    Returns the fission copies as lists of pieces in reference order.
    """
    copies: Dict[Tuple[str, int], List] = defaultdict(list)
    for clf in classifications:
        clf.ref_piece = None
        if (clf.classification == "chrom_assigned" and clf.ref_copy is not None
                and clf.assigned_ref_id):
            copies[(clf.assigned_ref_id, clf.ref_copy)].append(clf)

    candidates = {
        key: [c for c in members if _has_outward_telomeres(c, telomere_results)]
        for key, members in copies.items() if len(members) > 1
    }
    candidates = {k: v for k, v in candidates.items() if len(v) > 1}
    if not candidates:
        return []
    footprints = end_to_end_footprints(
        macro_block_rows,
        {(c.original_name, c.assigned_ref_id) for v in candidates.values() for c in v},
    )

    found: List[List] = []
    for (ref_id, _), members in sorted(candidates.items()):
        ref_len = ref_lengths.get(ref_id, 0)
        if ref_len <= 0:
            continue
        pieces = []
        for c in members:
            fp = footprints.get((c.original_name, ref_id))
            if fp and fp[1] - fp[0] >= _FISSION_MIN_PIECE_FRAC * ref_len:
                pieces.append((fp, c))
        if len(pieces) < 2:
            continue
        pieces.sort(key=lambda p: (p[0], p[1].original_name))
        complementary = all(
            min(a[1], b[1]) - max(a[0], b[0])
            <= _FISSION_MAX_OVERLAP * min(a[1] - a[0], b[1] - b[0])
            for i, (a, _) in enumerate(pieces) for b, _ in pieces[i + 1:]
        )
        _, covered = merge_intervals([fp for fp, _ in pieces])
        if not complementary or covered < min_cover * ref_len:
            continue
        for i, (_, c) in enumerate(pieces, start=1):
            c.ref_piece = i
        found.append([c for _, c in pieces])
        logger.info(
            f"{ref_id}: fission copy in {len(pieces)} two-telomere contigs ("
            + ", ".join(f"{c.original_name} {fp[0]:,}-{fp[1]:,}" for fp, c in pieces)
            + f"; {covered / ref_len:.0%} of the reference)"
        )
    return found


def _fission_calls(
    classifications: List,
    macro_block_rows: List[Tuple],
    ref_lengths: Dict[str, int],
) -> List[RearrangementCall]:
    """One ``fission`` call per piece of each fission copy (``ref_piece``
    set by :func:`mark_fission_pieces`), named by original contig name."""
    by_copy: Dict[Tuple[str, int], List] = defaultdict(list)
    for clf in classifications:
        if getattr(clf, "ref_piece", None) is not None and clf.ref_copy is not None:
            by_copy[(clf.assigned_ref_id, clf.ref_copy)].append(clf)
    if not by_copy:
        return []
    footprints = end_to_end_footprints(
        macro_block_rows,
        {(c.original_name, c.assigned_ref_id) for v in by_copy.values() for c in v},
    )
    calls: List[RearrangementCall] = []
    for (ref_id, _), pieces in by_copy.items():
        pieces.sort(key=lambda c: c.ref_piece)
        ref_len = ref_lengths.get(ref_id, 0)
        fps = [footprints.get((c.original_name, ref_id), (0, 0)) for c in pieces]
        _, covered = merge_intervals(list(fps))
        for clf, (rs, re_) in zip(pieces, fps):
            others = ", ".join(
                f"{o.new_name or o.original_name} {ofp[0]:,}-{ofp[1]:,}"
                for o, ofp in zip(pieces, fps) if o is not clf
            )
            frac = f"; the pieces span {covered / ref_len:.0%} of it" if ref_len else ""
            calls.append(RearrangementCall(
                contig=clf.original_name,
                original_name=clf.original_name,
                assigned_ref_id=ref_id,
                rearrangement_type="fission",
                partner_ref_id=None,
                query_start=0,
                query_end=clf.contig_len,
                ref_start=rs,
                ref_end=re_,
                span_bp=re_ - rs,
                strand="+",
                confidence="high",
                evidence=(
                    f"piece {clf.ref_piece} of {len(pieces)} of {ref_id}, "
                    f"each with telomeres at both ends; other pieces: {others}"
                    f"{frac}"
                ),
                misassembly_mimic=_MISASSEMBLY_MIMICS["fission"],
            ))
    return calls


# ---------------------------------------------------------------------------
# Main entry point
# ---------------------------------------------------------------------------

def detect_rearrangements(
    macro_block_rows: List[Tuple],
    best_ref: Dict[str, str],
    ref_lengths: Dict[str, int],
    query_lengths: Dict[str, int],
    classifications: Optional[List] = None,
    synteny_mode: str = "protein",
) -> List[RearrangementCall]:
    """Detect structural rearrangements from macro_block evidence.

    Analyses contigs assigned to a reference chromosome (``chrom_assigned``)
    for translocation, inversion and fusion signatures, and reports the
    pieces of fission copies (``ref_piece``, set during classification by
    :func:`mark_fission_pieces`).

    Args:
        macro_block_rows: Macro-block tuples from chain parsing.
        best_ref: Mapping of original contig name → assigned reference ID.
        ref_lengths: Reference chromosome lengths (normalised IDs).
        query_lengths: Query contig lengths.
        classifications: Optional list of ContigClassification objects used to
            map renamed contig names back to originals.  When provided, the
            ``contig`` field in returned calls uses the renamed name and
            ``original_name`` is set from the classification.
        synteny_mode: ``"protein"`` or ``"nucleotide"``.  Controls whether
            gene-count and segment-count off-target gates apply (protein only,
            since nucleotide mode lacks gene IDs and a single full-length
            alignment can produce just one segment).

    Returns:
        List of RearrangementCall instances sorted by contig then query_start.
    """
    if not macro_block_rows:
        return []

    # Build name maps from classifications if available
    orig_to_new: Dict[str, str] = {}
    if classifications:
        for clf in classifications:
            orig_to_new[clf.original_name] = clf.new_name

    # ---- Group blocks by contig and then by ref ----
    # contig → ref_id → [block_dict, ...]
    contig_ref_blocks: Dict[str, Dict[str, List[dict]]] = defaultdict(
        lambda: defaultdict(list)
    )
    for row in macro_block_rows:
        b = _unpack_row(row)
        contig_ref_blocks[b["contig"]][b["ref_id"]].append(b)

    # ---- Group off-target blocks into runs, once per (contig, partner) ----
    # Partners are keyed by _partner_key (homeologs share a key in protein
    # mode); the assigned chromosome is never part of a partner group, so
    # it always counts as other sequence.  Each run is labelled with the
    # reference holding most of its aligned bp (_run_partner).
    off_target_refs: Dict[str, Set[str]] = defaultdict(set)
    contig_runs: Dict[str, Dict[str, List[List[dict]]]] = {}
    for contig, ref_blocks in contig_ref_blocks.items():
        assigned = best_ref.get(contig)
        if not assigned:
            continue
        groups: Dict[str, List[dict]] = defaultdict(list)
        for ref_id, blocks in ref_blocks.items():
            if ref_id != assigned:
                groups[_partner_key(ref_id, synteny_mode)].extend(blocks)
        runs_by_key: Dict[str, List[List[dict]]] = {}
        for key, blocks in groups.items():
            if len(blocks) == 1:
                runs = [blocks]
            else:
                other = _QueryCoverage([
                    (b["qstart"], b["qend"])
                    for rid, bl in ref_blocks.items()
                    if rid == assigned or _partner_key(rid, synteny_mode) != key
                    for b in bl
                ])
                runs = _cluster_along_query(
                    blocks, other,
                    trim_sparse_ends=synteny_mode != "protein")
            runs_by_key[key] = runs
            for r in runs:
                if _passing_runs([r]):
                    off_target_refs[contig].add(_run_partner(r))
        contig_runs[contig] = runs_by_key

    # Pre-invert best_ref for O(1) lookup: ref_id → set of contigs assigned to it
    contigs_by_ref: Dict[str, Set[str]] = defaultdict(set)
    for ctg, rid in best_ref.items():
        if rid:
            contigs_by_ref[rid].add(ctg)

    # reciprocal_partners[contig] = run partners with reciprocity: a contig
    # assigned to that reference has a run (>= 50 kb, passing the reference
    # span gate) labelled with this contig's reference.
    reciprocal_partners: Dict[str, Set[str]] = defaultdict(set)
    for contig, off_refs in off_target_refs.items():
        assigned = best_ref[contig]
        for off_ref in off_refs:
            for other_contig in contigs_by_ref.get(off_ref, ()):
                if assigned in off_target_refs.get(other_contig, ()):
                    reciprocal_partners[contig].add(off_ref)
                    break

    # ---- Per-contig detection ----
    all_calls: List[RearrangementCall] = []
    fusion_chromosomes = _fusion_chromosomes(ref_lengths)

    for contig, ref_blocks in contig_ref_blocks.items():
        assigned = best_ref.get(contig)
        if not assigned:
            continue

        contig_len = query_lengths.get(contig, 0)
        if contig_len == 0:
            continue

        # Translocation detection
        translocations = _detect_translocations(
            contig, contig_len, assigned, contig_runs[contig],
            reciprocal_partners.get(contig, set()),
            synteny_mode=synteny_mode,
        )

        # Inversion detection (on-target blocks only)
        on_target = ref_blocks.get(assigned, [])
        off_target = _QueryCoverage([
            (b["qstart"], b["qend"])
            for rid, bl in ref_blocks.items()
            if rid != assigned
            and not _best_hit_alternate(rid, assigned, assigned, synteny_mode)
            for b in bl
        ]) if len(on_target) > 1 else None
        all_calls.extend(_detect_inversions(contig, assigned, on_target,
                                            off_target, synteny_mode))

        # Fusion detection.  The fusion call replaces the translocation
        # calls for its partner side.
        fusion = _detect_fusions(
            contig, contig_len, assigned,
            _fusion_runs(ref_blocks, assigned, contig_runs[contig],
                         synteny_mode, fusion_chromosomes),
            ref_lengths, synteny_mode=synteny_mode,
            exchange=lambda beyond, contig=contig: _exchange_contig(
                contig, beyond, best_ref, contigs_by_ref, contig_ref_blocks,
                contig_runs, synteny_mode),
            chromosomes=fusion_chromosomes,
        )
        if fusion is not None:
            translocations = _fold_into_fusion(translocations, *fusion,
                                               synteny_mode=synteny_mode)
            all_calls.append(fusion[0])
        all_calls.extend(translocations)

    if classifications:
        all_calls.extend(_fission_calls(classifications, macro_block_rows, ref_lengths))

    # ---- Map contig names (original → renamed) ----
    if orig_to_new:
        for call in all_calls:
            renamed = orig_to_new.get(call.contig)
            if renamed:
                call.original_name = call.contig
                call.contig = renamed

    # Sort by contig, then query_start
    all_calls.sort(key=lambda c: (c.contig, c.query_start))

    if all_calls:
        type_counts: Dict[str, int] = defaultdict(int)
        for c in all_calls:
            type_counts[c.rearrangement_type] += 1
        parts = [f"{k}: {v}" for k, v in sorted(type_counts.items())]
        logger.info(f"Detected {len(all_calls)} rearrangement(s): {', '.join(parts)}")
    else:
        logger.info("No rearrangements detected")

    return all_calls
