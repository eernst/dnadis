#!/usr/bin/env python3
"""
Rearrangement detection module for dnadis.

Classifies structural variants (translocations, inversions, fusions, fissions)
per contig from macro_block alignment evidence.  All detection is pure Python
analysis of existing macro_block data — no external tools are required.

Detection inherits the pipeline's existing macro_block minimum span
(controlled by --min-synteny-span, default 50 kb).  Any macro_block that
survived chain parsing is already credible alignment evidence.  Confidence
tiers describe trust in the biological interpretation, not the alignment
quality.
"""
from __future__ import annotations

from collections import defaultdict
from typing import Dict, List, Optional, Set, Tuple

from dnadis.models import RearrangementCall
from dnadis.utils.io_utils import merge_intervals
from dnadis.utils.logging_config import get_logger

logger = get_logger("rearrangements")

# Minimum off-target query span (bp) to consider as translocation evidence.
# Span here is genomic (qend - qstart, merged across chains); in protein mode
# this is inflated by introns, so it is paired with the union/gene/segment
# gates below to require real aligned content.
_MIN_OFF_TARGET_SPAN_BP = 50_000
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
# Minimum fraction of contig covered by a second ref to call a fusion.
_MIN_FUSION_FRAC = 0.30
# Off-target (and inverted) blocks are grouped into runs along the query
# (``_cluster_along_query``), and each run is sized, gated and scored on its
# own.  Summing all blocks to one reference anywhere on a contig adds up
# scattered repeat-copy hits: on repeat-rich genomes a few hundred short
# hits spread over 100+ Mb pass 1 Mb with no segment behind them.  Between
# neighbouring blocks of contiguous evidence (query extent <= 5x the
# aligned span), 85-95% of gaps are <= 500 kb; between scattered hits on
# repeat-rich genomes, three quarters are longer.  Segments of several Mb
# that align as pieces of a few hundred kb with 300-500 kb between them
# stay whole at 500 kb and split at 200-300 kb.
_CLUSTER_MAX_GAP_BP = 500_000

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
        "Assembly fragmentation (gap in coverage or uncrossable repeat) rather "
        "than a biological structural variant"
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


def _union_query_span(blocks: List[dict]) -> int:
    """Return the merged (non-overlapping) query span of a list of blocks."""
    _, total = merge_intervals([(b["qstart"], b["qend"]) for b in blocks])
    return total


def _cluster_along_query(blocks: List[dict]) -> List[List[dict]]:
    """Group blocks into runs along the query.

    Neighbouring blocks join when the gap between them is at most
    ``_CLUSTER_MAX_GAP_BP``.  Two runs then also join, with any runs between
    them, when the gap is no longer than the merged query span of either
    run, so a long segment broken by a centromere or another unaligned
    stretch (with small hits inside it) stays one run while small hits
    keep the fixed limit.

    Returns the runs in query order, each sorted by ``qstart``.
    """
    clusters: List[List[dict]] = []
    cur_end = None
    for b in sorted(blocks, key=lambda x: (x["qstart"], x["qend"])):
        if cur_end is None or b["qstart"] - cur_end > _CLUSTER_MAX_GAP_BP:
            clusters.append([])
            cur_end = b["qend"]
        clusters[-1].append(b)
        cur_end = max(cur_end, b["qend"])

    # Join run i with the furthest run j whose gap from i is no longer than
    # the span of either; runs lying between them are absorbed.
    merged = True
    while merged and len(clusters) > 1:
        merged = False
        spans = [_union_query_span(c) for c in clusters]
        out: List[List[dict]] = []
        i = 0
        while i < len(clusters):
            end_i = max(b["qend"] for b in clusters[i])
            k = i
            for j in range(i + 1, len(clusters)):
                gap = clusters[j][0]["qstart"] - end_i
                if gap > spans[i]:
                    break
                if gap <= spans[j]:
                    k = j
            if k > i:
                merged = True
            out.append([b for c in clusters[i:k + 1] for b in c])
            i = k + 1
        clusters = out
    return clusters


def _largest_cluster_span(blocks: List[dict]) -> int:
    """Merged query span of the largest cluster of ``blocks``."""
    return max(
        (_union_query_span(c) for c in _cluster_along_query(blocks)),
        default=0,
    )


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
    return {
        "contig": contig,
        "contig_len": int(contig_len),
        "ref_id": ref_id,
        "strand": strand,
        "qstart": int(qstart),
        "qend": int(qend),
        "qspan_bp": int(qspan_bp),
        "union_bp": int(union_bp),
        "ref_start": int(ref_start) if ref_start != "" else 0,
        "ref_end": int(ref_end) if ref_end != "" else 0,
        "score": float(score),
        "identity": float(identity),
        "n_segments": int(n_segments) if n_segments != "" else 0,
        "gene_count_chain": int(gene_count_chain) if gene_count_chain != "" else 0,
    }


# ---------------------------------------------------------------------------
# Confidence scoring
# ---------------------------------------------------------------------------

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
    blocks_by_ref: Dict[str, List[dict]],
    reciprocal_partners: Set[str],
    synteny_mode: str = "protein",
) -> List[RearrangementCall]:
    """Detect translocation events for a single contig.

    Blocks to each off-target reference are grouped into runs along the
    query (``_cluster_along_query``); each run is one candidate call, with
    its own span, query/reference coordinates and confidence.  Each run
    must clear:
    - genomic span (``_MIN_OFF_TARGET_SPAN_BP``)
    - aligned content / union_bp (``_MIN_OFF_TARGET_UNION_BP``)

    In protein mode, two additional gates apply:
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
    - whole-arm if the run is anchored to one contig terminus and no run to
      the same reference reaches the other terminus
    - reciprocal if the partner contig shows reciprocal off-target evidence
    - generic translocation otherwise
    """
    calls: List[RearrangementCall] = []

    terminal_threshold = min(
        _TERMINAL_MAX_DISTANCE_BP, int(contig_len * _TERMINAL_MAX_FRACTION)
    )
    apply_gene_segment_gates = synteny_mode == "protein"

    for ref_id, ref_blocks in blocks_by_ref.items():
        if ref_id == assigned_ref:
            continue

        clusters = _cluster_along_query(ref_blocks)

        # Whole-arm test: a run must reach within terminal_threshold bp of
        # one contig terminus, and no run to the same reference may reach
        # the other terminus (XOR).
        ref_at_start = clusters[0][0]["qstart"] < terminal_threshold
        ref_at_end = (
            contig_len - max(b["qend"] for b in clusters[-1])
        ) < terminal_threshold

        for blocks in clusters:
            total_span = _union_query_span(blocks)
            if total_span < _MIN_OFF_TARGET_SPAN_BP:
                continue

            total_union_bp = sum(b["union_bp"] for b in blocks)
            if total_union_bp < _MIN_OFF_TARGET_UNION_BP:
                continue

            if apply_gene_segment_gates:
                total_genes = sum(b["gene_count_chain"] for b in blocks)
                total_segments = sum(b["n_segments"] for b in blocks)
                if (
                    total_genes < _MIN_OFF_TARGET_GENES
                    or total_segments < _MIN_OFF_TARGET_SEGMENTS
                ):
                    continue

            q_min, q_max, r_min, r_max = _block_bounds(blocks)
            strand = blocks[0]["strand"]

            is_reciprocal = ref_id in reciprocal_partners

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
            if len(clusters) > 1:
                evidence += (f"; 1 of {len(clusters)} separate runs of blocks "
                             f"to {ref_id} on this contig")

            confidence = _score_confidence(total_span, reciprocal=is_reciprocal,
                                           collinear=is_terminal)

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
) -> List[RearrangementCall]:
    """Detect inversions as strand flips within on-target blocks.

    Groups consecutive same-strand blocks and identifies strand-flip
    boundaries as inversion breakpoints.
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
        for run in _cluster_along_query(inv_run):
            _emit_inversion(run)

    def _emit_inversion(run: List[dict]) -> None:
        total_span = _union_query_span(run)
        if total_span < _MIN_OFF_TARGET_SPAN_BP:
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

def _detect_fusions(
    contig: str,
    contig_len: int,
    assigned_ref: str,
    blocks_by_ref: Dict[str, List[dict]],
    ref_lengths: Dict[str, int],
) -> List[RearrangementCall]:
    """Detect chromosome fusions: single contig covering two refs substantially."""
    calls: List[RearrangementCall] = []

    # Collect refs with significant coverage
    significant_refs: List[Tuple[str, int, int, int]] = []  # (ref_id, span, q_min, q_max)
    for ref_id, blocks in blocks_by_ref.items():
        total_span = _union_query_span(blocks)
        frac_of_contig = total_span / contig_len if contig_len > 0 else 0
        if frac_of_contig >= _MIN_FUSION_FRAC:
            q_min, q_max, _, _ = _block_bounds(blocks)
            significant_refs.append((ref_id, total_span, q_min, q_max))

    if len(significant_refs) < 2:
        return calls

    # Sort by query position to check for end-to-end arrangement
    significant_refs.sort(key=lambda x: x[2])

    # Check pairs of refs for fusion pattern
    for i in range(len(significant_refs)):
        for j in range(i + 1, len(significant_refs)):
            ref_a, span_a, qa_min, qa_max = significant_refs[i]
            ref_b, span_b, qb_min, qb_max = significant_refs[j]

            # The two refs should occupy complementary regions of the contig
            # (one on the "left", one on the "right")
            total_span = span_a + span_b

            # Use the non-assigned ref as partner
            if ref_a == assigned_ref:
                partner = ref_b
            elif ref_b == assigned_ref:
                partner = ref_a
            else:
                # Neither is the assigned ref — pick the one covering more
                partner = ref_b if span_a >= span_b else ref_a

            confidence = _score_confidence(total_span, collinear=True)
            evidence = (f"Contig covers {ref_a} ({span_a:,} bp) and "
                        f"{ref_b} ({span_b:,} bp) — fusion candidate")

            calls.append(RearrangementCall(
                contig=contig,
                original_name=contig,
                assigned_ref_id=assigned_ref,
                rearrangement_type="fusion",
                partner_ref_id=partner,
                query_start=min(qa_min, qb_min),
                query_end=max(qa_max, qb_max),
                ref_start=0,
                ref_end=0,
                span_bp=total_span,
                strand="+",
                confidence=confidence,
                evidence=evidence,
                misassembly_mimic=_MISASSEMBLY_MIMICS["fusion"],
            ))

    return calls


# ---------------------------------------------------------------------------
# Fission detection (cross-contig, per reference)
# ---------------------------------------------------------------------------

def _detect_fissions(
    contigs_for_ref: Dict[str, List[Tuple[str, int, int, int]]],
    ref_lengths: Dict[str, int],
) -> List[RearrangementCall]:
    """Detect fissions: one reference split across multiple contigs.

    Args:
        contigs_for_ref: {ref_id: [(contig, contig_len, ref_min, ref_max), ...]}
        ref_lengths: Reference chromosome lengths.
        best_ref: Contig → assigned ref mapping.
    """
    calls: List[RearrangementCall] = []

    for ref_id, contig_ranges in contigs_for_ref.items():
        if len(contig_ranges) < 2:
            continue

        ref_len = ref_lengths.get(ref_id, 0)
        if ref_len == 0:
            continue

        # Sort by ref start
        contig_ranges.sort(key=lambda x: x[2])

        # Check that contigs cover complementary, non-overlapping ref ranges
        # and together cover a substantial fraction of the reference
        _, total_ref_covered = merge_intervals(
            [(rmin, rmax) for _, _, rmin, rmax in contig_ranges]
        )
        ref_frac = total_ref_covered / ref_len if ref_len > 0 else 0
        if ref_frac < 0.50:
            continue

        # Each individual contig must NOT cover the full ref on its own
        max_single_frac = max(
            (rmax - rmin) / ref_len for _, _, rmin, rmax in contig_ranges
        )
        if max_single_frac > 0.90:
            # One contig already covers almost all — not a fission
            continue

        span_bp = total_ref_covered
        confidence = _score_confidence(span_bp, collinear=(ref_frac > 0.80))
        contig_names = [cr[0] for cr in contig_ranges]
        evidence = (f"{len(contig_ranges)} contigs cover {ref_id} "
                    f"({ref_frac:.0%} of ref): {', '.join(contig_names)}")

        # Emit one call per contig in the fission group
        for ctg, ctg_len, rmin, rmax in contig_ranges:
            calls.append(RearrangementCall(
                contig=ctg,
                original_name=ctg,
                assigned_ref_id=ref_id,
                rearrangement_type="fission",
                partner_ref_id=None,
                query_start=0,
                query_end=ctg_len,
                ref_start=rmin,
                ref_end=rmax,
                span_bp=rmax - rmin,
                strand="+",
                confidence=confidence,
                evidence=evidence,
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
    for translocation, inversion, fusion, and fission signatures.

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

    # ---- Build reciprocal partner index ----
    # For each (contig assigned to refA) that has off-target blocks to refB,
    # check whether any contig assigned to refB has off-target blocks to refA.
    # off_target_refs[contig] = set of refs with significant off-target blocks
    off_target_refs: Dict[str, Set[str]] = defaultdict(set)
    for contig, ref_blocks in contig_ref_blocks.items():
        assigned = best_ref.get(contig)
        if not assigned:
            continue
        for ref_id, blocks in ref_blocks.items():
            if ref_id == assigned:
                continue
            if _largest_cluster_span(blocks) >= _MIN_OFF_TARGET_SPAN_BP:
                off_target_refs[contig].add(ref_id)

    # Pre-invert best_ref for O(1) lookup: ref_id → set of contigs assigned to it
    contigs_by_ref: Dict[str, Set[str]] = defaultdict(set)
    for ctg, rid in best_ref.items():
        if rid:
            contigs_by_ref[rid].add(ctg)

    # reciprocal_partners[contig] = set of off-target refs that show reciprocity
    reciprocal_partners: Dict[str, Set[str]] = defaultdict(set)
    for contig, off_refs in off_target_refs.items():
        assigned = best_ref.get(contig)
        if not assigned:
            continue
        for off_ref in off_refs:
            for other_contig in contigs_by_ref.get(off_ref, ()):
                if assigned in off_target_refs.get(other_contig, set()):
                    reciprocal_partners[contig].add(off_ref)
                    break

    # ---- Per-contig detection ----
    all_calls: List[RearrangementCall] = []

    # Also collect per-ref contig ranges for fission detection
    contigs_for_ref: Dict[str, List[Tuple[str, int, int, int]]] = defaultdict(list)

    for contig, ref_blocks in contig_ref_blocks.items():
        assigned = best_ref.get(contig)
        if not assigned:
            continue

        contig_len = query_lengths.get(contig, 0)
        if contig_len == 0:
            continue

        # Collect ref coordinate range for fission detection
        if assigned in ref_blocks:
            on_blocks = ref_blocks[assigned]
            r_min = min(b["ref_start"] for b in on_blocks)
            r_max = max(b["ref_end"] for b in on_blocks)
            contigs_for_ref[assigned].append((contig, contig_len, r_min, r_max))

        # Translocation detection
        all_calls.extend(_detect_translocations(
            contig, contig_len, assigned, ref_blocks,
            reciprocal_partners.get(contig, set()),
            synteny_mode=synteny_mode,
        ))

        # Inversion detection (on-target blocks only)
        on_target = ref_blocks.get(assigned, [])
        all_calls.extend(_detect_inversions(contig, assigned, on_target))

        # Fusion detection
        all_calls.extend(_detect_fusions(
            contig, contig_len, assigned, ref_blocks, ref_lengths,
        ))

    # Fission detection (cross-contig)
    all_calls.extend(_detect_fissions(contigs_for_ref, ref_lengths))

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
