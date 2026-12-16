#!/usr/bin/env python3
"""
Chain parsing and evidence computation for dnadis.

Contains functions for parsing PAF files, building chains from alignment blocks,
and computing evidence for contig-to-reference assignments.

Performance: Uses interval trees (intervaltree package) for O(n log n) overlap
detection during block filtering, replacing the previous O(n²) pairwise comparison.
"""
from __future__ import annotations

from collections import defaultdict
from pathlib import Path
from typing import Dict, NamedTuple, Optional

try:
    from intervaltree import IntervalTree
except ModuleNotFoundError:
    import sys

    print(
        "Error: required package 'intervaltree' is not installed.\n"
        "\n"
        "Install it with:\n"
        "    conda install -c conda-forge intervaltree\n"
        "\n"
        "Or set up the full environment (see README.md):\n"
        "    conda create -n dnadis -c conda-forge -c bioconda "
        "python=3.11 intervaltree ...\n"
        "    conda activate dnadis",
        file=sys.stderr,
    )
    raise SystemExit(1)

from dnadis.models import Block, Chain, ChainEvidenceResult
from dnadis.utils.io_utils import merge_intervals, open_maybe_gzip
from dnadis.utils.logging_config import get_logger
from dnadis.utils.reference_utils import (
    is_nuclear_chromosome,
    normalize_ref_id,
    paf_tag_value,
    split_chrom_subgenome,
)

logger = get_logger("chain_parsing")


def _diag_for_block(b: Block) -> int:
    return (b.rs - b.qs) if b.strand == "+" else (b.rs + b.qs)


def _rpos_for_chain_compat(b: Block) -> int:
    return b.rs if b.strand == "+" else -b.re


def _finalize_chain(chain: Chain):
    merged, qbp = merge_intervals(chain.q_intervals)
    return merged, qbp, chain.matches_sum, chain.alnlen_sum


def _identity(matches: int, alnlen: int, gc_ident_sum: float, gc_bp: int,
              n_no_de: int) -> float:
    """Alignment identity of a set of blocks.

    Gap-compressed (1 - de, weighted by aligned query bp) when every block
    carries a minimap2 ``de`` tag: an indel counts once, not once per base,
    so chains aligned through kb-scale indels by the permissive chaining keep
    their substitution identity.  Otherwise (miniprot) matches / aln_len.
    """
    if gc_bp > 0 and n_no_de == 0:
        return gc_ident_sum / gc_bp
    return (float(matches) / float(alnlen)) if alnlen > 0 else 0.0


def _chain_weight(qbp: int, matches: int, alnlen: int, mode: str,
                  ident: Optional[float] = None) -> float:
    """Calculate chain weight/score based on the specified scoring mode.

    *ident* is the chain identity (see :func:`_identity`); matches / aln_len
    when not given.  All arithmetic uses float to avoid potential integer
    overflow on very large alignments.
    """
    if alnlen <= 0:
        return 0.0
    if ident is None:
        ident = float(matches) / float(alnlen)
    if mode == "matches":
        return float(matches)
    if mode == "qbp_ident":
        return float(qbp) * ident
    if mode == "matches_ident":
        return float(matches) * ident
    raise ValueError(f"Unknown chain score mode: {mode}")


def _add_block_identity(chain: Chain, b: Block) -> None:
    """Add *b*'s gap-compressed identity (aligned query bp × (1 - de)) to *chain*."""
    if b.de is None:
        chain.n_no_de += 1
        return
    bp = b.qe - b.qs
    chain.gc_ident_sum += bp * (1.0 - b.de)
    chain.gc_bp += bp


def _infer_chain_strand_from_coords(blocks: list[Block]) -> str:
    """Infer the strand orientation of a chain based on query vs reference coordinates.

    For protein-anchor chains, we determine if the query contig is forward or
    reverse-complemented relative to the reference by checking if reference
    coordinates progress in the same direction as query coordinates.

    - Forward orientation ("+"):  query and reference positions correlate positively
    - Reverse orientation ("-"): query and reference positions correlate negatively

    Args:
        blocks: List of Block objects in the chain (should be sorted by query start)

    Returns:
        "+" if forward orientation, "-" if reverse orientation
    """
    if len(blocks) < 2:
        # Can't determine strand from a single block
        # Default to "+" which means no reversal
        return "+"

    # Compute correlation between query midpoints and reference midpoints
    # using a simple sign-based voting approach
    forward_votes = 0
    reverse_votes = 0

    # Sort blocks by query start
    sorted_blocks = sorted(blocks, key=lambda b: b.qs)

    for i in range(len(sorted_blocks) - 1):
        b1 = sorted_blocks[i]
        b2 = sorted_blocks[i + 1]

        # Query direction is always positive (sorted by qs)
        q_delta = (b2.qs + b2.qe) / 2 - (b1.qs + b1.qe) / 2

        # Reference direction - compute midpoints
        r1_mid = (b1.rs + b1.re) / 2
        r2_mid = (b2.rs + b2.re) / 2
        r_delta = r2_mid - r1_mid

        # If both deltas have the same sign, it's forward orientation
        # If opposite signs, it's reverse orientation
        if (q_delta > 0 and r_delta > 0) or (q_delta < 0 and r_delta < 0):
            forward_votes += 1
        elif (q_delta > 0 and r_delta < 0) or (q_delta < 0 and r_delta > 0):
            reverse_votes += 1

    if forward_votes == reverse_votes == 0:
        return None
    return "-" if reverse_votes > forward_votes else "+"


def _infer_contig_strand_from_all_blocks(
    all_blocks: dict[tuple[str, str, str], list[Block]],
    contig: str,
    ref_id: str,
) -> str:
    """Infer strand for a contig by looking at ALL blocks mapping to a reference.

    This is used when individual chains have too few blocks to determine strand.
    By looking at the overall correlation between query and reference positions
    across all blocks for a contig-reference pair, we can determine if the
    contig is reverse-complemented.

    Args:
        all_blocks: Dict of (contig, ref_id, strand) -> list of Block
        contig: Query contig name
        ref_id: Reference chromosome ID

    Returns:
        "+" if forward orientation, "-" if reverse orientation
    """
    # Collect all blocks for this contig-ref pair (any strand key)
    blocks = []
    for key, blks in all_blocks.items():
        if key[0] == contig and key[1] == ref_id:
            blocks.extend(blks)
    return _orientation_from_coords(blocks) or "+"


def _orientation_from_coords(blocks) -> Optional[str]:
    """Orientation of blocks on the reference from their coordinates: "+"
    when consecutive blocks (by query midpoint) mostly advance on the
    reference, "-" when they mostly go back; None with fewer than two blocks
    or no vote."""
    if len(blocks) < 2:
        return None

    # Sort by query midpoint
    sorted_blocks = sorted(blocks, key=lambda b: (b.qs + b.qe) / 2)

    # Count direction votes
    forward_votes = 0
    reverse_votes = 0

    for i in range(len(sorted_blocks) - 1):
        b1 = sorted_blocks[i]
        b2 = sorted_blocks[i + 1]

        q_mid1 = (b1.qs + b1.qe) / 2
        q_mid2 = (b2.qs + b2.qe) / 2
        r_mid1 = (b1.rs + b1.re) / 2
        r_mid2 = (b2.rs + b2.re) / 2

        q_delta = q_mid2 - q_mid1
        r_delta = r_mid2 - r_mid1

        # Skip if blocks are at same position
        if abs(q_delta) < 100:  # Within 100bp, consider same position
            continue

        if (q_delta > 0 and r_delta > 0) or (q_delta < 0 and r_delta < 0):
            forward_votes += 1
        elif (q_delta > 0 and r_delta < 0) or (q_delta < 0 and r_delta > 0):
            reverse_votes += 1

    return "-" if reverse_votes > forward_votes else "+"


# Collinearity score: a macro block is an extra copy when at least this
# fraction of its reference sequence (merged alignment intervals) is covered
# by larger blocks; see _drop_array_copies().
COLLINEARITY_REF_REDUNDANT_FRAC = 0.5
# Blocks aligning to one stretch of reference before it is treated as a
# repeat array and its extra copies are left out. Two copies (a duplication,
# a haplotig joined into a chromosome) are both scored.
COLLINEARITY_MIN_ARRAY_COPIES = 3


class _CollinBlock(NamedTuple):
    q_mid: float
    ref_mid: float
    union_bp: int
    strand: str
    ref_ivs: tuple  # merged reference intervals of the block's alignments


def _collin_block(row: tuple) -> _CollinBlock:
    """A macro block row as a _CollinBlock. Rows from chain parsing carry the
    merged reference intervals of their alignments (row[19]); a chain of
    repeat copies can join hits megabases apart, so its ref_start..ref_end
    range would cover reference it never aligned. The block's reference
    position is the bp-weighted midpoint of those intervals, and copies are
    judged on them. Rows without them (19-field rows, e.g. read back from
    macro_blocks.tsv) fall back to the range. The chain's own orientation
    (row[21], from its blocks' coordinates) is used when present: in protein
    mode row[5] is the contig-level strand shared by every block."""
    ref_start, ref_end = int(row[17]), int(row[18])
    if len(row) >= 20 and row[19]:
        ref_ivs = tuple((int(a), int(b)) for a, b in row[19] if int(b) > int(a))
    else:
        ref_ivs = ((ref_start, ref_end),) if ref_end > ref_start else ()
    bp = sum(e - s for s, e in ref_ivs)
    ref_mid = (sum((s + e) / 2.0 * (e - s) for s, e in ref_ivs) / bp if bp > 0
               else (ref_start + ref_end) / 2.0)
    strand = row[21] if len(row) >= 22 and row[21] in ("+", "-") else row[5]
    return _CollinBlock(
        q_mid=(int(row[7]) + int(row[8])) / 2.0,
        ref_mid=ref_mid,
        union_bp=int(row[10]),
        strand=strand,
        ref_ivs=ref_ivs,
    )


def _deep_ref_spans(blocks: list[_CollinBlock], min_depth: int) -> list[tuple[int, int]]:
    """Reference spans covered by the alignments of at least min_depth blocks
    (each block counted once where its own intervals overlap)."""
    events: list[tuple[int, int]] = []
    for blk in blocks:
        merged, _ = merge_intervals(list(blk.ref_ivs))
        for s, e in merged:
            events.append((s, 1))
            events.append((e, -1))
    events.sort()
    spans: list[tuple[int, int]] = []
    depth = 0
    start = None
    for pos, step in events:
        depth += step
        if depth >= min_depth and start is None:
            start = pos
        elif depth < min_depth and start is not None:
            if pos > start:
                spans.append((start, pos))
            start = None
    return spans


def _covered_bp(ivs: tuple, tree: IntervalTree) -> int:
    """Bp of intervals ivs covered by the intervals in tree."""
    clipped = [(max(s, iv.begin), min(e, iv.end)) for s, e in ivs for iv in tree.overlap(s, e)]
    return merge_intervals(clipped)[1] if clipped else 0


def _drop_array_copies(blocks: list[_CollinBlock]) -> list[_CollinBlock]:
    """Score one copy of each repeat array.

    Blocks are taken largest first (union bp). A block is dropped as an
    extra copy when at least COLLINEARITY_REF_REDUNDANT_FRAC of its reference
    sequence lies where COLLINEARITY_MIN_ARRAY_COPIES or more blocks align
    (a repeat array: a knob, a centromere, rDNA) and is covered there by the
    larger blocks kept before it. An array
    expanded in the query aligns many-to-many with the reference's array, in
    shuffled order and on both strands, and its copies say how many there
    are, not how the sequence is ordered. The largest block on the array is
    kept: often the syntenic chain running through it. Where only two blocks
    align (a duplication, a haplotig joined into a chromosome) both are
    scored, so the extra copy still breaks the order.

    The rule cannot tell an array copy from a misplaced block (a
    translocation, a chimeric join) whose reference is itself aligned three
    or more times, e.g. by a paralog besides the syntenic chain; such a block
    is dropped too, and collinearity can miss that order break. The number
    of blocks scored is reported (``collinearity_blocks``) beside
    ``n_chains_kept``, so a drop is visible.

    Returns the kept blocks in input order.
    """
    deep = IntervalTree.from_tuples(_deep_ref_spans(blocks, COLLINEARITY_MIN_ARRAY_COPIES))
    order = sorted(range(len(blocks)), key=lambda i: (-blocks[i].union_bp, blocks[i].q_mid, i))
    kept_tree = IntervalTree()
    kept: list[int] = []
    for i in order:
        ivs = blocks[i].ref_ivs
        length = sum(e - s for s, e in ivs)
        if length > 0:
            # Only the block's array sequence that a kept block already
            # covers counts: a half that duplicates a kept block outside any
            # array is a duplication, and is scored.
            in_array = [(max(s, iv.begin), min(e, iv.end))
                        for s, e in ivs for iv in deep.overlap(s, e)]
            if _covered_bp(tuple(in_array), kept_tree) >= COLLINEARITY_REF_REDUNDANT_FRAC * length:
                continue
            for s, e in ivs:
                kept_tree.addi(s, e)
        kept.append(i)
    return [blocks[i] for i in sorted(kept)]


def collinearity_from_rows(rows: list[tuple]) -> tuple[float | None, int]:
    """Collinearity score of one (contig, ref_id) pair's macro block rows, and
    the number of blocks it rests on (after _drop_array_copies()).

    Measures what fraction of aligned bp maintains reference coordinate order
    when blocks are sorted by query midpoint. This provides a confidence
    signal: highly ordered evidence strengthens confidence, while disordered
    evidence (possible chimera or misassembly) flags lower confidence.
    Sequence the reference lacks (an insertion) has no blocks, so it costs
    nothing; extra copies of a repeat array are left out.

    Algorithm:
        1. Keep one copy of each repeat array (_drop_array_copies())
        2. Sort by query midpoint
        3. For each consecutive pair, check concordance relative to strand:
           - Same strand "+": concordant if ref_mid[i+1] > ref_mid[i]
           - Same strand "-": concordant if ref_mid[i+1] < ref_mid[i]
           - Different strands: discordant (inversion boundary)
        4. Weight each pair by min(union_bp_i, union_bp_{i+1})
        5. Score = sum(concordant_weights) / sum(all_weights)

    Returns (None, 0) without blocks and (1.0, 1) when one block is left
    (trivially collinear).
    """
    blocks = [_collin_block(r) for r in rows if len(r) >= 19]
    if not blocks:
        return None, 0
    blocks = _drop_array_copies(blocks)
    if len(blocks) == 1:
        return 1.0, 1

    blocks.sort(key=lambda b: b.q_mid)
    concordant_weight = 0.0
    total_weight = 0.0
    for b_i, b_j in zip(blocks, blocks[1:]):
        w = min(b_i.union_bp, b_j.union_bp)
        total_weight += w
        if b_i.strand != b_j.strand:
            continue  # inversion boundary: discordant
        if b_i.strand == "+":
            if b_j.ref_mid > b_i.ref_mid:
                concordant_weight += w
        elif b_j.ref_mid < b_i.ref_mid:
            concordant_weight += w

    if total_weight <= 0:
        return 1.0, len(blocks)  # No weight to judge (all zero-bp chains)
    return concordant_weight / total_weight, len(blocks)


def compute_collinearity_score(
    macro_block_rows: list[tuple],
    contig: str,
    ref_id: str,
) -> float | None:
    """Collinearity score of one (contig, ref_id) pair from all macro block
    rows (see collinearity_from_rows()). Rows: 0=contig, 2=ref_id, 5=strand,
    7=qstart, 8=qend, 10=union_bp, 17=ref_start, 18=ref_end, 19=merged
    reference intervals (optional)."""
    rows = [r for r in macro_block_rows if len(r) >= 19 and r[0] == contig and r[2] == ref_id]
    return collinearity_from_rows(rows)[0]


def _tp_keep(fields: list[str], assign_tp: str) -> bool:
    if assign_tp == "ALL":
        return True
    tp = paf_tag_value(fields, "tp:A:")
    if tp is None:
        return True
    if assign_tp == "P":
        return tp == "P"
    return tp in ("P", "I")


def parse_paf_chain_evidence_and_segments(
    paf_gz_path: Path,
    contig_lengths: dict,
    assign_minlen: int,
    assign_minmapq: int,
    assign_tp: str,
    chain_q_gap: int,
    chain_r_gap: int,
    chain_diag_slop: int,
    assign_min_ident: float,
    assign_chain_topk: int,
    assign_chain_score: str,
    assign_chain_min_bp: int,
    assign_ref_score: str,
    ref_id_map: Optional[Dict[str, str]] = None,
) -> ChainEvidenceResult:
    """Parse PAF alignment file and build synteny chains for nucleotide mode.

    Nucleotide mode uses whole-genome minimap2 alignment with permissive chaining
    to create megabase-scale synteny blocks. This is ideal for chromosome-scale
    structural composition analysis and detecting features like fusions, translocations,
    or homeologous exchanges.

    Args:
        paf_gz_path: Path to PAF file (plain or gzipped)
        contig_lengths: Query contig lengths dict
        assign_minlen: Minimum alignment length (bp) to include
        assign_minmapq: Minimum mapping quality
        assign_tp: Which alignment types to keep (P/PI/ALL)
        chain_q_gap: Max query gap between blocks in chain
        chain_r_gap: Max reference gap between blocks in chain
        chain_diag_slop: Max diagonal drift allowed in chain
        assign_min_ident: Minimum chain identity (gap-compressed with de tags, else matches/aln_len)
        assign_chain_topk: Number of top-scoring chains to consider per contig-ref pair
        assign_chain_score: Chain scoring method (matches/qbp_ident/matches_ident)
        assign_chain_min_bp: Minimum chain union-bp to keep
        assign_ref_score: Reference scoring method (topk/all)
        ref_id_map: Optional mapping for reference ID normalization

    Returns:
        ChainEvidenceResult containing chains, segments, and scoring information

    Note:
        In nucleotide mode, contig=query assembly, ref_id=reference chromosome.
        Gate filtering requires ≥1 segment (hardcoded in cli.py) because perfect
        full-length alignments produce fewer segments than fragmented protein hits.
    """
    if assign_chain_topk < 1:
        raise ValueError("--assign-chain-topk must be >= 1")

    blocks = defaultdict(list)  # (q, ref_id, strand) -> [Block,...]
    qlens_from_paf: dict[str, int] = {}
    rlens_from_paf: dict[str, int] = {}  # ref_id -> length from PAF
    gc_ident_sum: dict[tuple[str, str], float] = defaultdict(float)  # (q, ref_id) -> sum of bp * (1 - de)
    gc_ident_bp: dict[tuple[str, str], int] = defaultdict(int)

    with open_maybe_gzip(paf_gz_path, "rt") as f:
        for line in f:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 12:
                continue

            if not _tp_keep(fields, assign_tp):
                continue

            qname = fields[0]
            try:
                qlen = int(fields[1])
                qs = int(fields[2])
                qe = int(fields[3])
                strand = fields[4]
                ref_id_raw = fields[5]
                rlen = int(fields[6])
                rs = int(fields[7])
                re_ = int(fields[8])
                matches = int(fields[9])
                aln_len = int(fields[10])
                mapq = int(fields[11])
            except ValueError:
                continue
            ref_id = ref_id_map.get(ref_id_raw, normalize_ref_id(ref_id_raw)) if ref_id_map else normalize_ref_id(ref_id_raw)
            rlens_from_paf[ref_id] = rlen

            if aln_len < assign_minlen:
                continue
            if mapq < assign_minmapq:
                continue

            if qe < qs:
                qs, qe = qe, qs
            if qe <= qs:
                continue

            if re_ < rs:
                rs, re_ = re_, rs

            # Gap-compressed divergence counts an indel once, not per base, so it
            # separates diverged copies that matches/aln_len blurs
            de_val: Optional[float] = None
            de = paf_tag_value(fields, "de:f:")
            if de is not None:
                try:
                    de_val = float(de)
                except ValueError:
                    de_val = None
            if de_val is not None:
                gc_ident_sum[(qname, ref_id)] += (qe - qs) * (1.0 - de_val)
                gc_ident_bp[(qname, ref_id)] += qe - qs

            qlens_from_paf.setdefault(qname, qlen)
            blocks[(qname, ref_id, strand)].append(
                Block(
                    qs=qs,
                    qe=qe,
                    rs=rs,
                    re=re_,
                    matches=matches,
                    aln_len=aln_len,
                    mapq=mapq,
                    strand=strand,
                    gene_id=None,
                    de=de_val,
                )
            )

    # Warn if no alignments were found
    if not blocks:
        logger.warning(
            "No valid alignments found in PAF file after filtering. "
            "Check if reference and query are compatible, or adjust filtering thresholds "
            f"(minlen={assign_minlen}, minmapq={assign_minmapq}, min_ident={assign_min_ident})."
        )

    result = _chains_to_evidence_and_segments(
        blocks=blocks,
        contig_lengths=contig_lengths,
        qlens_from_paf=qlens_from_paf,
        chain_q_gap=chain_q_gap,
        chain_r_gap=chain_r_gap,
        chain_diag_slop=chain_diag_slop,
        assign_min_ident=assign_min_ident,
        assign_chain_topk=assign_chain_topk,
        assign_chain_score=assign_chain_score,
        assign_chain_min_bp=assign_chain_min_bp,
        assign_ref_score=assign_ref_score,
        segments_strand_from_blocks=True,
        rlens_from_paf=rlens_from_paf,
    )
    if gc_ident_bp:
        result.qr_gc_ident = {k: gc_ident_sum[k] / n for k, n in gc_ident_bp.items() if n > 0}
        result.qr_gc_ident_bp = {k: n for k, n in gc_ident_bp.items() if n > 0}
    return result


def _filter_overlapping_hits_by_identity(
    blocks: dict[tuple[str, str, str], list[Block]],
) -> tuple[dict[tuple[str, str, str], list[Block]], int, int, dict[str, int]]:
    """
    Filter overlapping hits on each contig, keeping only the highest-identity hit.

    When multiple hits overlap (1+ bp) on the same query contig, only the hit with
    the highest identity (matches/aln_len) is retained. This removes "shadow" hits
    from homeologous genes that map to the same query region with lower identity.

    This is biologically important for polyploid genomes where homeologous gene
    copies may map to the same query region with different identities.

    Uses an interval tree for O(n log n) performance instead of O(n²) pairwise comparison.

    Args:
        blocks: Dict mapping (contig, ref_id, strand) -> list of Block objects

    Returns:
        Tuple of (filtered_blocks, total_hits_before, total_hits_removed, removed_per_contig)
    """
    # Group all blocks by contig (across all ref_ids)
    contig_hits: dict[str, list[tuple[tuple[str, str, str], Block]]] = defaultdict(list)
    for key, blk_list in blocks.items():
        contig = key[0]
        for blk in blk_list:
            contig_hits[contig].append((key, blk))

    total_before = sum(len(v) for v in contig_hits.values())
    total_removed = 0
    removed_per_contig: dict[str, int] = defaultdict(int)

    filtered_blocks: dict[tuple[str, str, str], list[Block]] = defaultdict(list)

    for contig, hits in contig_hits.items():
        if not hits:
            continue

        # Calculate identity for each hit and sort by identity descending (highest first)
        hits_with_ident = []
        for key, blk in hits:
            ident = blk.matches / blk.aln_len if blk.aln_len > 0 else 0.0
            hits_with_ident.append((blk.qs, blk.qe, ident, key, blk))

        # Sort by identity descending - process highest identity hits first
        hits_with_ident.sort(key=lambda x: -x[2])

        # Use interval tree for O(n log n) performance
        tree: IntervalTree = IntervalTree()
        kept_hits: list[tuple[tuple[str, str, str], Block]] = []

        for qs, qe, ident, key, blk in hits_with_ident:
            # Ensure valid interval (qe > qs)
            if qe <= qs:
                continue

            # Check if this hit overlaps with any existing higher-identity hit
            # Since we process in identity order, any existing interval has higher/equal identity
            overlapping = tree[qs:qe]

            if not overlapping:
                # No overlapping higher-identity hits - keep this one
                tree[qs:qe] = (ident, key, blk)
                kept_hits.append((key, blk))
            else:
                # Overlaps with higher-identity hit - filter this one out
                total_removed += 1
                removed_per_contig[contig] += 1

        # Add kept hits to filtered_blocks
        for key, blk in kept_hits:
            filtered_blocks[key].append(blk)

    return filtered_blocks, total_before, total_removed, dict(removed_per_contig)


def parse_miniprot_synteny_evidence_and_segments(
    miniprot_paf_gz: Path,
    contig_lengths: dict,
    tx2loc: dict,
    tx2gene: dict,
    assign_minlen: int,
    assign_minmapq: int,
    chain_q_gap: int,
    chain_r_gap: int,
    chain_diag_slop: int,
    assign_min_ident: float,
    assign_chain_topk: int,
    assign_chain_score: str,
    assign_chain_min_bp: int,
    assign_ref_score: str,
) -> ChainEvidenceResult:
    """Parse miniprot PAF file and build synteny chains for protein mode.

    Protein mode uses protein-anchored synteny based on miniprot alignments.
    Proteins are more conserved than nucleotide sequences, making this mode
    ideal for gene-level classification across distantly related species.

    Args:
        miniprot_paf_gz: Path to miniprot PAF file (plain or gzipped)
        contig_lengths: Query contig lengths dict
        tx2loc: Mapping of transcript ID -> (ref_id, start, end, strand) from GFF3
        tx2gene: Mapping of transcript ID -> gene ID from GFF3
        assign_minlen: Minimum target span (bp) on query contig
        assign_minmapq: Minimum mapping quality
        chain_q_gap: Max query gap between blocks in chain
        chain_r_gap: Max reference gap between blocks in chain
        chain_diag_slop: Max diagonal drift allowed in chain
        assign_min_ident: Minimum chain identity (gap-compressed with de tags, else matches/aln_len)
        assign_chain_topk: Number of top-scoring chains to consider per contig-ref pair
        assign_chain_score: Chain scoring method (matches/qbp_ident/matches_ident)
        assign_chain_min_bp: Minimum chain union-bp to keep
        assign_ref_score: Reference scoring method (topk/all)

    Returns:
        ChainEvidenceResult containing chains, segments, gene counts, and scoring information

    Note:
        In protein mode, miniprot PAF has qname=protein/transcript, tname=query contig.
        We map qname to reference chromosome coordinates via GFF3 transcript features,
        then build blocks in (query contig coordinate) vs (reference genomic coordinate) space.
        Overlapping hits are filtered by identity using interval trees (O(n log n)).
        Gate filtering requires ≥5 segments, ≥3 genes (configurable via CLI) because
        protein alignments produce many fragmented hits across a chromosome.
    """
    if assign_chain_topk < 1:
        raise ValueError("--assign-chain-topk must be >= 1")

    blocks = defaultdict(list)  # (contig, ref_id, strand) -> [Block,...]
    qlens_from_paf: dict[str, int] = {}  # contig -> tlen from PAF

    with open_maybe_gzip(miniprot_paf_gz, "rt") as f:
        for line in f:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 12:
                continue

            prot = fields[0]
            prot = prot.replace("mRNA:", "").replace("transcript:", "")
            tname = fields[5]  # target sequence = query contig

            try:
                tlen = int(fields[6])
                ts = int(fields[7])
                te = int(fields[8])
                matches = int(fields[9])
                aln_len = int(fields[10])
                mapq = int(fields[11])
            except ValueError:
                continue

            # Map protein/transcript -> reference location
            prot_keys = [prot, prot.split()[0], prot.split("|")[0]]
            loc = None
            gene_id = None
            for pk in prot_keys:
                if pk in tx2loc:
                    loc = tx2loc.get(pk)
                    gene_id = tx2gene.get(pk) or pk
                    break
            if loc is None:
                continue

            ref_id, rs0, re0, _rstrand = loc

            if te < ts:
                ts, te = te, ts
            if te <= ts:
                continue

            # In protein mode, interpret assign_minlen as minimum TARGET SPAN on the contig.
            tspan = te - ts
            if tspan < assign_minlen:
                continue
            if mapq < assign_minmapq:
                continue

            ident = (matches / aln_len) if aln_len > 0 else 0.0
            if ident < assign_min_ident:
                continue

            # Chaining in increasing "ref coordinate" space; force '+'.
            chain_strand = "+"

            qlens_from_paf.setdefault(tname, tlen)
            blocks[(tname, ref_id, chain_strand)].append(
                Block(
                    qs=ts,
                    qe=te,
                    rs=rs0,
                    re=re0,
                    matches=matches,
                    aln_len=aln_len,
                    mapq=mapq,
                    strand=chain_strand,
                    gene_id=gene_id,
                )
            )

    # Filter overlapping hits, keeping only highest-identity hit at each position
    blocks, n_before, n_removed, removed_per_contig = _filter_overlapping_hits_by_identity(blocks)
    if n_removed > 0:
        logger.info(f"Filtered {n_removed}/{n_before} overlapping protein hits by identity")
        # Show contigs with most filtered hits (helps identify potential issues)
        if removed_per_contig:
            top_contigs = sorted(removed_per_contig.items(), key=lambda x: -x[1])[:3]
            if top_contigs[0][1] > 10:  # Only show if significant filtering
                top_str = ", ".join(f"{c}:{n}" for c, n in top_contigs)
                logger.info(f"  Top filtered contigs: {top_str}")

    return _chains_to_evidence_and_segments(
        blocks=blocks,
        contig_lengths=contig_lengths,
        qlens_from_paf=qlens_from_paf,
        chain_q_gap=chain_q_gap,
        chain_r_gap=chain_r_gap,
        chain_diag_slop=chain_diag_slop,
        assign_min_ident=assign_min_ident,
        assign_chain_topk=assign_chain_topk,
        assign_chain_score=assign_chain_score,
        assign_chain_min_bp=assign_chain_min_bp,
        assign_ref_score=assign_ref_score,
        segments_strand_from_blocks=False,  # Don't use raw strand from blocks
        infer_strand_from_coords=True,  # Infer strand from query vs reference coordinate correlation
    )


def _chains_to_evidence_and_segments(
    blocks,
    contig_lengths,
    qlens_from_paf,
    chain_q_gap,
    chain_r_gap,
    chain_diag_slop,
    assign_min_ident,
    assign_chain_topk,
    assign_chain_score,
    assign_chain_min_bp,
    assign_ref_score: str,
    segments_strand_from_blocks: bool,
    infer_strand_from_coords: bool = False,
    rlens_from_paf: Optional[Dict[str, int]] = None,
) -> ChainEvidenceResult:
    # Precompute contig-level strand inference if needed
    # This uses ALL blocks for each (contig, ref_id) pair to determine orientation
    contig_ref_strand: dict[tuple[str, str], str] = {}
    if infer_strand_from_coords:
        # Get unique (contig, ref_id) pairs
        contig_ref_pairs = set()
        for (q, ref_id, _strand) in blocks.keys():
            contig_ref_pairs.add((q, ref_id))
        # Compute strand for each pair using all blocks
        for (q, ref_id) in contig_ref_pairs:
            contig_ref_strand[(q, ref_id)] = _infer_contig_strand_from_all_blocks(
                blocks, q, ref_id
            )

    # Evidence across kept chains
    qr_intervals = defaultdict(list)  # (q, ref_id) -> list[(qs,qe)]
    qr_ref_intervals = defaultdict(list)  # (q, ref_id) -> list[(rs,re)] for reference coverage
    qr_matches = defaultdict(int)
    qr_alnlen = defaultdict(int)
    qr_gc_sum = defaultdict(float)
    qr_gc_bp = defaultdict(int)
    qr_no_de = defaultdict(int)
    qr_gene_ids = defaultdict(set)  # (q, ref_id) -> set(gene_id)

    # Assignment weights
    qr_chain_weights = defaultdict(list)
    qr_best_chain_qbp = defaultdict(int)
    qr_best_chain_ident = defaultdict(float)
    qr_best_chain_weight = defaultdict(float)
    qr_nchains_kept = defaultdict(int)
    qr_weight_all = defaultdict(float)

    chain_segments_rows = []
    macro_block_rows = []

    for (q, ref_id, strand), blks in blocks.items():
        blks.sort(key=lambda b: (b.qs, b.qe))
        chains: list[Chain] = []
        chain_blocks: list[list[Block]] = []  # Track blocks per chain for strand inference

        for b in blks:
            diag = _diag_for_block(b)
            rpos = _rpos_for_chain_compat(b)

            best_i = None
            best_penalty = None

            for i, ch in enumerate(chains):
                qgap = b.qs - ch.last_qe
                if qgap > chain_q_gap:
                    continue

                rgap = rpos - ch.last_r
                if rgap < -chain_r_gap or rgap > chain_r_gap:
                    continue

                if abs(diag - ch.diag0) > chain_diag_slop:
                    continue

                penalty = abs(qgap) + abs(rgap) + (abs(diag - ch.diag0) // 10)
                if best_penalty is None or penalty < best_penalty:
                    best_penalty = penalty
                    best_i = i

            if best_i is None:
                gset: set[str] = set()
                if b.gene_id:
                    gset.add(str(b.gene_id))
                chains.append(
                    Chain(
                        last_qe=b.qe,
                        last_r=rpos,
                        diag0=diag,
                        q_intervals=[(b.qs, b.qe)],
                        matches_sum=b.matches,
                        alnlen_sum=b.aln_len,
                        gene_ids=gset,
                    )
                )
                _add_block_identity(chains[-1], b)
                chain_blocks.append([b])  # Start new block list for this chain
            else:
                ch = chains[best_i]
                if b.gene_id:
                    ch.gene_ids.add(str(b.gene_id))
                ch.last_qe = max(ch.last_qe, b.qe)
                ch.last_r = rpos
                ch.q_intervals.append((b.qs, b.qe))
                ch.matches_sum += b.matches
                ch.alnlen_sum += b.aln_len
                _add_block_identity(ch, b)
                chain_blocks[best_i].append(b)  # Add block to existing chain

        qlen = int(contig_lengths.get(q, 0) or qlens_from_paf.get(q, 0) or 0)
        chrom_id, sub = split_chrom_subgenome(ref_id)

        output_chain_id = 0
        for chain_idx, ch in enumerate(chains):
            merged, qbp, msum, alnsum = _finalize_chain(ch)

            if qbp <= 0 or alnsum <= 0 or not merged:
                continue
            if qbp < assign_chain_min_bp:
                continue

            ident = _identity(msum, alnsum, ch.gc_ident_sum, ch.gc_bp, ch.n_no_de)
            if ident < assign_min_ident:
                continue

            w = _chain_weight(qbp=qbp, matches=msum, alnlen=alnsum,
                              mode=assign_chain_score, ident=ident)
            if w <= 0:
                continue

            output_chain_id += 1

            # Determine strand for this chain
            if segments_strand_from_blocks:
                seg_strand = strand
            elif infer_strand_from_coords:
                # Use precomputed contig-level strand (based on all blocks for this contig-ref pair)
                seg_strand = contig_ref_strand.get((q, ref_id), "+")
            else:
                seg_strand = "+"

            # Macro block spanning the full merged chain extent on the contig
            qstart = min(s for s, _e in merged)
            qend = max(e for _s, e in merged)
            qspan = max(0, qend - qstart)
            nseg = len(merged)
            gene_count_chain = len(ch.gene_ids) if ch.gene_ids else 0

            # Reference coordinate range for this chain, and the merged
            # reference intervals of its blocks: a chain of repeat copies
            # can join hits megabases apart on the reference, so the range
            # overstates how much reference sequence the chain covers.
            ch_blocks_for_ref = chain_blocks[chain_idx]
            ref_start = min(blk.rs for blk in ch_blocks_for_ref)
            ref_end = max(blk.re for blk in ch_blocks_for_ref)
            ref_merged, _ = merge_intervals(
                [(blk.rs, blk.re) for blk in ch_blocks_for_ref])

            macro_block_rows.append(
                (
                    q,
                    qlen,
                    ref_id,
                    chrom_id,
                    sub,
                    seg_strand,
                    output_chain_id,
                    qstart,
                    qend,
                    qspan,
                    qbp,
                    msum,
                    alnsum,
                    f"{ident:.6f}",
                    f"{w:.3f}",
                    nseg,
                    gene_count_chain,
                    ref_start,
                    ref_end,
                    tuple(ref_merged),
                    tuple(merged),
                    # The chain's own orientation, for collinearity: with
                    # contig-level strands (protein mode) seg_strand is the
                    # same for every chain of the pair
                    (seg_strand if segments_strand_from_blocks
                     else _orientation_from_coords(ch_blocks_for_ref) or seg_strand),
                )
            )

            key_qr = (q, ref_id)
            if ch.gene_ids:
                qr_gene_ids[key_qr].update(ch.gene_ids)
            qr_intervals[key_qr].extend(merged)
            qr_matches[key_qr] += msum
            qr_alnlen[key_qr] += alnsum
            qr_gc_sum[key_qr] += ch.gc_ident_sum
            qr_gc_bp[key_qr] += ch.gc_bp
            qr_no_de[key_qr] += ch.n_no_de

            # Track reference intervals for reference coverage calculation
            ch_blocks = chain_blocks[chain_idx]
            for blk in ch_blocks:
                qr_ref_intervals[key_qr].append((blk.rs, blk.re))

            qr_chain_weights[key_qr].append(w)
            qr_weight_all[key_qr] += w
            qr_nchains_kept[key_qr] += 1

            if w > qr_best_chain_weight[key_qr]:
                qr_best_chain_weight[key_qr] = w
                qr_best_chain_qbp[key_qr] = qbp
                qr_best_chain_ident[key_qr] = ident

            for (s, e) in merged:
                chain_segments_rows.append((q, qlen, chrom_id, sub, seg_strand, output_chain_id, s, e))

    # finalize per-(q,ref_id) union bp
    qr_union_bp = defaultdict(int)
    for key, ivs in qr_intervals.items():
        _m, total = merge_intervals(ivs)
        qr_union_bp[key] = total

    # finalize per-(q,ref_id) reference span bp for reference coverage
    qr_ref_span_bp = defaultdict(int)
    for key, ivs in qr_ref_intervals.items():
        _m, total = merge_intervals(ivs)
        qr_ref_span_bp[key] = total

    # finalize per-(q,ref_id) reference coordinate ranges for scaffolding
    qr_ref_ranges: dict[tuple[str, str], tuple[int, int]] = {}
    for key, ivs in qr_ref_intervals.items():
        if ivs:
            qr_ref_ranges[key] = (min(s for s, _ in ivs), max(e for _, e in ivs))

    # Collinearity score per (contig, ref_id), and the blocks it rests on
    rows_by_pair: dict[tuple[str, str], list[tuple]] = defaultdict(list)
    for row in macro_block_rows:
        if len(row) >= 19:
            rows_by_pair[(row[0], row[2])].append(row)
    qr_collinearity: dict[tuple[str, str], float] = {}
    qr_collinearity_blocks: dict[tuple[str, str], int] = {}
    for pair, pair_rows in rows_by_pair.items():
        score, n_blocks = collinearity_from_rows(pair_rows)
        if score is not None:
            qr_collinearity[pair] = score
            qr_collinearity_blocks[pair] = n_blocks

    contig_total = defaultdict(int)
    contig_refs = defaultdict(set)
    for (q, ref_id), ubp in qr_union_bp.items():
        contig_total[q] += ubp
        contig_refs[q].add(ref_id)

    qr_score_topk = defaultdict(float)
    for key, ws in qr_chain_weights.items():
        ws_sorted = sorted(ws, reverse=True)
        qr_score_topk[key] = float(sum(ws_sorted[:assign_chain_topk]))

    if assign_ref_score == "all":
        qr_ref_score = qr_weight_all
    elif assign_ref_score == "topk":
        qr_ref_score = qr_score_topk
    else:
        raise ValueError(f"Unknown assign_ref_score: {assign_ref_score}")

    # Assign best_ref using reference span fraction (ref_span_bp / ref_length).
    # Falls back to raw score when reference lengths are unavailable (protein
    # mode).  Organelle references are excluded from the candidate set: their
    # short ref_len inflates span_frac so a small NUMT/NUPT-like alignment can
    # outrank a megabase-scale alignment to a nuclear chromosome whose chains
    # are fragmented across the reference.  Organelle contigs are classified
    # by the BLAST organelle pipeline rather than by best_ref.
    qr_span_frac: dict[tuple[str, str], float] = {}
    if rlens_from_paf:
        for (q, ref_id), ref_span in qr_ref_span_bp.items():
            if not is_nuclear_chromosome(ref_id):
                continue
            rlen = rlens_from_paf.get(ref_id, 0)
            if rlen > 0:
                qr_span_frac[(q, ref_id)] = ref_span / rlen

    if qr_span_frac:
        scoring = qr_span_frac
    else:
        scoring = {
            k: v for k, v in qr_ref_score.items()
            if is_nuclear_chromosome(k[1])
        }

    best_ref = defaultdict(str)
    best_score = defaultdict(float)
    best_bp = defaultdict(int)

    second_ref = defaultdict(str)
    second_score = defaultdict(float)
    second_bp = defaultdict(int)

    for (q, ref_id), score in scoring.items():
        ubp = int(qr_union_bp.get((q, ref_id), 0) or 0)
        if score > best_score[q]:
            second_score[q] = best_score[q]
            second_ref[q] = best_ref[q]
            second_bp[q] = best_bp[q]

            best_score[q] = score
            best_ref[q] = ref_id
            best_bp[q] = ubp
        elif score > second_score[q]:
            second_score[q] = score
            second_ref[q] = ref_id
            second_bp[q] = ubp

    qr_ident = {
        key: _identity(qr_matches[key], qr_alnlen[key], qr_gc_sum[key],
                       qr_gc_bp[key], qr_no_de[key])
        for key in qr_union_bp
    }

    chain_summary_rows = []
    for (q, ref_id), _ubp in qr_union_bp.items():
        ubp = int(qr_union_bp.get((q, ref_id), 0) or 0)
        msum = int(qr_matches.get((q, ref_id), 0) or 0)
        alnsum = int(qr_alnlen.get((q, ref_id), 0) or 0)
        ident = qr_ident[(q, ref_id)]
        gene_count_ref = len(qr_gene_ids.get((q, ref_id), set()))

        w_all = float(qr_weight_all.get((q, ref_id), 0.0) or 0.0)
        w_topk = float(qr_score_topk.get((q, ref_id), 0.0) or 0.0)
        nch = int(qr_nchains_kept.get((q, ref_id), 0) or 0)
        bqbp = int(qr_best_chain_qbp.get((q, ref_id), 0) or 0)
        bident = float(qr_best_chain_ident.get((q, ref_id), 0.0) or 0.0)
        bw = float(qr_best_chain_weight.get((q, ref_id), 0.0) or 0.0)

        chrom_id, sub = split_chrom_subgenome(ref_id)
        collin = qr_collinearity.get((q, ref_id))
        chain_summary_rows.append(
            (
                q,
                ref_id,
                chrom_id,
                sub,
                ubp,
                msum,
                alnsum,
                ident,
                gene_count_ref,
                nch,
                w_topk,
                w_all,
                bw,
                bqbp,
                bident,
                collin,
                qr_collinearity_blocks.get((q, ref_id)),
            )
        )

    qr_gene_count = {k: len(v) for k, v in qr_gene_ids.items()}

    return ChainEvidenceResult(
        qlens_from_paf=dict(qlens_from_paf),
        qr_union_bp=dict(qr_union_bp),
        qr_matches=dict(qr_matches),
        qr_alnlen=dict(qr_alnlen),
        qr_gene_count=qr_gene_count,
        contig_total=dict(contig_total),
        contig_refs=dict(contig_refs),
        qr_score_topk=dict(qr_score_topk),
        qr_weight_all=dict(qr_weight_all),
        qr_nchains_kept=dict(qr_nchains_kept),
        best_ref=dict(best_ref),
        best_score=dict(best_score),
        best_bp=dict(best_bp),
        second_ref=dict(second_ref),
        second_score=dict(second_score),
        second_bp=dict(second_bp),
        chain_segments_rows=chain_segments_rows,
        macro_block_rows=macro_block_rows,
        chain_summary_rows=chain_summary_rows,
        qr_ref_span_bp=dict(qr_ref_span_bp),
        qr_best_chain_ident=dict(qr_best_chain_ident),
        qr_ident=qr_ident,
        qr_ref_ranges=qr_ref_ranges,
        qr_collinearity=qr_collinearity if qr_collinearity else None,
        qr_collinearity_blocks=qr_collinearity_blocks if qr_collinearity_blocks else None,
    )
