#!/usr/bin/env python3
"""Reference-guided scaffolding for dnadis.

Produces chromosome-scale pseudomolecules by:
1. Grouping contigs by assigned reference chromosome
2. Placing fragments into scaffold gaps (runs of >=10 N) of the group's
   chromosome contigs where the reference positions of the gap flanks
   bracket them
3. Running RagTag scaffold per chromosome (if available)
4. Falling back to built-in reference-position-based ordering otherwise
5. Producing AGP 2.0 output describing scaffold structure
"""
from __future__ import annotations

import shutil
import statistics
import subprocess
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional, Set, Tuple

from dnadis.models import ContigClassification
from dnadis.utils.io_utils import have_exe, merge_intervals
from dnadis.utils.logging_config import get_logger
from dnadis.utils.reference_utils import (
    is_nuclear_chromosome,
    is_sex_chromosome,
    split_chrom_subgenome,
)
from dnadis.utils.sequence_utils import (
    read_fasta_sequences,
    reverse_complement,
    write_fasta,
    write_filtered_fasta,
)

logger = get_logger("scaffolding")


# ---------------------------------------------------------------------------
# AGP output
# ---------------------------------------------------------------------------

def orientations_from_agp(agp_lines: List[str]) -> Dict[str, bool]:
    """Extract per-contig orientation from AGP component lines.

    Returns:
        Dict mapping component_id -> is_reversed (True if AGP orientation is '-').
    """
    result: Dict[str, bool] = {}
    for line in agp_lines:
        if line.startswith("#"):
            continue
        fields = line.split("\t")
        if len(fields) < 9 or fields[4] != "W":
            continue
        component_id = fields[5]
        orientation = fields[8]
        result[component_id] = (orientation == "-")
    return result


def write_agp(agp_lines: List[str], output_path: Path) -> None:
    """Write AGP 2.0 file.

    Args:
        agp_lines: List of tab-delimited AGP lines (without trailing newline).
        output_path: Output file path.
    """
    with output_path.open("w") as fh:
        fh.write("##agp-version\t2.0\n")
        for line in agp_lines:
            fh.write(line + "\n")


def _agp_component_line(
    scaffold_name: str,
    scaffold_start: int,
    scaffold_end: int,
    part_number: int,
    component_id: str,
    component_start: int,
    component_end: int,
    orientation: str,
) -> str:
    """Create an AGP W (component) line."""
    return "\t".join(map(str, [
        scaffold_name,
        scaffold_start,
        scaffold_end,
        part_number,
        "W",
        component_id,
        component_start,
        component_end,
        orientation,
    ]))


def _agp_gap_line(
    scaffold_name: str,
    scaffold_start: int,
    scaffold_end: int,
    part_number: int,
    gap_length: int,
    evidence: str = "align_genus",
) -> str:
    """Create an AGP N (gap) line (``evidence``: its linkage evidence)."""
    return "\t".join(map(str, [
        scaffold_name,
        scaffold_start,
        scaffold_end,
        part_number,
        "N",
        gap_length,
        "scaffold",
        "yes",
        evidence or "align_genus",
    ]))


# A scaffold is laid out as a list of parts: ("W", component, beg, end,
# orientation) with 1-based inclusive component coordinates, or a gap,
# ("N", evidence, 0, 0, ""), with the AGP linkage evidence of the join it
# makes (empty: ``align_genus``).  A contig with fragments placed into its input gaps
# is a "composite": its parts in its own forward orientation, which replace
# its full-length W part wherever the contig is laid out.
_Part = Tuple[str, str, int, int, str]
_GAP_PART: _Part = ("N", "", 0, 0, "")
_FLIP = {"+": "-", "-": "+"}


def _flip_parts(parts: List[_Part]) -> List[_Part]:
    """Parts of the reverse complement of a layout."""
    return [
        (k, c, b, e, _FLIP[o] if k == "W" else o) for (k, c, b, e, o) in reversed(parts)
    ]


def _expand_composites(
    parts: List[_Part], composites: Dict[str, List[_Part]],
) -> List[_Part]:
    """Replace each W part of a composite contig with the composite's parts."""
    if not composites:
        return parts
    out: List[_Part] = []
    for part in parts:
        sub = composites.get(part[1]) if part[0] == "W" else None
        if sub is None:
            out.append(part)
        else:
            out.extend(sub if part[4] == "+" else _flip_parts(sub))
    return out


def _render_parts(
    scaffold_name: str,
    parts: List[_Part],
    query_seqs: Dict[str, str],
    gap_size: int,
) -> Tuple[str, List[str]]:
    """Scaffold sequence and AGP lines for a layout.

    Components missing from ``query_seqs`` are skipped; gaps are written as
    ``gap_size`` N, never at either end and never two in a row.
    """
    pieces: List[str] = []
    rows: List[Tuple[str, int, int, str, int, int, str]] = []
    for kind, comp, beg, end, orient in parts:
        if kind == "N":
            if gap_size > 0 and rows and rows[-1][0] == "W":
                rows.append(("N", 0, 0, comp, 0, 0, ""))
                pieces.append("N" * gap_size)
            continue
        seq = query_seqs.get(comp, "")
        if not seq or beg > end:
            continue
        sub = seq[beg - 1:end]
        if orient == "-":
            sub = reverse_complement(sub)
        rows.append(("W", 0, 0, comp, beg, end, orient))
        pieces.append(sub)
    if rows and rows[-1][0] == "N":
        rows.pop()
        pieces.pop()

    agp_lines: List[str] = []
    pos = 1
    for part_num, (row, piece) in enumerate(zip(rows, pieces), start=1):
        end_pos = pos + len(piece) - 1
        if row[0] == "N":
            agp_lines.append(_agp_gap_line(
                scaffold_name, pos, end_pos, part_num, gap_size, row[3] or "align_genus",
            ))
        else:
            _, _, _, comp, beg, end, orient = row
            agp_lines.append(_agp_component_line(
                scaffold_name, pos, end_pos, part_num, comp, beg, end, orient,
            ))
        pos = end_pos + 1
    return "".join(pieces), agp_lines


# ---------------------------------------------------------------------------
# Placement of fragments into input scaffold gaps
# ---------------------------------------------------------------------------

# Reference slack at each side of a gap's bracket.  Flank and fragment
# positions come from macro blocks, whose ends are coarse when the reference
# is divergent.
BRACKET_SLACK = 50_000

# Macro blocks shorter than this are not used as gap flanks: in divergent,
# repeat-rich stretches, short blocks often align far from their neighbours
# on the reference.
MIN_FLANK_BP = 20_000

# A fragment with at least this much of its sequence in macro blocks on
# other chromosomes (``_off_target_bp``) is not placed into a gap, since
# placing it would insert that sequence into the chromosome.  It equals
# BRACKET_SLACK: off-target sequence shorter than that is within the
# reference imprecision placement accepts at each side of a gap.
OFF_TARGET_MAX_BP = BRACKET_SLACK

# A flank block shorter than this, on the strand opposite both the other
# flank and the next block out on its own side, is passed over for that next
# block: a short inverted stretch at the edge of a gap would otherwise turn
# the bracket into an opposite-strand one, which a fragment from inside the
# bracket cannot fit.  A fragment overlapping the passed-over block, or a
# block between it and the next one, on the reference by at least half that
# block's span is not placed, since the anchor already holds that sequence.
INVERTED_STUB_BP = 50_000


@dataclass(frozen=True)
class _RefBlock:
    """A macro block of one contig on one reference chromosome."""

    qstart: int
    qend: int
    strand: str
    ref_start: int
    ref_end: int
    bp: int


def _index_ref_blocks(macro_block_rows) -> Dict[Tuple[str, str], List[_RefBlock]]:
    """(contig original name, ref_id) -> macro blocks with reference coordinates.

    Rows without reference coordinates (older 17-field tuples) are skipped.
    """
    out: Dict[Tuple[str, str], List[_RefBlock]] = defaultdict(list)
    for row in macro_block_rows or ():
        if len(row) < 19:
            continue
        ref_start, ref_end = row[17], row[18]
        if ref_start is None or ref_end is None:
            continue
        out[(row[0], row[2])].append(_RefBlock(
            qstart=int(row[7]), qend=int(row[8]), strand=row[5],
            ref_start=int(ref_start), ref_end=int(ref_end), bp=int(row[10]),
        ))
    return dict(out)


@dataclass(frozen=True)
class _GapBracket:
    """Reference positions at the two sides of an input gap in an anchor.

    ``left_ref``/``right_ref`` are the reference positions at the gap-side
    ends of the nearest flank blocks before and after the gap (in anchor
    coordinates); ``left_strand``/``right_strand`` are those blocks' strands.
    """

    anchor: str
    gap: Tuple[int, int]
    left_ref: int
    right_ref: int
    left_strand: str
    right_strand: str
    passed_over: Tuple[Tuple[int, int], ...] = ()

    @property
    def lo(self) -> int:
        return min(self.left_ref, self.right_ref)

    @property
    def hi(self) -> int:
        return max(self.left_ref, self.right_ref)

    def fit(
        self, fs: int, fe: int, strand: str,
    ) -> Optional[Tuple[str, Tuple[int, int]]]:
        """Whether a fragment with reference footprint [fs, fe) and dominant
        strand ``strand`` fits this gap: (orientation in the anchor, sort key
        for fragments sharing the gap), or None.

        With flanks on one strand, the footprint must lie between the flanks'
        reference positions (``BRACKET_SLACK`` at each side).  With flanks on
        opposite strands (a rearrangement next to the gap), the fragment must
        continue the reference from exactly one flank: lie on the side of its
        reference position that the flank runs toward, starting within
        ``BRACKET_SLACK`` of it.  It is oriented with that flank and laid out
        next to it.  A fragment overlapping the reference span of a block
        passed over at the gap edge (``passed_over``) by at least half that
        span does not fit.
        """
        for ss, se in self.passed_over:
            if 2 * (min(fe, se) - max(fs, ss)) >= se - ss:
                return None
        if self.left_strand == self.right_strand:
            if not (self.lo - BRACKET_SLACK <= fs and fe <= self.hi + BRACKET_SLACK):
                return None
            orient = "+" if strand == self.left_strand else "-"
            mid = fs + fe
            return orient, (0, mid if self.right_ref >= self.left_ref else -mid)

        def continues(ref: int, toward_higher: bool) -> Optional[int]:
            dist = fs - ref if toward_higher else ref - fe
            return dist if -BRACKET_SLACK <= dist <= BRACKET_SLACK else None

        # A + block runs toward higher reference positions; the sequence after
        # a left flank continues its direction, the sequence before a right
        # flank precedes it.
        d_left = continues(self.left_ref, self.left_strand == "+")
        d_right = continues(self.right_ref, self.right_strand == "-")
        if (d_left is None) == (d_right is None):
            return None
        if d_left is not None:
            return ("+" if strand == self.left_strand else "-"), (0, d_left)
        return ("+" if strand == self.right_strand else "-"), (1, -d_right)


def _gap_bracket(
    anchor: str, gap: Tuple[int, int], blocks: List[_RefBlock],
) -> Optional[_GapBracket]:
    """The bracket of one gap, or None when the gap leaves no reference
    sequence open: a flank block aligns across it, it has no flank block on
    one side, or flanks on the same strand run backwards on the reference
    by more than ``BRACKET_SLACK`` (the sequence on both sides already
    covers what lies between).  Blocks
    shorter than ``MIN_FLANK_BP`` are ignored, and a short inverted block at
    the gap edge is passed over (``INVERTED_STUB_BP``).
    """
    gs, ge = gap
    lefts: List[_RefBlock] = []
    rights: List[_RefBlock] = []
    for b in blocks:
        if b.bp < MIN_FLANK_BP:
            continue
        if b.qstart < gs and b.qend > ge:
            return None
        (lefts if b.qstart < gs else rights).append(b)
    if not lefts or not rights:
        return None
    lefts.sort(key=lambda b: -b.qend)
    rights.sort(key=lambda b: b.qstart)
    left, right = lefts[0], rights[0]
    passed_over: Tuple[Tuple[int, int], ...] = ()
    if left.strand != right.strand:
        between: Optional[Tuple[int, int]] = None
        stub: Optional[_RefBlock] = None
        if (left.bp < INVERTED_STUB_BP and len(lefts) > 1
                and lefts[1].strand == right.strand and right.bp >= INVERTED_STUB_BP):
            stub, between, left = left, (lefts[1].qend, gs), lefts[1]
        elif (right.bp < INVERTED_STUB_BP and len(rights) > 1
                and rights[1].strand == left.strand and left.bp >= INVERTED_STUB_BP):
            stub, between, right = right, (ge, rights[1].qstart), rights[1]
        if stub is not None and between is not None:
            # The stub (which can overlap the new flank on the contig) and
            # any shorter blocks between it and the new flank.
            passed_over = tuple(sorted({(stub.ref_start, stub.ref_end)} | {
                (b.ref_start, b.ref_end) for b in blocks
                if b.qstart >= between[0] and b.qend <= between[1]
            }))
    left_ref = left.ref_end if left.strand == "+" else left.ref_start
    right_ref = right.ref_start if right.strand == "+" else right.ref_end
    if left.strand == right.strand:
        step = right_ref - left_ref if left.strand == "+" else left_ref - right_ref
        if step < -BRACKET_SLACK:
            return None
    return _GapBracket(
        anchor, gap, left_ref, right_ref, left.strand, right.strand,
        passed_over,
    )


def _dominant_strand(blocks: List[_RefBlock]) -> str:
    plus = sum(b.bp for b in blocks if b.strand == "+")
    minus = sum(b.bp for b in blocks if b.strand == "-")
    return "+" if plus >= minus else "-"


def _off_target_bp(blocks_by_ref: Dict[str, List[_RefBlock]], ref_id: str) -> int:
    """Contig bp in macro blocks on nuclear chromosomes with another
    chromosome number than ``ref_id`` and in none on ``ref_id``'s chromosome
    number (block spans on the contig), from one contig's blocks by reference.

    Blocks on any subgenome of the same chromosome number count as on
    target: a fragment aligns to both homeologs over the same stretch, and to
    the homeolog alone where its own subgenome's reference is divergent or
    lacks the segment.  For a sex chromosome, blocks on the other sex
    chromosomes count as on target too (pseudoautosomal and other
    gametologous stretches align to both).  Blocks on organelles and
    unplaced reference sequences are not counted (plastid- and
    mitochondrion-derived insertions in nuclear chromosomes).
    """
    chrom = split_chrom_subgenome(ref_id)[0]
    sex = is_sex_chromosome(ref_id)
    own: List[Tuple[int, int]] = []
    other: List[Tuple[int, int]] = []
    for r, blocks in blocks_by_ref.items():
        if split_chrom_subgenome(r)[0] == chrom or (sex and is_sex_chromosome(r)):
            own.extend((b.qstart, b.qend) for b in blocks)
        elif is_nuclear_chromosome(r):
            other.extend((b.qstart, b.qend) for b in blocks)
    if not other:
        return 0
    return merge_intervals(own + other)[1] - merge_intervals(own)[1]


def _place_fragments_in_gaps(
    anchors: List[str],
    fragments: List[str],
    ref_id: str,
    query_gaps: Dict[str, List[Tuple[int, int]]],
    ref_blocks: Dict[Tuple[str, str], List[_RefBlock]],
    query_lengths: Dict[str, int],
    hic=None,
) -> Tuple[Dict[str, List[_Part]], Dict[str, str], Dict[str, str]]:
    """Place fragments into the input scaffold gaps of anchor contigs.

    Fragments with at least ``OFF_TARGET_MAX_BP`` in macro blocks on other
    chromosomes only (``_off_target_bp``) are not placed: their sequence
    from other chromosomes would be inserted with them.  The contig_summary
    ``chimeric`` flag is not used: its fractions are of the bp summed over
    references, so a fragment aligned to both homeologs is flagged.

    A fragment's reference footprint on ``ref_id`` runs from its first to its
    last macro block, and its strand is the dominant one.  It is placed into
    a gap when it fits that gap (``_GapBracket.fit``) and no other gap of the
    group's anchors.  Fragments sharing a gap are laid out along the
    reference from the left flank to the right (with opposite-strand flanks,
    those continuing the left flank first); if two of them overlap on the
    reference by at least half the shorter footprint, none of that gap's
    fragments are placed.  Each filled gap becomes fragment(s) between
    gaps of the scaffolder's gap size.

    With ``hic`` (a ``ScaffoldHic``), no fragment goes into a locked gap
    (``ScaffoldHic.gap_lock()``: a curator join, or Hi-C supporting the
    join of the two sides), and the joins of the fragments placed are scored
    (``ScaffoldHic.fill()``): a fragment of a vetoed join is not placed
    (``hic_absent`` or ``hic_other_partner``), and the gaps of accepted joins carry
    ``proximity_ligation`` evidence.

    Args:
        anchors: chrom_assigned contigs of the group (original names).
        fragments: Other group members that may be placed.
        ref_id: The group's reference chromosome.
        query_gaps: Contig -> 0-based half-open N runs.
        ref_blocks: From ``_index_ref_blocks``.
        query_lengths: Contig -> length.

    Returns:
        (composites, placed, unplaced) where ``composites`` maps an anchor to
        its parts with fragments in its gaps, ``placed`` maps each placed
        fragment to a log description, and ``unplaced`` maps each fragment
        that was not placed to ``chimeric_fragment``, ``gap_ambiguous`` (it
        fits several gaps, or overlaps another fragment fitting the same gap),
        ``no_gap_bracket``, or with ``hic`` ``curator_join_gap``,
        ``hic_gap_supported``, ``hic_absent`` or ``hic_other_partner``.
    """
    brackets: List[_GapBracket] = []
    for anchor in anchors:
        blocks = ref_blocks.get((anchor, ref_id), [])
        for gap in query_gaps.get(anchor, ()):
            br = _gap_bracket(anchor, gap, blocks)
            if br is not None:
                brackets.append(br)

    footprint: Dict[str, Tuple[int, int]] = {}
    unplaced: Dict[str, str] = {}
    by_gap: Dict[Tuple[str, Tuple[int, int]], List[Tuple[Tuple[int, int], str, str]]] = (
        defaultdict(list)
    )
    bracket_of: Dict[Tuple[str, Tuple[int, int]], _GapBracket] = {}
    frag_set = set(fragments)
    frag_blocks: Dict[str, Dict[str, List[_RefBlock]]] = defaultdict(dict)
    for (contig, ref), blocks in ref_blocks.items():
        if contig in frag_set:
            frag_blocks[contig][ref] = blocks
    for frag in fragments:
        off_target = _off_target_bp(frag_blocks.get(frag, {}), ref_id)
        if off_target >= OFF_TARGET_MAX_BP:
            unplaced[frag] = "chimeric_fragment"
            logger.info(
                f"Not placing {frag} into a gap: {off_target:,} bp aligned "
                f"only to other chromosomes"
            )
            continue
        blocks = ref_blocks.get((frag, ref_id), [])
        hits = []
        if blocks:
            fs = min(b.ref_start for b in blocks)
            fe = max(b.ref_end for b in blocks)
            footprint[frag] = (fs, fe)
            strand = _dominant_strand(blocks)
            for br in brackets:
                fit = br.fit(fs, fe, strand)
                if fit is not None:
                    hits.append((br, fit))
        if len(hits) != 1:
            unplaced[frag] = "gap_ambiguous" if hits else "no_gap_bracket"
            continue
        br, (orient, key) = hits[0]
        by_gap[(br.anchor, br.gap)].append((key, frag, orient))
        bracket_of[(br.anchor, br.gap)] = br

    def _overlap(a: Tuple[int, int], b: Tuple[int, int]) -> float:
        ov = min(a[1], b[1]) - max(a[0], b[0])
        shorter = min(a[1] - a[0], b[1] - b[0])
        return ov / shorter if shorter > 0 else 0.0

    fills: Dict[str, List[Tuple[Tuple[int, int], List[Tuple[str, str]], List[str]]]] = (
        defaultdict(list)
    )
    placed: Dict[str, str] = {}
    for (anchor, gap), entries in sorted(by_gap.items()):
        frags = [f for _, f, _ in entries]
        if any(
            _overlap(footprint[a], footprint[b]) >= 0.5
            for i, a in enumerate(frags) for b in frags[i + 1:]
        ):
            for f in frags:
                unplaced[f] = "gap_ambiguous"
            continue
        br = bracket_of[(anchor, gap)]
        oriented = [(f, orient) for _, f, orient in sorted(entries)]
        evidence = [""] * (len(oriented) + 1)
        if hic is not None:
            lock = hic.gap_lock(anchor, gap)
            if lock:
                for f in frags:
                    unplaced[f] = lock
                logger.info(
                    f"Not placing {', '.join(frags)} into gap {anchor}:{gap[0] + 1}-{gap[1]}: "
                    + ("a curator join" if lock == "curator_join_gap"
                       else "Hi-C supports the join of its two sides")
                )
                continue
            oriented, evidence = _hic_fill(hic, anchor, gap, oriented, unplaced, query_lengths)
            if not oriented:
                continue
        for f, orient in oriented:
            fs, fe = footprint[f]
            placed[f] = (
                f"gap {anchor}:{gap[0] + 1}-{gap[1]} (flanks at reference "
                f"{br.left_ref + 1:,} {br.left_strand} / {br.right_ref + 1:,} "
                f"{br.right_strand}; fragment {fs + 1:,}-{fe:,}, placed {orient})"
            )
        fills[anchor].append((gap, oriented, evidence))

    composites: Dict[str, List[_Part]] = {}
    for anchor, gap_fills in fills.items():
        parts: List[_Part] = []
        prev = 0
        for (gs, ge), oriented, evidence in sorted(gap_fills):
            parts.append(("W", anchor, prev + 1, gs, "+"))
            for (f, orient), ev in zip(oriented, evidence):
                parts.append(("N", ev, 0, 0, ""))
                parts.append(("W", f, 1, query_lengths[f], orient))
            parts.append(("N", evidence[-1], 0, 0, ""))
            prev = ge
        parts.append(("W", anchor, prev + 1, query_lengths[anchor], "+"))
        composites[anchor] = parts
    return composites, placed, unplaced


def _hic_fill(
    hic,
    anchor: str,
    gap: Tuple[int, int],
    oriented: List[Tuple[str, str]],
    unplaced: Dict[str, str],
    query_lengths: Dict[str, int],
) -> Tuple[List[Tuple[str, str]], List[str]]:
    """The fragments of one gap fill that stay, and the linkage evidence of
    each of their joins (one more than fragments), after leaving out a
    fragment of each vetoed join in turn: next to a flank, the fragment;
    between two fragments, as ``choose_out()`` decides (a join it keeps stays
    on the reference, ``hic_rival_behind``)."""
    from dnadis.hic import joins as hj
    from dnadis.hic.scaffold_joins import (EVIDENCE_HIC, EVIDENCE_REFERENCE, choose_out,
                                          kept_on_reference)

    chain = list(oriented)
    rows = []
    kept: Set[Tuple[str, str]] = set()     # vetoed joins choose_out() keeps
    while chain:
        scores = hic.fill(anchor, gap, chain)
        out = js = None
        for k, s in enumerate(scores):
            if s.verdict != hj.VETO or (s.left, s.right) in kept:
                continue
            if k == 0:
                out = chain[0][0]
            elif k == len(chain):
                out = chain[-1][0]
            else:
                out = choose_out(s, chain[k - 1][0], chain[k][0], [c for c, _ in chain],
                                 query_lengths, (scores[k - 1].reason, scores[k + 1].reason))
            if out is not None:
                js = s
                break
            kept.add((s.left, s.right))
        if out is None:
            break
        unplaced[out] = js.reason
        rows.append(hj.join_row(anchor, "gap_fill", js, f"not_placed:{out}"))
        why = hj.veto_why(js.reason)
        logger.info(f"Not placing {out} into gap {anchor}:{gap[0] + 1}-{gap[1]}: {why} "
                    f"({js.left} - {js.right}: {js.verdict})")
        chain = [x for x in chain if x[0] != out]
    if not chain:
        hic.add_rows(rows)
        return [], []
    evidence = []
    for js in scores:
        if js.verdict == hj.VETO:          # kept by choose_out(): on the reference
            js = kept_on_reference(js)
            logger.warning(f"Gap {anchor}:{gap[0] + 1}-{gap[1]}: join {js.left} - {js.right} "
                           f"left on the reference: Hi-C links an end to the fragment on the "
                           f"other side of its own, which may be reversed (see scaffold_joins.tsv)")
        rows.append(hj.join_row(anchor, "gap_fill", js, "joined"))
        evidence.append(EVIDENCE_HIC if js.verdict == hj.ACCEPT else EVIDENCE_REFERENCE)
    hic.add_rows(rows)
    return chain, evidence


# ---------------------------------------------------------------------------
# Contig grouping
# ---------------------------------------------------------------------------

def _group_contigs_by_ref_chrom(
    classifications: List[ContigClassification],
    best_ref: Dict[str, str],
    contig_refs: Dict[str, Set[str]],
) -> Dict[str, List[str]]:
    """Group contigs by target reference chromosome for scaffolding.

    Chromosome-assigned contigs go to their assigned ref.
    Candidate pool (chrom_fragment only) goes to their assigned_ref_id —
    these are unique chromosomal arms too short to be full chromosomes.
    chrom_debris is excluded: it is redundant with already-placed sequence,
    so scaffolding it would duplicate sequence in the pseudomolecule.

    Returns:
        Dict mapping ref_id -> list of contig original names.
    """
    groups: Dict[str, List[str]] = defaultdict(list)

    # First pass: assigned chromosomes
    assigned_contigs: Set[str] = set()
    for clf in classifications:
        if clf.classification == "chrom_assigned" and clf.assigned_ref_id:
            groups[clf.assigned_ref_id].append(clf.original_name)
            assigned_contigs.add(clf.original_name)

    # Second pass: only chrom_fragment contigs are scaffolding candidates
    for clf in classifications:
        if clf.original_name in assigned_contigs:
            continue
        if clf.classification != "chrom_fragment":
            continue

        ref_id = clf.assigned_ref_id or best_ref.get(clf.original_name, "")
        if not ref_id:
            continue

        # Only include if this ref is already a scaffolding target
        if ref_id in groups:
            groups[ref_id].append(clf.original_name)

    return dict(groups)


def _compute_group_mean_idents(
    groups: Dict[Tuple[str, int], List[str]],
    clf_lookup: Dict[str, ContigClassification],
) -> Dict[Tuple[str, int], float]:
    """Compute mean seq_identity_vs_ref for chrom_assigned contigs in each group.

    Args:
        groups: Dict mapping (ref_id, grp) -> list of contig names.
        clf_lookup: Dict mapping contig name -> ContigClassification.

    Returns:
        Dict mapping (ref_id, grp) -> mean identity.
    """
    result: Dict[Tuple[str, int], float] = {}
    for key, contigs in groups.items():
        idents = []
        for c in contigs:
            clf = clf_lookup.get(c)
            if clf and clf.classification == "chrom_assigned" and clf.seq_identity_vs_ref is not None:
                idents.append(clf.seq_identity_vs_ref)
        if idents:
            result[key] = statistics.mean(idents)
    return result


def _own_assembly_copies(
    classifications: List[ContigClassification],
    best_ref: Dict[str, str],
) -> Dict[str, str]:
    """chrom_fragment contigs whose sequence is already in a chromosome-length
    contig of the same assembly, as original name -> evidence for the log.

    The reference-footprint check that demotes fragments to chrom_debris
    misses such copies when the reference is divergent, and RagTag then
    places them at a chromosome end with near-zero location confidence.
    Near-identical copies count against any chromosome contig.  Half-depth
    (haplotig) copies count only against a contig assigned to the fragment's
    own reference chromosome: elsewhere, half-depth single-copy loci that
    align (gametologs, paralogs of a set assembled apart from a collapsed one)
    are not haplotypes of each other.  A fragment that overlaps a chromosome
    end and extends past it is excluded too: RagTag joins contigs end to end
    without merging an overlap, so the overlapping copy would be duplicated.
    """
    from dnadis.detection.redundancy import DUPLICATE_MIN_IDENTITY, is_own_assembly_copy

    by_name = {c.new_name or c.original_name: c for c in classifications}
    out: Dict[str, str] = {}
    for clf in classifications:
        if clf.classification != "chrom_fragment":
            continue
        target = by_name.get(clf.redundancy_target or "")
        if not is_own_assembly_copy(
            clf.redundancy_cov, clf.redundancy_identity,
            clf.depth_ratio, clf.target_depth_ratio,
            host_depth_ratio=target.depth_ratio if target else None,
        ):
            continue
        ref_id = clf.assigned_ref_id or best_ref.get(clf.original_name, "")
        if (
            clf.redundancy_identity < DUPLICATE_MIN_IDENTITY
            and not (target and ref_id and target.assigned_ref_id == ref_id)
        ):
            continue
        out[clf.original_name] = (
            f"{clf.redundancy_target}:{clf.redundancy_region} "
            f"(coverage={clf.redundancy_cov:.2f}, "
            f"identity={clf.redundancy_identity:.4f}, "
            f"depth ratio={_fmt_ratio(clf.depth_ratio)}, "
            f"target depth ratio={_fmt_ratio(clf.target_depth_ratio)})"
        )
    return out


def _fmt_ratio(value: Optional[float]) -> str:
    return "NA" if value is None else f"{value:.2f}"


def _group_contigs_by_haplotype(
    classifications: List[ContigClassification],
    best_ref: Dict[str, str],
    contig_refs: Dict[str, Set[str]],
    qr_best_chain_ident: Dict[Tuple[str, str], float],
    include_rdna: bool = False,
) -> Dict[Tuple[str, int], List[str]]:
    """Group contigs by (ref_id, query_subgenome_grp) for haplotype-aware scaffolding.

    Pass 1: Chromosome-assigned contigs grouped by (assigned_ref_id, grp).
    Pass 2: chrom_fragment contigs join the group of their query subgenome
    set, or the nearest haplotype group by identity when they have none
    (unique arms too short to be full chromosomes; chrom_debris and extra
    copies of a region every set already spans are excluded as redundant). With
    ``include_rdna``, rDNA contigs that carry an assigned_ref_id (they passed
    the synteny gate before being moved to rDNA) are candidates too; their
    placement rests on rDNA similarity shared between NORs.

    With contig sets (``--contig-sets``: some contig has ``contig_set``),
    every candidate joins the group of its own set, which it seeds when the
    set has no chrom_assigned contig on that reference, and candidates in
    no set are left out (:func:`_no_contig_set`).

    Args:
        classifications: List of ContigClassification objects.
        best_ref: Dict mapping contig -> best ref_id.
        contig_refs: Dict mapping contig -> set of ref_ids with evidence.
        qr_best_chain_ident: Dict of (contig, ref_id) -> best chain identity.
        include_rdna: Also place rDNA contigs that have an assigned_ref_id.

    Returns:
        Dict mapping (ref_id, grp) -> list of contig original names.
    """
    groups: Dict[Tuple[str, int], List[str]] = defaultdict(list)
    clf_lookup = {clf.original_name: clf for clf in classifications}
    by_set = any(clf.contig_set for clf in classifications)

    # Pass 1: chromosome-assigned contigs.  An extra copy of a region already
    # spanned by every set (a chrom_assigned contig shorter than the
    # chromosome can be one) would duplicate sequence in the pseudomolecule.
    assigned_contigs: Set[str] = set()
    for clf in classifications:
        if clf.subgenome_basis == "extra_copy" or (by_set and not clf.contig_set):
            continue
        if clf.classification == "chrom_assigned" and clf.assigned_ref_id:
            grp = clf.query_subgenome_grp or 1
            groups[(clf.assigned_ref_id, grp)].append(clf.original_name)
            assigned_contigs.add(clf.original_name)

    # Build index: ref_id -> set of groups present
    ref_groups: Dict[str, Set[int]] = defaultdict(set)
    for (ref_id, grp) in groups:
        ref_groups[ref_id].add(grp)

    # Compute mean identity per group (for debris assignment)
    group_mean_idents = _compute_group_mean_idents(groups, clf_lookup)

    # Pass 2: chrom_fragment candidates (plus synteny-placed rDNA if requested)
    for clf in classifications:
        if clf.original_name in assigned_contigs:
            continue
        is_rdna_candidate = (
            include_rdna and clf.classification == "rDNA" and bool(clf.assigned_ref_id)
        )
        if clf.classification != "chrom_fragment" and not is_rdna_candidate:
            continue
        if clf.subgenome_basis == "extra_copy" or (by_set and not clf.contig_set):
            continue

        ref_id = clf.assigned_ref_id or best_ref.get(clf.original_name, "")
        if not ref_id:
            continue

        available_grps = ref_groups.get(ref_id)
        if by_set:
            # The given set decides, whatever the other sets hold.  A
            # synteny-placed rDNA contig (no subgenome inference ran on it)
            # takes the number of its set on this reference, if any.
            target_grp = clf.query_subgenome_grp or _set_group(
                classifications, ref_id, clf.contig_set)
            if target_grp is None:
                continue
        elif not available_grps:
            # No chrom_assigned contig for this reference — the chromosome survives
            # only as fragments.  Seed a scaffold group from the fragment's own
            # inferred subgenome group so reference-guided scaffolding can still
            # order these fragments along the reference (fragments of the same
            # ref and group accumulate into one pseudomolecule).
            target_grp = clf.query_subgenome_grp or 1
        elif len(available_grps) == 1:
            # Single haplotype group for this ref - assign directly
            target_grp = next(iter(available_grps))
        elif clf.query_subgenome and clf.query_subgenome_grp in available_grps:
            # Follow the set chosen by subgenome inference, so the scaffold
            # matches the contig name.
            target_grp = clf.query_subgenome_grp
        else:
            # Multiple groups - assign by closest identity
            frag_ident = qr_best_chain_ident.get((clf.original_name, ref_id), 0.0)
            target_grp = min(
                available_grps,
                key=lambda g: abs(group_mean_idents.get((ref_id, g), 0.0) - frag_ident),
            )

        groups[(ref_id, target_grp)].append(clf.original_name)

    return dict(groups)


# ---------------------------------------------------------------------------
# Built-in fallback scaffolder
# ---------------------------------------------------------------------------

def _set_group(
    classifications: List[ContigClassification], ref_id: str, label: Optional[str],
) -> Optional[int]:
    """Scaffold group of contig set *label* on *ref_id*: the group of its
    chromosome contigs there, else None."""
    for clf in classifications:
        if (clf.contig_set == label and clf.assigned_ref_id == ref_id
                and clf.classification in ("chrom_assigned", "chrom_fragment")
                and clf.query_subgenome_grp):
            return clf.query_subgenome_grp
    return None


def _no_contig_set(classifications: List[ContigClassification]) -> Set[str]:
    """Chromosome contigs in no given set, when contig sets are given
    (``--contig-sets``); they are not joined to any set's scaffold."""
    if not any(clf.contig_set for clf in classifications):
        return set()
    return {
        clf.original_name for clf in classifications
        if clf.classification in ("chrom_assigned", "chrom_fragment")
        and not clf.contig_set
    }


def _builtin_scaffold(
    contig_names: List[str],
    sequences: Dict[str, str],
    orientations: Dict[str, bool],
    ref_ranges: Dict[Tuple[str, str], Tuple[int, int]],
    ref_id: str,
    scaffold_name: str,
    gap_size: int,
    composites: Optional[Dict[str, List[_Part]]] = None,
    fragments: Optional[Set[str]] = None,
    footprints: Optional[Dict[str, Tuple[int, int]]] = None,
    telomeres: Optional[Dict[str, Tuple[bool, bool]]] = None,
    contig_ends: Optional[Dict[str, Tuple[int, int]]] = None,
    hic=None,
) -> Tuple[str, List[str], Dict[str, str], Dict[str, Optional[str]], Dict[str, bool]]:
    """Built-in scaffolder: sort contigs by reference position midpoint.

    Fragments that the order puts beside a contig whose footprint they lie
    within (``_out_of_order_fragments``), and contigs whose telomeres would
    face into the scaffold or that lie beyond a telomere
    (``_telomere_conflicts``), are left out, and a contig at a scaffold end
    is reversed to put its telomere outward, as with RagTag
    (``_guard_layout``).

    Args:
        contig_names: List of contig names to scaffold.
        sequences: Dict mapping contig name -> DNA sequence.
        orientations: Dict mapping contig name -> True if reversed.
        ref_ranges: Dict mapping (contig, ref_id) -> (ref_min, ref_max).
        ref_id: Reference chromosome ID for range lookups.
        scaffold_name: Scaffold name for AGP output.
        gap_size: Number of Ns between contigs.
        composites: Contigs with fragments placed into their input gaps
            (see ``_place_fragments_in_gaps``), laid out with those fragments.
        fragments: chrom_fragment contigs, which are tested for reference order.
        footprints: Contig -> reference footprint on ``ref_id``.
        telomeres: Contig -> (5', 3') telomere calls on its input strand.
        contig_ends: Contig -> reference positions of its 5' and 3' ends
            (``_contig_ends``).
        hic: ``GroupHic`` scoring the joins with Hi-C (``_guard_layout``);
            the components it leaves out are in ``hic.excluded``.

    Returns:
        Tuple of (scaffolded_sequence, agp_lines, out_of_order,
        telomere_inward, telomere_reversed), where ``out_of_order`` maps each
        fragment left out to the neighbor it lies within,
        ``telomere_inward`` maps the contigs left out for telomeres to the
        contig whose telomere they lay beyond (None for their own), and
        ``telomere_reversed`` maps those reversed to put a telomere outward
        to True (scaffold start) or False (scaffold end).
    """
    # Compute midpoint on reference for sorting
    def ref_midpoint(contig: str) -> float:
        rng = ref_ranges.get((contig, ref_id))
        if rng:
            return (rng[0] + rng[1]) / 2.0
        return float("inf")

    order = [c for c in sorted(contig_names, key=ref_midpoint) if sequences.get(c)]
    layout = [(c, "-" if orientations.get(c, False) else "+") for c in order]
    flip, out_of_order, telomere_inward = _guard_layout(
        layout, fragments or set(), footprints or {}, telomeres or {}, contig_ends,
        {c: len(sequences[c]) for c in order}, hic=hic,
    )
    hic_out = hic.excluded if hic is not None else {}
    parts: List[_Part] = []
    for contig, orient in layout:
        if contig in out_of_order or contig in telomere_inward or contig in hic_out:
            continue
        if parts:
            parts.append(_GAP_PART)
        if contig in flip:
            orient = _FLIP[orient]
        parts.append(("W", contig, 1, len(sequences[contig]), orient))
    seq, agp_lines = _render_parts(
        scaffold_name, _expand_composites(_annotate_gaps(parts, hic), composites or {}),
        sequences, gap_size,
    )
    return seq, agp_lines, out_of_order, telomere_inward, flip


# ---------------------------------------------------------------------------
# RagTag integration
# ---------------------------------------------------------------------------

def _footprints(
    contigs: List[str],
    ref_id: str,
    ref_blocks: Dict[Tuple[str, str], List[_RefBlock]],
) -> Dict[str, Tuple[int, int]]:
    """Contig -> the stretch of ``ref_id`` between its two ends: the
    reference span of its first and last macro blocks along the contig.

    Blocks inside a contig that align elsewhere on the chromosome (a
    transposed segment, a stray repeat hit) do not widen it.  The end blocks
    are taken among blocks of at least ``MIN_FLANK_BP`` (all blocks when none
    is that long), since a short repeat-copy hit at a contig end can align
    megabases away; of blocks starting or ending at the same contig position,
    the longest is taken.  Fragments
    placed into a composite's gaps lie inside the anchor, so the anchor's own
    blocks give the composite's ends.  Contigs without blocks on ``ref_id``
    are left out.
    """
    out: Dict[str, Tuple[int, int]] = {}
    for contig in contigs:
        blocks = ref_blocks.get((contig, ref_id))
        if not blocks:
            continue
        first, last = _end_blocks(blocks)
        out[contig] = (
            min(first.ref_start, last.ref_start), max(first.ref_end, last.ref_end),
        )
    return out


def _end_blocks(blocks: List[_RefBlock]) -> Tuple[_RefBlock, _RefBlock]:
    """The first and last of a contig's macro blocks along the contig, among
    blocks of at least ``MIN_FLANK_BP`` (all blocks when none is that long);
    of blocks starting or ending at the same contig position, the longest."""
    ends = [b for b in blocks if b.bp >= MIN_FLANK_BP] or blocks
    first = min(ends, key=lambda b: (b.qstart, -b.bp, b.ref_start))
    last = max(ends, key=lambda b: (b.qend, b.bp, -b.ref_start))
    return first, last


def _contig_ends(
    contigs: List[str],
    ref_id: str,
    ref_blocks: Dict[Tuple[str, str], List[_RefBlock]],
) -> Dict[str, Tuple[int, int]]:
    """Contig -> the ``ref_id`` positions its 5' and 3' ends align to, from
    the end blocks of ``_footprints``.  Contigs without blocks on ``ref_id``
    are left out."""
    out: Dict[str, Tuple[int, int]] = {}
    for contig in contigs:
        blocks = ref_blocks.get((contig, ref_id))
        if not blocks:
            continue
        first, last = _end_blocks(blocks)
        out[contig] = (
            first.ref_start if first.strand == "+" else first.ref_end,
            last.ref_end if last.strand == "+" else last.ref_start,
        )
    return out


def _out_of_order_fragments(
    order: List[str],
    fragments: Set[str],
    footprints: Dict[str, Tuple[int, int]],
) -> Dict[str, str]:
    """Fragments joined out of reference order in ``order`` (RagTag's layout
    or the built-in ordering), as fragment -> the neighbour it lies within.

    A fragment is out of order beside a neighbour when the midpoint of its
    footprint (``_footprints``) lies within the neighbour's footprint and the
    neighbour's footprint is at least as wide: the fragment's sequence lies
    inside the stretch of reference the neighbour covers, so it cannot follow
    or precede it.  A fragment that only extends past a neighbour's end keeps
    its join.  Only components laid out next to each other are
    compared; after fragments are left out, their neighbours become adjacent
    and are compared again.

    A fragment is left out only beside a neighbour that stays: one lying
    within a neighbour that is itself out of order waits until that neighbour
    is gone and is then compared with its new neighbour.  Of two equally wide
    fragment copies lying within each other, the later one is left out.
    """
    kept = list(order)
    out: Dict[str, str] = {}

    def hosts(i: int) -> List[str]:
        fs, fe = footprints[kept[i]]
        mid = (fs + fe) / 2
        found = []
        for j in (i - 1, i + 1):
            if not 0 <= j < len(kept) or kept[j] not in footprints:
                continue
            ns, ne = footprints[kept[j]]
            if ns <= mid <= ne and ne - ns >= fe - fs:
                found.append(kept[j])
        return found

    while True:
        within: Dict[str, List[str]] = {}
        for i, contig in enumerate(kept):
            if contig in fragments and contig in footprints:
                found = hosts(i)
                if found:
                    within[contig] = found
        if not within:
            return out
        drop = {
            c: next(h for h in hs if h not in within)
            for c, hs in within.items() if any(h not in within for h in hs)
        }
        if not drop:
            # Every remaining fragment lies within one that is out of order
            # too, which ends in a pair of equally wide copies lying within
            # each other; leave out the later one.
            for c in kept:
                partner = next((h for h in within.get(c, ()) if c in within.get(h, ())), None)
                if partner is not None:
                    drop = {partner: c}
                    break
        out.update(drop)
        kept = [c for c in kept if c not in drop]


def _telomere_conflicts(
    layout: List[Tuple[str, str]],
    telomeres: Dict[str, Tuple[bool, bool]],
    footprints: Optional[Dict[str, Tuple[int, int]]] = None,
    contig_ends: Optional[Dict[str, Tuple[int, int]]] = None,
    lengths: Optional[Dict[str, int]] = None,
) -> Tuple[Dict[str, Optional[str]], Dict[str, bool]]:
    """Components of a layout whose telomeres would face into the scaffold.

    ``layout`` lists (component, orientation) in scaffold order;
    ``telomeres`` gives each component's (5', 3') telomere calls on its input
    strand.  A telomere marks a chromosome end, so nothing can be joined
    beyond it: a component with telomeres at both ends is left out, and a
    component with a telomere at one end ends the scaffold on that side.

    At either end of the layout with the telomere facing all the other
    components, the component is reversed when the reference agrees: the
    reference position of its other end (``contig_ends``) lies nearer the
    midpoint of its neighbor's footprint (``footprints``) than that of its
    telomere end, so the reversed component meets its neighbor where the
    reference joins them.  Without reference positions for both, the
    telomere decides and it is reversed.  When the reference puts the
    telomere end beside the neighbor, the orientation agrees with the
    reference and the components joined beyond the telomere do not.  Those,
    or the component itself between two others, cannot stay: of the
    component and the components beyond its telomere, the one holding fewer
    bp (``lengths``) is left out (the components beyond on a tie; the
    component when lengths are missing).

    One conflict is resolved per call, since leaving components out changes
    which are at the scaffold ends; ``_guard_layout`` calls again until
    none is left.  A layout of one component has no conflict.

    Returns:
        (left_out, reversed): components to leave out -> the component whose
        telomere they were joined beyond (None when left out for their own
        telomeres), and components to reverse -> True when at the scaffold
        start, False when at its end.
    """
    flip: Dict[str, bool] = {}
    n = len(layout)
    if n < 2:
        return {}, flip
    for i, (comp, orient) in enumerate(layout):
        t5, t3 = telomeres.get(comp, (False, False))
        if not (t5 or t3):
            continue
        if t5 and t3:
            return {comp: None}, {}
        # The telomere is at the component's left side in the scaffold when
        # the 5' end leads (forward) or the 3' end does (reversed).
        telomere_left = (t5 and orient == "+") or (t3 and orient == "-")
        beyond = [c for c, _ in (layout[:i] if telomere_left else layout[i + 1:])]
        if not beyond:
            continue
        if len(beyond) == n - 1:
            neighbor = beyond[0] if i == 0 else beyond[-1]
            ends = (contig_ends or {}).get(comp)
            nb = (footprints or {}).get(neighbor)
            agrees = True
            if ends is not None and nb is not None:
                mid = (nb[0] + nb[1]) / 2
                tel_end, other_end = (ends[0], ends[1]) if t5 else (ends[1], ends[0])
                agrees = abs(other_end - mid) < abs(tel_end - mid)
            if agrees:
                flip[comp] = i == 0
                continue
        sizes = lengths or {}
        if comp in sizes and all(c in sizes for c in beyond):
            if sum(sizes[c] for c in beyond) <= sizes[comp]:
                return {c: comp for c in beyond}, {}
        return {comp: None}, {}
    return {}, flip


def _guard_layout(
    layout: List[Tuple[str, str]],
    fragments: Set[str],
    footprints: Dict[str, Tuple[int, int]],
    telomeres: Dict[str, Tuple[bool, bool]],
    contig_ends: Optional[Dict[str, Tuple[int, int]]] = None,
    lengths: Optional[Dict[str, int]] = None,
    hic=None,
) -> Tuple[Dict[str, bool], Dict[str, str], Dict[str, Optional[str]]]:
    """Components to leave out of, and to reverse in, a scaffold layout
    (RagTag's or the built-in ordering).

    Fragments joined out of reference order (``_out_of_order_fragments``) are
    left out first, since leaving them out can move a telomere-capped
    component to a scaffold end; then components whose telomeres would face
    into the scaffold, or components joined beyond a telomere
    (``_telomere_conflicts``).  Leaving a component out for telomeres makes
    its neighbors adjacent, so the order check is redone on the layout
    without the components left out so far for telomeres (a fragment left
    out beside one of them is compared with its new neighbors), and both
    checks are repeated until no further component is left out for
    telomeres; the components to reverse are those of the final layout.

    With ``hic`` (a ``hic.scaffold_joins.GroupHic``), the joins of the
    layout left are then scored, and a component of a vetoed join (far
    fewer Hi-C pairs than adjacent sequence has, a rival several times
    stronger, or the join rejoins a curator break) is left out
    too, recorded in ``hic.excluded``; after each, the checks are redone from
    the start on the layout without the components left out for Hi-C (the
    telomere drops are recomputed, since one may have been beyond the
    telomere of a component Hi-C left out).

    Returns:
        (reversed, out_of_order, telomere_inward): components to reverse
        (-> True at the scaffold start, False at its end), fragments out of
        reference order -> the neighbor they lie within, and components left
        out for telomeres -> the component whose telomere they were joined
        beyond (None for their own telomeres).
    """
    telomere_inward: Dict[str, Optional[str]] = {}
    while True:
        base = [x for x in layout if x[0] not in telomere_inward
                and (hic is None or x[0] not in hic.excluded)]
        out_of_order = _out_of_order_fragments([c for c, _ in base], fragments, footprints)
        kept = [x for x in base if x[0] not in out_of_order]
        left_out, flip = _telomere_conflicts(kept, telomeres, footprints, contig_ends, lengths)
        if left_out:
            telomere_inward |= left_out
            continue
        if hic is not None and hic.veto([(c, _FLIP[o] if c in flip else o) for c, o in kept]):
            # the telomere checks start again on the layout without the
            # components left out for Hi-C: a component dropped as beyond
            # the telomere of one Hi-C left out may now stay
            telomere_inward = {}
            continue
        return flip, out_of_order, telomere_inward


def _annotate_gaps(parts: List[_Part], hic) -> List[_Part]:
    """A scaffold layout with the gaps between its components carrying the
    linkage evidence of their joins (``hic.evidence()``), one gap per join;
    *parts* unchanged without ``hic``."""
    if hic is None:
        return parts
    out: List[_Part] = []
    last: Optional[_Part] = None
    gap = False
    for part in parts:
        if part[0] == "N":
            gap = last is not None
            continue
        if last is not None and gap:
            out.append(("N", hic.evidence((last[1], last[4]), (part[1], part[4])), 0, 0, ""))
        out.append(part)
        last, gap = part, False
    return out


def _run_ragtag_scaffold(
    ref_chr_fasta: Path,
    contigs_fasta: Path,
    work_dir: Path,
    threads: int,
) -> Optional[Path]:
    """Run ragtag.py scaffold for a single reference chromosome.

    Returns:
        Path to ragtag.scaffold.agp, or None on failure.
    """
    # Clean any stale output from previous runs.  RagTag caches intermediate
    # alignments (*.paf) and skips re-alignment when they exist, which causes
    # wrong results when the input contig set has changed.
    if work_dir.exists():
        shutil.rmtree(work_dir)
    work_dir.mkdir(parents=True, exist_ok=True)
    cmd = [
        "ragtag.py", "scaffold",
        str(ref_chr_fasta),
        str(contigs_fasta),
        "-o", str(work_dir),
        "-t", str(threads),
        "-u",  # Include unplaced contigs
    ]
    logger.info(f"Running RagTag: {' '.join(cmd)}")

    try:
        result = subprocess.run(
            cmd,
            capture_output=True,
            text=True,
            timeout=3600,
        )
        if result.returncode != 0:
            logger.warning(f"RagTag failed (rc={result.returncode}): {result.stderr[:500]}")
            return None
    except subprocess.TimeoutExpired:
        logger.warning("RagTag timed out after 3600s")
        return None
    except FileNotFoundError:
        logger.warning("ragtag.py not found in PATH")
        return None

    # Only the AGP is needed downstream: dnadis assembles the scaffold
    # sequence itself from `query_seqs` using the AGP coordinates.  This
    # avoids ragtag.scaffold.fasta, whose writer (ragtag_agp2fa.py) crashes
    # on pysam >= 0.23 because it calls .decode() on a str.
    agp_path = work_dir / "ragtag.scaffold.agp"
    if agp_path.exists():
        return agp_path
    return None


def _scaffold_from_ragtag_agp(
    agp_path: Path,
    query_seqs: Dict[str, str],
    scaffold_name: str,
    gap_size: int,
    ref_seq_key: str,
    composites: Optional[Dict[str, List[_Part]]] = None,
    fragments: Optional[Set[str]] = None,
    footprints: Optional[Dict[str, Tuple[int, int]]] = None,
    telomeres: Optional[Dict[str, Tuple[bool, bool]]] = None,
    contig_ends: Optional[Dict[str, Tuple[int, int]]] = None,
    hic=None,
) -> Tuple[Optional[str], List[str], List[str], Dict[str, str], Dict[str, Optional[str]], Dict[str, bool]]:
    """Build scaffold sequence + dnadis-style AGP lines from RagTag's AGP.

    Bypasses RagTag's own FASTA writer (``ragtag_agp2fa.py``), which is
    broken on pysam >= 0.23 (it calls ``.decode('utf-8')`` on a ``str``).
    Reads only the rows of the placed scaffold, ``<ref_seq_key>_RagTag``,
    and reconstructs the sequence from the in-memory contig map using the
    AGP component coordinates and orientations.  Gap rows in the RagTag
    AGP are normalized to the caller's ``gap_size`` (RagTag's default 100
    is preserved if the caller passes 100).

    Args:
        agp_path: Path to ``ragtag.scaffold.agp``.
        query_seqs: Read-only dict of all query sequences.
        scaffold_name: Output scaffold name (replaces RagTag's
            ``<refchr>_RagTag`` name).
        gap_size: Number of Ns between adjacent components.
        ref_seq_key: Name of the reference sequence RagTag scaffolded
            against.  With ``-u``, RagTag writes each contig it cannot place
            as its own scaffold, also suffixed ``_RagTag``, and input contig
            names may already end in ``_RagTag``, so only the exact placed
            scaffold name identifies placed rows.
        composites: Contigs with fragments placed into their input gaps.
            RagTag scaffolded their filled sequences; each of their rows is
            expanded into the composite's parts.
        fragments: chrom_fragment contigs of the group.  Those RagTag joined
            out of reference order (``_out_of_order_fragments``) are left out
            of the scaffold.
        footprints: Contig -> reference footprint on the group's reference
            (``_footprints``).
        telomeres: Contig -> (5', 3') telomere calls on its input strand.
            A contig RagTag placed at a scaffold end with its telomere
            facing inward is reversed where the reference agrees; otherwise
            it, or the contigs placed beyond its telomere, are left out, as
            is a contig with telomeres at both ends (``_telomere_conflicts``).
        contig_ends: Contig -> reference positions of its 5' and 3' ends
            (``_contig_ends``).
        hic: ``GroupHic`` scoring the joins with Hi-C (``_guard_layout``);
            the components it leaves out are in ``hic.excluded``.

    Returns:
        Tuple of (scaffold_seq, agp_lines, unplaced, out_of_order,
        telomere_inward, telomere_reversed).
        - ``scaffold_seq`` is None if no placed components were resolved.
        - ``agp_lines`` are dnadis-style AGP rows for the placed scaffold.
        - ``unplaced`` lists component names that RagTag emitted as their
          own scaffolds (i.e. could not place under ``-u``).
        - ``out_of_order`` maps each fragment left out of the scaffold to
          the neighbour it lies within on the reference.
        - ``telomere_inward`` maps the components left out because a
          telomere would face into the scaffold to the component whose
          telomere they were placed beyond (None for their own telomeres).
        - ``telomere_reversed`` maps the components reversed to put their
          telomere at a scaffold end to True (start) or False (end).
    """
    placed_name = f"{ref_seq_key}_RagTag"
    placed: List[_Part] = []
    unplaced: List[str] = []
    with agp_path.open() as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9:
                continue
            scaf, kind = fields[0], fields[4]
            if scaf != placed_name:
                if kind == "W":
                    unplaced.append(fields[5])
                continue
            if kind == "W":
                placed.append(("W", fields[5], int(fields[6]), int(fields[7]), fields[8]))
            elif kind in {"N", "U"}:
                placed.append(_GAP_PART)

    flip, out_of_order, telomere_inward = _guard_layout(
        [(r[1], r[4]) for r in placed if r[0] == "W"],
        fragments or set(), footprints or {}, telomeres or {}, contig_ends,
        {r[1]: r[3] - r[2] + 1 for r in placed if r[0] == "W"}, hic=hic,
    )
    hic_out = hic.excluded if hic is not None else {}
    # _render_parts drops the gaps left at the ends or doubled.
    placed = [
        (k, c, b, e, _FLIP[o]) if k == "W" and c in flip else (k, c, b, e, o)
        for (k, c, b, e, o) in placed
        if not (k == "W" and (c in out_of_order or c in telomere_inward or c in hic_out))
    ]
    placed = _annotate_gaps(placed, hic)

    if not any(r[0] == "W" for r in placed):
        return None, [], unplaced, out_of_order, telomere_inward, flip

    seq, agp_lines = _render_parts(
        scaffold_name, _expand_composites(placed, composites or {}), query_seqs, gap_size,
    )
    if not seq:
        return None, [], unplaced, out_of_order, telomere_inward, flip
    return seq, agp_lines, unplaced, out_of_order, telomere_inward, flip


def _parse_ragtag_confidence(
    confidence_path: Path,
) -> Dict[str, Tuple[float, float, float]]:
    """Parse RagTag confidence.txt -> {contig: (grouping, location, orientation)}.

    Args:
        confidence_path: Path to ragtag.scaffold.confidence.txt.

    Returns:
        Dict mapping contig name -> (grouping_conf, location_conf, orientation_conf).
    """
    result: Dict[str, Tuple[float, float, float]] = {}
    if not confidence_path.exists():
        return result
    with confidence_path.open() as fh:
        header = fh.readline()  # skip header
        for line in fh:
            line = line.rstrip("\n")
            if not line:
                continue
            fields = line.split("\t")
            if len(fields) < 4:
                continue
            contig = fields[0]
            try:
                grouping = float(fields[1])
                location = float(fields[2])
                orientation = float(fields[3])
            except (ValueError, IndexError):
                continue
            result[contig] = (grouping, location, orientation)
    return result


def _emit_trivial_scaffold(
    scaffold_name: str,
    contig: str,
    query_seqs: Dict[str, str],
    contig_orientations: Dict[str, bool],
    all_scaffolded: Dict[str, str],
    all_agp: List[str],
    log_label: str = "trivial scaffold",
    composites: Optional[Dict[str, List[_Part]]] = None,
    gap_size: int = 100,
) -> None:
    """Emit a one-contig scaffold (with any fragments placed into its gaps):
    orient, write to dict, append AGP lines."""
    seq = query_seqs.get(contig, "")
    if not seq:
        return
    orient = "-" if contig_orientations.get(contig, False) else "+"
    parts = _expand_composites([("W", contig, 1, len(seq), orient)], composites or {})
    seq, agp_lines = _render_parts(scaffold_name, parts, query_seqs, gap_size)
    all_scaffolded[scaffold_name] = seq
    all_agp.extend(agp_lines)
    n_filled = sum(1 for p in parts if p[0] == "W" and p[1] != contig)
    extra = f" with {n_filled} fragment(s) in its gaps" if n_filled else ""
    logger.info(f"{scaffold_name}: {log_label} {contig}{extra}")


# ---------------------------------------------------------------------------
# Per-group scaffolding helper (for parallel execution)
# ---------------------------------------------------------------------------

@dataclass
class _ScaffoldGroupResult:
    """Result from scaffolding a single multi-contig group."""

    scaffold_name: str
    scaffold_seq: Optional[str] = None
    agp_lines: List[str] = field(default_factory=list)
    confidences: Dict[str, Tuple[float, float, float]] = field(default_factory=dict)
    unplaced: List[str] = field(default_factory=list)
    # Fragments joined out of reference order (by RagTag or the built-in
    # ordering) -> the neighbour they lie within; emitted on their own.
    out_of_order: Dict[str, str] = field(default_factory=dict)
    # Components left out because a telomere would face into the scaffold.
    telomere_inward: Dict[str, Optional[str]] = field(default_factory=dict)
    # Components left out for Hi-C or a curator break -> the reason.
    hic_excluded: Dict[str, str] = field(default_factory=dict)


def _scaffold_group(
    scaffold_name: str,
    ref_id: str,
    contig_names: List[str],
    query_seqs: Dict[str, str],
    ref_seqs: Dict[str, str],
    contig_orientations: Dict[str, bool],
    qr_ref_ranges: Dict[Tuple[str, str], Tuple[int, int]],
    ref_norm_to_orig: Optional[Dict[str, str]],
    have_ragtag: bool,
    work_dir: Path,
    threads: int,
    gap_size: int,
    assembly_context: str = "",
    composites: Optional[Dict[str, List[_Part]]] = None,
    fragments: Optional[Set[str]] = None,
    footprints: Optional[Dict[str, Tuple[int, int]]] = None,
    telomeres: Optional[Dict[str, Tuple[bool, bool]]] = None,
    contig_ends: Optional[Dict[str, Tuple[int, int]]] = None,
    hic=None,
) -> _ScaffoldGroupResult:
    """Scaffold a single multi-contig group (RagTag or built-in fallback).

    This function is safe to call from multiple threads because:
    - query_seqs and ref_seqs are read-only shared dicts
    - Each group writes to its own work_dir / scaffold_name subdirectory
    - The built-in scaffolder is pure Python with no shared mutable state

    Args:
        scaffold_name: Output scaffold name (e.g., 'chr1A').
        ref_id: Normalized reference chromosome ID.
        contig_names: Contigs to scaffold for this group.
        query_seqs: Read-only dict of all query sequences.
        ref_seqs: Read-only dict of all reference sequences.
        contig_orientations: Dict mapping contig -> True if reversed.
        qr_ref_ranges: Dict mapping (contig, ref_id) -> (ref_min, ref_max).
        ref_norm_to_orig: Optional mapping from normalized to original ref IDs.
        have_ragtag: Whether ragtag.py is available.
        work_dir: Base working directory (per-group subdir is created).
        threads: Number of threads for RagTag.
        gap_size: Number of Ns between scaffolded contigs.
        composites: Contigs with fragments placed into their input gaps;
            RagTag scaffolds their filled sequences.
        fragments: chrom_fragment contigs of the group, which are not joined
            where RagTag or the built-in ordering places them out of
            reference order.
        footprints: Contig -> reference footprint on ``ref_id``.
        telomeres: Contig -> (5', 3') telomere calls on its input strand,
            which can reverse a contig at a scaffold end or leave a contig
            out of the scaffold (``_telomere_conflicts``).
        contig_ends: Contig -> reference positions of its 5' and 3' ends
            (``_contig_ends``), which decide whether such a contig is reversed.
        hic: ``ScaffoldHic`` of the assembly: joins are scored with Hi-C,
            and a component of a vetoed join is left out.

    Returns:
        _ScaffoldGroupResult with scaffold sequence, AGP lines, and confidences.
    """
    # Set thread-local assembly context for log messages (ThreadPoolExecutor
    # threads don't inherit the parent's threading.local state)
    if assembly_context:
        from dnadis.utils.logging_config import set_assembly_context
        set_assembly_context(assembly_context)

    result = _ScaffoldGroupResult(scaffold_name=scaffold_name)
    n_contigs = len(contig_names)
    logger.info(f"{scaffold_name}: scaffolding {n_contigs} contigs")

    if have_ragtag and ref_id in ref_seqs:
        # Extract reference chromosome to temp FASTA
        chr_work = work_dir / scaffold_name
        chr_work.mkdir(parents=True, exist_ok=True)
        ref_chr_fasta = chr_work / "ref_chr.fa"
        # Find original ref ID in ref_seqs
        ref_seq_key = None
        for key in ref_seqs:
            orig = ref_norm_to_orig.get(ref_id, ref_id) if ref_norm_to_orig else ref_id
            if key == orig or key == ref_id:
                ref_seq_key = key
                break
        if ref_seq_key is None:
            # Try to find by iterating ref_norm_to_orig
            if ref_norm_to_orig:
                orig_id = ref_norm_to_orig.get(ref_id, ref_id)
                if orig_id in ref_seqs:
                    ref_seq_key = orig_id

        if ref_seq_key and ref_seq_key in ref_seqs:
            write_fasta({ref_seq_key: ref_seqs[ref_seq_key]}, ref_chr_fasta)
            # Remove stale .fai so pysam/samtools re-indexes
            ref_fai = Path(str(ref_chr_fasta) + ".fai")
            if ref_fai.exists():
                ref_fai.unlink()

            # Extract contigs to temp FASTA
            contigs_fasta = chr_work / "contigs.fa"
            contig_seqs_subset = {}
            for cn in contig_names:
                if cn in (composites or {}):
                    contig_seqs_subset[cn] = _render_parts(
                        cn, composites[cn], query_seqs, gap_size,
                    )[0]
                elif cn in query_seqs:
                    contig_seqs_subset[cn] = query_seqs[cn]
            write_fasta(contig_seqs_subset, contigs_fasta)
            # Remove stale .fai so pysam/samtools re-indexes
            contigs_fai = Path(str(contigs_fasta) + ".fai")
            if contigs_fai.exists():
                contigs_fai.unlink()

            # Run RagTag (we use only its AGP; see _scaffold_from_ragtag_agp)
            ragtag_dir = chr_work / "ragtag_out"
            agp_path = _run_ragtag_scaffold(
                ref_chr_fasta, contigs_fasta, ragtag_dir, threads,
            )

            if agp_path:
                gh = hic.group(scaffold_name) if hic is not None else None
                (scaffold_seq, agp_lines, unplaced, out_of_order,
                 telomere_inward, telomere_reversed) = _scaffold_from_ragtag_agp(
                    agp_path, query_seqs, scaffold_name, gap_size, ref_seq_key,
                    composites=composites, fragments=fragments, footprints=footprints,
                    telomeres=telomeres, contig_ends=contig_ends, hic=gh,
                )
                conf_path = ragtag_dir / "ragtag.scaffold.confidence.txt"
                confidences = _parse_ragtag_confidence(conf_path)
                # At least one component always stays, since a fragment is
                # left out only beside a neighbour that stays.  The fallback
                # below orders every contig afresh, so this branch's left-out
                # fragments are recorded only when its scaffold is used.
                if scaffold_seq and agp_lines:
                    _log_out_of_order(scaffold_name, out_of_order, footprints, confidences)
                    result.out_of_order = out_of_order
                    # A fragment left out has no position in the scaffold;
                    # its location confidence is in the log above.
                    for frag in out_of_order:
                        confidences.pop(frag, None)
                    _log_telomere_layout(
                        scaffold_name, telomere_inward, telomere_reversed,
                        telomeres or {}, confidences, ragtag=True,
                    )
                    result.telomere_inward = telomere_inward
                    for contig in telomere_inward:
                        confidences.pop(contig, None)
                    if gh is not None:
                        _log_hic_excluded(scaffold_name, gh)
                        _log_orientation(scaffold_name, gh)
                        result.hic_excluded = dict(gh.excluded)
                        gh.commit()
                        for contig in gh.excluded:
                            confidences.pop(contig, None)
                    # RagTag's orientation confidence is the share of aligned
                    # bp supporting the orientation it chose; a reversed
                    # contig gets the share supporting the one written.
                    for contig in telomere_reversed:
                        if contig in confidences:
                            g, loc, o = confidences[contig]
                            confidences[contig] = (g, loc, 1.0 - o)
                    if unplaced:
                        logger.warning(
                            f"{scaffold_name}: RagTag could not place "
                            f"{len(unplaced)} contig(s): {', '.join(unplaced)} "
                            f"(emitted as separate scaffolds)"
                        )
                    result.unplaced = unplaced
                    result.scaffold_seq = scaffold_seq
                    result.agp_lines = agp_lines
                    result.confidences = confidences
                    return result
                else:
                    logger.warning(f"{scaffold_name}: RagTag AGP had no placed components, falling back")
            else:
                logger.warning(f"{scaffold_name}: RagTag failed, falling back to built-in scaffolder")
        else:
            logger.warning(f"{scaffold_name}: reference sequence not found, falling back")

    # Fallback: built-in scaffolder (no RagTag confidences)
    gh = hic.group(scaffold_name) if hic is not None else None
    scaffold_seq, agp_lines, out_of_order, telomere_inward, telomere_reversed = _builtin_scaffold(
        contig_names=contig_names,
        sequences=query_seqs,
        orientations=contig_orientations,
        ref_ranges=qr_ref_ranges,
        ref_id=ref_id,
        scaffold_name=scaffold_name,
        gap_size=gap_size,
        composites=composites,
        fragments=fragments,
        footprints=footprints,
        telomeres=telomeres,
        contig_ends=contig_ends,
        hic=gh,
    )
    if scaffold_seq:
        _log_out_of_order(scaffold_name, out_of_order, footprints or {})
        _log_telomere_layout(scaffold_name, telomere_inward, telomere_reversed, telomeres or {})
        result.out_of_order = out_of_order
        result.telomere_inward = telomere_inward
        if gh is not None:
            _log_hic_excluded(scaffold_name, gh)
            _log_orientation(scaffold_name, gh)
            result.hic_excluded = dict(gh.excluded)
            gh.commit()
        result.scaffold_seq = scaffold_seq
        result.agp_lines = agp_lines
    return result


def _log_hic_excluded(scaffold_name: str, gh) -> None:
    from dnadis.hic import joins as hj

    for contig, reason in gh.excluded.items():
        why = hj.veto_why(reason)
        logger.info(f"{scaffold_name}: leaving {contig} out of the scaffold: {why} "
                    f"(see scaffold_joins.tsv)")


def _log_orientation(scaffold_name: str, gh) -> None:
    from dnadis.hic.joins import orientation_rival

    for js in gh.orientation_conflicts():
        if js.reason == "hic_rival_behind":
            pulled = js.left if js.pulled[0] else js.right
            rival = js.left_rival if js.pulled[0] else js.right_rival
            comp = pulled.rsplit(":", 1)[0]
            logger.warning(
                f"{scaffold_name}: join {js.left} - {js.right} (obs/exp {js.oe:.2f}) left on "
                f"the reference: Hi-C links {pulled} to {rival.text()}, behind {comp} in the "
                f"layout, so {comp} may be reversed (see scaffold_joins.tsv)")
            continue
        far, near = orientation_rival(js)
        logger.warning(
            f"{scaffold_name}: join {js.left} - {js.right} (obs/exp {js.oe:.2f}) left on the "
            f"reference: Hi-C links an end more strongly to the far end of {near} "
            f"({far.text()}), so {near} may be reversed (see scaffold_joins.tsv)")


def _log_out_of_order(
    scaffold_name: str,
    out_of_order: Dict[str, str],
    footprints: Dict[str, Tuple[int, int]],
    confidences: Optional[Dict[str, Tuple[float, float, float]]] = None,
) -> None:
    """Log each fragment left out of reference order with both footprints
    and, from RagTag, the fragment's location confidence."""
    for frag, neighbour in out_of_order.items():
        fs, fe = footprints[frag]
        ns, ne = footprints[neighbour]
        loc = (confidences or {}).get(frag, (None, None, None))[1]
        logger.info(
            f"{scaffold_name}: not joining {frag} (reference "
            f"{fs + 1:,}-{fe:,}) beside {neighbour} (reference "
            f"{ns + 1:,}-{ne:,}): out of reference order"
            + (f", RagTag location confidence {loc:.3f}" if loc is not None else "")
        )


def _telomere_ends(telo: Tuple[bool, bool]) -> str:
    """Which ends of a contig carry a telomere call, for log messages."""
    return {(True, True): "5' and 3' ends", (True, False): "5' end",
            (False, True): "3' end"}.get(telo, "no end")


def _log_telomere_layout(
    scaffold_name: str,
    telomere_inward: Dict[str, Optional[str]],
    telomere_reversed: Dict[str, bool],
    telomeres: Dict[str, Tuple[bool, bool]],
    confidences: Optional[Dict[str, Tuple[float, float, float]]] = None,
    ragtag: bool = False,
) -> None:
    """Log each contig left out of, or reversed in, a scaffold for its
    telomeres; with RagTag (``ragtag``), the orientation confidence it gave
    the orientation it chose, where its confidence file has one."""
    for contig, capped in sorted(telomere_inward.items()):
        if capped is None:
            logger.info(
                f"{scaffold_name}: not joining {contig} (telomere at its "
                f"{_telomere_ends(telomeres.get(contig, (False, False)))}): "
                f"the join would put a telomere inside the scaffold"
            )
        else:
            logger.info(
                f"{scaffold_name}: not joining {contig}: placed beyond the "
                f"telomere at the {_telomere_ends(telomeres.get(capped, (False, False)))} "
                f"of {capped}"
            )
    for contig, at_start in sorted(telomere_reversed.items()):
        o = (confidences or {}).get(contig, (None, None, None))[2]
        logger.info(
            f"{scaffold_name}: reversing {contig} to put the telomere at its "
            f"{_telomere_ends(telomeres.get(contig, (False, False)))} at the "
            f"scaffold {'start' if at_start else 'end'}"
            + (f" (RagTag orientation confidence {o:.3f})" if o is not None
               else " (against RagTag's orientation)" if ragtag
               else " (against its synteny strand)")
        )


# ---------------------------------------------------------------------------
# Main scaffolding function
# ---------------------------------------------------------------------------

def scaffold_chromosomes(
    query_fasta: Path,
    classifications: List[ContigClassification],
    contig_orientations: Dict[str, bool],
    qr_ref_ranges: Dict[Tuple[str, str], Tuple[int, int]],
    ref_fasta: Path,
    ref_lengths: Dict[str, int],
    best_ref: Dict[str, str],
    contig_refs: Dict[str, Set[str]],
    work_dir: Path,
    threads: int = 1,
    gap_size: int = 100,
    ref_norm_to_orig: Optional[Dict[str, str]] = None,
    qr_best_chain_ident: Optional[Dict[Tuple[str, str], float]] = None,
    include_rdna: bool = False,
    no_join: Optional[Set[str]] = None,
    query_gaps: Optional[Dict[str, List[Tuple[int, int]]]] = None,
    macro_block_rows=None,
    hic=None,
) -> Tuple[Dict[str, str], List[str], Dict[str, Tuple[float, float, float]]]:
    """Produce scaffolded chromosome pseudomolecules.

    Groups contigs by (reference chromosome, haplotype group): the query
    subgenome set, or the given contig set (``--contig-sets``; contigs of
    no set are then not joined, ``scaffold_exclusion`` =
    ``no_contig_set``).  In each
    group, fragments are first placed into input scaffold gaps of the
    group's chrom_assigned contigs where the reference brackets them
    (``_place_fragments_in_gaps``).  Then the group:
    - Emits each T2T contig as its own scaffold, with any fragments placed
      into its gaps; the group's other fragments are not joined to it
    - Runs RagTag scaffold (if installed) on the rest, falling back to
      built-in ordering by reference position; either way, each fragment
      joined out of reference order (within the reference footprint of the
      contig it was placed beside) is left out of the scaffold
      (``_out_of_order_fragments``; ``scaffold_exclusion`` =
      ``out_of_reference_order``)
    - Keeps telomeres at scaffold ends: a contig with telomeres at both ends
      is not joined; a contig with a telomere at one end that the layout
      puts at a scaffold end with the telomere facing inward is reversed
      where the reference agrees; otherwise, of that contig and the contigs
      joined beyond its telomere, those holding fewer bp are left out of the
      scaffold (``_telomere_conflicts``; ``scaffold_exclusion`` =
      ``telomere_inward`` or ``beyond_telomere``)

    Chromosome contigs not placed in any scaffold are emitted on their own,
    so the scaffold set holds every chrom_assigned/chrom_fragment contig.

    Args:
        query_fasta: Path to query assembly FASTA.
        classifications: List of ContigClassification objects.
        contig_orientations: Dict mapping contig -> True if reversed.
        qr_ref_ranges: Dict mapping (contig, ref_id) -> (ref_min, ref_max).
        ref_fasta: Path to reference FASTA.
        ref_lengths: Dict mapping ref_id -> length.
        best_ref: Dict mapping contig -> best ref_id.
        contig_refs: Dict mapping contig -> set of ref_ids with evidence.
        work_dir: Working directory for intermediate files.
        threads: Number of threads for RagTag.
        gap_size: Number of Ns between scaffolded contigs.
        ref_norm_to_orig: Optional mapping from normalized to original ref IDs.
        qr_best_chain_ident: Optional dict of (contig, ref_id) -> identity for
            haplotype-aware debris assignment.
        include_rdna: Also place rDNA contigs that have an assigned_ref_id
            (``--scaffold-rdna-contigs``).
        no_join: Contigs never joined to others; each is emitted as its own
            scaffold.  Used for sister-placed contigs, whose assignment says
            which chromosome they belong to but not where on it.  Fragments
            that copy own-chromosome sequence (``_own_assembly_copies``) are
            emitted on their own too, with ``scaffold_exclusion`` set.
        query_gaps: Contig -> 0-based half-open N runs of the input
            (``scan_fasta_gaps``).  Without it, no fragment is placed into
            a gap.
        macro_block_rows: Macro block tuples from chain parsing, which give
            the reference positions of gap flanks and fragments.
        hic: ``hic.scaffold_joins.ScaffoldHic`` of the assembly (Hi-C and
            curator edits): locked gaps get no fragment, a component or
            fragment of a vetoed join is left out (``scaffold_exclusion`` =
            ``hic_absent``, ``hic_other_partner``, ``curator_break``, ``hic_gap_supported``
            or ``curator_join_gap``), gaps of joins Hi-C accepts carry
            ``proximity_ligation`` evidence, and every join scored is in
            ``hic.rows``.

    Returns:
        Tuple of (scaffolded_sequences, agp_lines, scaffold_confidences) where:
        - scaffolded_sequences: Dict mapping scaffold name -> DNA sequence
        - agp_lines: List of AGP lines for all scaffolds
        - scaffold_confidences: Dict mapping contig original_name ->
          (grouping, location, orientation) confidence from RagTag
    """
    work_dir.mkdir(parents=True, exist_ok=True)

    # Group contigs by (ref_id, haplotype group)
    groups = _group_contigs_by_haplotype(
        classifications, best_ref, contig_refs, qr_best_chain_ident or {},
        include_rdna=include_rdna,
    )
    no_join = no_join or set()
    own_copies = _own_assembly_copies(classifications, best_ref)
    for clf in classifications:
        if clf.original_name in own_copies:
            clf.scaffold_exclusion = "own_assembly_copy"
    no_set = _no_contig_set(classifications)
    for clf in classifications:
        if clf.original_name in no_set:
            clf.scaffold_exclusion = "no_contig_set"
    if no_set:
        logger.info(f"Not joining {len(no_set)} chromosome contig(s) in no contig set")
    if any(
        c.classification == "chrom_fragment" and c.redundancy_cov is not None
        for c in classifications
    ) and not any(c.depth_ratio is not None for c in classifications):
        logger.info(
            "No read depth: only near-identical copies of chromosome sequence "
            "are kept out of scaffold joins (haplotigs need --reads)"
        )
    excluded = no_join | set(own_copies)
    if excluded:
        groups = {
            key: [c for c in members if c not in excluded]
            for key, members in groups.items()
        }
    all_confidences: Dict[str, Tuple[float, float, float]] = {}

    if not groups:
        logger.warning("No contigs to scaffold")
        return {}, [], {}

    # Capture assembly context for thread-local propagation to worker threads
    from dnadis.utils.logging_config import _assembly_context
    _asm_ctx = getattr(_assembly_context, "name", "")

    # Build classification lookup
    clf_lookup = {clf.original_name: clf for clf in classifications}
    # (5', 3') telomere calls on each contig's input strand
    telomeres = {
        clf.original_name: (bool(clf.has_5p_telomere), bool(clf.has_3p_telomere))
        for clf in classifications
        if clf.has_5p_telomere or clf.has_3p_telomere
    }
    # Contigs left out of joins for their telomeres; emitted on their own.
    telomere_inward: Dict[str, Optional[str]] = {}

    # Check RagTag availability once
    have_ragtag = have_exe("ragtag.py")
    if not have_ragtag:
        logger.warning(
            "ragtag.py not found in PATH -- using built-in scaffolder. "
            "Install RagTag for better results: conda install -c bioconda ragtag"
        )

    # Load query sequences
    logger.info("Loading query sequences for scaffolding")
    query_seqs = read_fasta_sequences(query_fasta)

    # Load reference sequences (for RagTag)
    ref_seqs: Dict[str, str] = {}
    if have_ragtag:
        ref_seqs = read_fasta_sequences(ref_fasta)

    # Fragments placed into input scaffold gaps of the group's chromosome
    # contigs leave the group; the contigs become composites.  Fragments of a
    # group with gapped contigs that were not placed keep why in ``gap_unplaced``.
    composites: Dict[str, List[_Part]] = {}
    gap_unplaced: Dict[str, str] = {}
    ref_blocks = _index_ref_blocks(macro_block_rows)
    if hic is not None:
        hic.gaps = query_gaps or {}
    if query_gaps:
        query_lengths = {name: len(seq) for name, seq in query_seqs.items()}
        for (ref_id, grp), members in sorted(groups.items()):
            anchors = [
                c for c in members
                if clf_lookup.get(c) and clf_lookup[c].classification == "chrom_assigned"
            ]
            gapped = [c for c in anchors if query_gaps.get(c)]
            fragments = [c for c in members if c not in anchors and c in query_lengths]
            if not gapped or not fragments:
                continue
            fills, placed, unplaced = _place_fragments_in_gaps(
                gapped, fragments, ref_id, query_gaps, ref_blocks, query_lengths, hic=hic,
            )
            composites.update(fills)
            gap_unplaced.update(unplaced)
            for frag, where in placed.items():
                logger.info(f"Placed {frag} into {where}")
            if placed:
                groups[(ref_id, grp)] = [c for c in members if c not in placed]
        n_placed = sum(
            1 for parts in composites.values() for p in parts
            if p[0] == "W" and p[1] not in composites
        )
        if n_placed:
            logger.done(
                f"Placed {n_placed} fragment(s) into input scaffold gaps of "
                f"{len(composites)} chromosome contig(s)"
            )

    # Process each (ref_id, grp) — trivial scaffolds first, then parallel
    all_scaffolded: Dict[str, str] = {}
    all_agp: List[str] = []

    # ---- First pass: collect trivial scaffolds (T2T, single-contig) ----
    # These are instant and don't need parallelization.
    # Also collect multi-contig groups for the parallel second pass.
    work_list: List[Tuple[str, str, List[str]]] = []  # (scaffold_name, ref_id, contig_names)

    # References whose contigs were split into query subgenome sets; their
    # scaffolds carry the set suffix (_s1, _s2, …) like the contig names.
    # Given contig sets are named per set (one set of a reference
    # subgenome can stay unsuffixed beside suffixed ones), so there the
    # suffix follows the group's own contigs.
    split_refs = {
        clf.assigned_ref_id for clf in clf_lookup.values()
        if clf.query_subgenome and clf.assigned_ref_id
    }
    by_set = any(clf.contig_set for clf in clf_lookup.values())
    split_groups = {
        (clf.assigned_ref_id, clf.query_subgenome_grp) for clf in clf_lookup.values()
        if clf.query_subgenome and clf.assigned_ref_id
    }

    for (ref_id, grp) in sorted(groups.keys()):
        contig_names = groups[(ref_id, grp)]
        if not contig_names:
            continue

        # Determine scaffold name
        base_name = ref_norm_to_orig.get(ref_id, ref_id) if ref_norm_to_orig else ref_id
        split = (ref_id, grp) in split_groups if by_set else ref_id in split_refs
        if split or grp > 1:
            scaffold_name = f"{base_name}_s{grp}"
        else:
            scaffold_name = base_name

        # Telomere-to-telomere handling: emit each contig with telomeres at
        # both ends as its own scaffold, with the fragments placed into its
        # input gaps above.  The group's other fragments are not joined to
        # it; they are emitted unplaced below, since RagTag would only append
        # them at the ends.  Fragments redundant with the T2T contig were
        # already demoted to chrom_debris, so the ones left here carry
        # sequence it lacks.
        chrom_assigned_in_group = [
            c for c in contig_names
            if clf_lookup.get(c) and clf_lookup[c].classification == "chrom_assigned"
        ]
        t2t_contigs = [
            c for c in chrom_assigned_in_group
            if clf_lookup[c].is_chromosome_scale
            and clf_lookup[c].has_5p_telomere
            and clf_lookup[c].has_3p_telomere
        ]

        if t2t_contigs:
            t2t_set = set(t2t_contigs)

            for t2t_contig in t2t_contigs:
                t2t_name = clf_lookup[t2t_contig].new_name or scaffold_name
                n_gaps = clf_lookup[t2t_contig].n_gaps
                _emit_trivial_scaffold(
                    t2t_name, t2t_contig, query_seqs, contig_orientations,
                    all_scaffolded, all_agp,
                    log_label=f"T2T with {n_gaps} scaffold gap(s)" if n_gaps else "T2T",
                    composites=composites, gap_size=gap_size,
                )

            # Emit non-T2T chrom_assigned contigs as their own trivial
            # scaffolds — these are separate chromosomal copies that should
            # not be dropped just because a T2T copy exists in the same group.
            non_t2t_chrom = [
                c for c in chrom_assigned_in_group if c not in t2t_set
            ]
            dropped = [c for c in contig_names if c not in chrom_assigned_in_group]
            for contig in dropped:
                if contig in gap_unplaced:
                    clf_lookup[contig].scaffold_exclusion = gap_unplaced[contig]
            if dropped:
                n_chim = sum(1 for c in dropped if gap_unplaced.get(c) == "chimeric_fragment")
                n_gap = sum(1 for c in dropped if c in gap_unplaced) - n_chim
                reason = "T2T copy exists"
                if n_gap:
                    reason += f"; {n_gap} fit no single input gap"
                if n_chim:
                    reason += f"; {n_chim} chimeric"
                logger.info(
                    f"{scaffold_name}: leaving {len(dropped)} fragment contig(s) "
                    f"unplaced ({reason})"
                )
            for contig in non_t2t_chrom:
                clf = clf_lookup.get(contig)
                ctg_name = (clf.new_name if clf and clf.new_name else scaffold_name)
                _emit_trivial_scaffold(
                    ctg_name, contig, query_seqs, contig_orientations,
                    all_scaffolded, all_agp, log_label="non-T2T chrom copy",
                    composites=composites, gap_size=gap_size,
                )

            continue  # T2T + copies emitted; skip multi-contig scaffolding

        # A contig with telomeres at both ends that is not a T2T copy (a
        # piece of a split copy other than its largest such piece, a
        # fragment, an rDNA contig with include_rdna) is not joined either:
        # any join would put one of its telomeres inside the scaffold.
        if len(contig_names) > 1:
            capped = [c for c in contig_names if telomeres.get(c) == (True, True)]
            if capped:
                for contig in capped:
                    clf_lookup[contig].scaffold_exclusion = "telomere_inward"
                telomere_inward.update({c: None for c in capped})
                logger.info(
                    f"{scaffold_name}: not joining {len(capped)} contig(s) with "
                    f"telomeres at both ends: {', '.join(capped)}"
                )
                contig_names = [c for c in contig_names if c not in capped]
                if not contig_names:
                    continue

        # Single-contig group: emit trivial AGP without invoking RagTag.
        # Uses clf.new_name to preserve fragment/copy suffixes (e.g. chr14A_f1)
        # so that pairwise FASTA headers match contig_summary names.
        if len(contig_names) == 1:
            contig = contig_names[0]
            clf = clf_lookup.get(contig)
            trivial_name = (clf.new_name if clf and clf.new_name else scaffold_name)
            _emit_trivial_scaffold(
                trivial_name, contig, query_seqs, contig_orientations,
                all_scaffolded, all_agp, log_label="single contig",
                composites=composites, gap_size=gap_size,
            )
            continue

        # Multi-contig group: needs scaffolding — add to work list
        work_list.append((scaffold_name, ref_id, contig_names))

    out_of_order: Dict[str, str] = {}
    hic_excluded: Dict[str, str] = {}

    def _collect_group_result(result: _ScaffoldGroupResult) -> None:
        for contig, reason in result.hic_excluded.items():
            clf_lookup[contig].scaffold_exclusion = reason
        hic_excluded.update(result.hic_excluded)
        for contig, neighbour in result.out_of_order.items():
            clf_lookup[contig].scaffold_exclusion = "out_of_reference_order"
            nb = clf_lookup.get(neighbour)
            out_of_order[contig] = nb.new_name if nb and nb.new_name else neighbour
        for contig, capped in result.telomere_inward.items():
            clf_lookup[contig].scaffold_exclusion = (
                "telomere_inward" if capped is None else "beyond_telomere"
            )
        telomere_inward.update(result.telomere_inward)
        all_confidences.update(result.confidences)
        if not result.scaffold_seq:
            return
        all_scaffolded[result.scaffold_name] = result.scaffold_seq
        all_agp.extend(result.agp_lines)
        # Contigs RagTag could not place keep their contig names, like
        # single-contig groups.
        for contig in result.unplaced:
            clf = clf_lookup.get(contig)
            name = clf.new_name if clf and clf.new_name else contig
            if name in all_scaffolded:
                name = contig
            _emit_trivial_scaffold(
                name, contig, query_seqs, contig_orientations,
                all_scaffolded, all_agp, log_label="unplaced by RagTag",
                composites=composites, gap_size=gap_size,
            )

    def _guard_args(ref_id: str, contig_names: List[str]) -> dict:
        """Fragments of a group, footprints and contig end positions on its
        own reference and telomere calls, for the layout guard
        (``_guard_layout``)."""
        return dict(
            fragments={
                c for c in contig_names
                if clf_lookup.get(c) and clf_lookup[c].classification == "chrom_fragment"
            },
            footprints=_footprints(contig_names, ref_id, ref_blocks),
            telomeres={c: telomeres[c] for c in contig_names if c in telomeres},
            contig_ends=_contig_ends(contig_names, ref_id, ref_blocks),
        )

    # ---- Second pass: scaffold multi-contig groups (possibly in parallel) ----
    if work_list:
        if hic is not None:
            hic.sc()    # load or build the contact index here, not in a worker
        n_jobs = len(work_list)
        if n_jobs == 1:
            # Single job: run directly with all threads, no executor overhead
            job_threads = max(1, threads)
            scaffold_name, ref_id, contig_names = work_list[0]
            logger.info(
                f"Scaffolding 1 multi-contig group with {job_threads} threads"
            )
            result = _scaffold_group(
                scaffold_name=scaffold_name,
                ref_id=ref_id,
                contig_names=contig_names,
                query_seqs=query_seqs,
                ref_seqs=ref_seqs,
                contig_orientations=contig_orientations,
                qr_ref_ranges=qr_ref_ranges,
                ref_norm_to_orig=ref_norm_to_orig,
                have_ragtag=have_ragtag,
                work_dir=work_dir,
                threads=job_threads,
                gap_size=gap_size,
                assembly_context=_asm_ctx,
                composites=composites,
                hic=hic,
                **_guard_args(ref_id, contig_names),
            )
            _collect_group_result(result)
        else:
            # Multiple jobs: run in parallel
            max_workers = min(n_jobs, max(1, threads // 4))
            job_threads = max(1, threads // max_workers)
            logger.info(
                f"Scaffolding {n_jobs} multi-contig groups in parallel "
                f"({max_workers} workers, {job_threads} threads each)"
            )

            def _submit_job(
                item: Tuple[str, str, List[str]],
            ) -> _ScaffoldGroupResult:
                s_name, r_id, c_names = item
                return _scaffold_group(
                    scaffold_name=s_name,
                    ref_id=r_id,
                    contig_names=c_names,
                    query_seqs=query_seqs,
                    ref_seqs=ref_seqs,
                    contig_orientations=contig_orientations,
                    qr_ref_ranges=qr_ref_ranges,
                    ref_norm_to_orig=ref_norm_to_orig,
                    have_ragtag=have_ragtag,
                    work_dir=work_dir,
                    threads=job_threads,
                    gap_size=gap_size,
                    assembly_context=_asm_ctx,
                    composites=composites,
                    hic=hic,
                    **_guard_args(r_id, c_names),
                )

            with ThreadPoolExecutor(max_workers=max_workers) as pool:
                futures = [pool.submit(_submit_job, item) for item in work_list]
                # Collect results in submission order (= sorted key order)
                for future in futures:
                    _collect_group_result(future.result())

    # Every chromosome contig belongs in the scaffold set.  Contigs not placed
    # above (fragments beside a T2T copy that fit no single input gap, extra
    # copies, fragments that copy own-chromosome sequence, fragments joined
    # out of reference order, contigs left out for their telomeres,
    # fragments without a reference, no_join contigs, groups that produced
    # no scaffold) are emitted on their own under their contig names, like
    # contigs RagTag could not place.  Contigs left out for their telomeres
    # are emitted whatever their class (rDNA contigs scaffolded with
    # include_rdna), as contigs RagTag could not place are.
    placed = {
        fields[5] for fields in (line.split("\t") for line in all_agp)
        if len(fields) > 5 and fields[4] == "W"
    }
    for clf in classifications:
        if (clf.classification not in ("chrom_assigned", "chrom_fragment")
                and clf.original_name not in telomere_inward):
            continue
        if clf.original_name in placed:
            continue
        name = clf.new_name or clf.original_name
        if name in all_scaffolded:
            name = clf.original_name
        _emit_trivial_scaffold(
            name, clf.original_name, query_seqs, contig_orientations,
            all_scaffolded, all_agp,
            log_label=(
                "in no contig set, not joined" if clf.original_name in no_set
                else "sister-placed, not joined" if clf.original_name in no_join
                else f"copy of {own_copies[clf.original_name]}, not joined:"
                if clf.original_name in own_copies
                else f"within {out_of_order[clf.original_name]} on the reference, not joined:"
                if clf.original_name in out_of_order
                else f"{hic_excluded[clf.original_name]}, not joined:"
                if clf.original_name in hic_excluded
                else "telomere would face into the scaffold, not joined:"
                if telomere_inward.get(clf.original_name, "") is None
                else f"beyond the telomere of {telomere_inward[clf.original_name]}, not joined:"
                if clf.original_name in telomere_inward
                else "unplaced"
            ),
            composites=composites, gap_size=gap_size,
        )

    logger.done(f"Scaffolded {len(all_scaffolded)} chromosomes")
    return all_scaffolded, all_agp, all_confidences
