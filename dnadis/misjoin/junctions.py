"""Reference-chromosome switches along a contig, from dnadis macro blocks.

A contig's macro blocks (``<asm>.macro_blocks.tsv``) are ordered along the
contig and grouped into *runs* of consecutive blocks on one reference
chromosome.  Only blocks on nuclear chromosomes count (``kind`` =
``nuclear`` in the run's ``reference.ref_lengths.tsv``; without that
column, organelle blocks are dropped): unplaced scaffolds and organelles are
not chromosomes, so blocks on them neither split a run nor make a
junction.  Runs whose reference footprint is less than half their query
span or their aligned bp (``detection/rearrangements.py:clears_ref_span``,
the gate of the rearrangement calls, here over the merged chain ranges of
the macro blocks and the run's aligned bp; the TSV has no alignment-block
intervals) are copies of a short reference repeat piled onto one locus (a
satellite or transposon array), or a region the reference holds collapsed:
the reference does not place that chromosome there.  Their junctions are
kept with ``Side.piled`` set (the call is flagged ``piled_side`` and not
broken without reads, except at a scaffold gap): dropping the run would also drop a misjoin at the
array's edge, such as a scaffold gap joining it to the rest of the
chromosome.  Runs with less than ``min_side_bp`` of aligned sequence are
dropped, smallest first, and their neighbors re-merged, so short
off-target blocks (repeats, small segments placed elsewhere by a divergent
reference) do not split a run.  Each boundary between two remaining runs on different
reference chromosomes is a *junction*: a candidate break.

A run can also join two copies of its chromosome (``copy_switch``; with
``min_repeat_bp``): two haplotypes, lineages or homeologs that the reference
holds as one chromosome, joined where a stretch of the reference occurs
twice along the contig.  Along the run's main strand, the reference then
runs back by ``min_repeat_bp`` or more, and the collinear pieces on either
side share that much reference (``copy_cuts``).  The run is split there and
the boundary is a junction like the others; ``Junction.repeat`` is the
reference both sides hold, and each side's ``identity`` (to the reference)
tells the copies apart when they differ in divergence from it.  Tandem
duplications and segmental duplications shorter than ``min_repeat_bp`` stay
in their run, as do inversions (their blocks are on the other strand) and
segments moved within the chromosome (they share no reference with their
neighbors).  Short runs of other chromosomes (contig extent under
``max_bridge_bp`` between the two copies, such as repeats the reference
holds elsewhere) do not hide a copy switch: they are dropped, and the copy
switch spans them (``bridge_copy_switches``).

The junction interval runs from the end of the last block of the left run to
the start of the first block of the right run (contig coordinates, 0-based
half-open, as in PAF).  The reference cannot place the break more precisely
than this; sister assemblies (``sisters.py``) and reads (``reads.py``)
narrow it.
"""
from __future__ import annotations

import csv
import re
from collections import defaultdict
from dataclasses import dataclass, field
from pathlib import Path
from typing import Collection, Dict, Iterable, List, Optional, Sequence, Tuple

from dnadis.detection.rearrangements import clears_ref_span
from dnadis.utils.io_utils import merge_intervals, open_maybe_gzip
from dnadis.utils.reference_utils import normalize_organelle_id


CHROMOSOME_SWITCH = "chromosome_switch"
COPY_SWITCH = "copy_switch"
# a drop of Hi-C cis contacts inside a contig (``misjoin/drops.py``)
HIC_DROP = "hic_drop"
# the subgenome of a junction side without macro blocks: any
ANY_SUBGENOME = "*"


@dataclass(frozen=True)
class Block:
    """One macro block: a chain of a contig on one reference chromosome."""

    contig: str
    contig_len: int
    ref_id: str
    subgenome: str
    strand: str
    qstart: int
    qend: int
    ref_start: int
    ref_end: int
    union_bp: int
    identity: Optional[float] = None   # chain identity to the reference

    @property
    def sort_key(self) -> Tuple[int, int, str, int]:
        return (self.qstart, self.qend, self.ref_id, self.ref_start)


@dataclass
class Run:
    """Consecutive blocks of one contig on one reference chromosome."""

    ref_id: str
    blocks: List[Block] = field(default_factory=list)

    @property
    def qstart(self) -> int:
        return min(b.qstart for b in self.blocks)

    @property
    def qend(self) -> int:
        return max(b.qend for b in self.blocks)

    @property
    def aligned_bp(self) -> int:
        return sum(b.union_bp for b in self.blocks)

    def ref_span(self) -> Tuple[int, int]:
        return min(b.ref_start for b in self.blocks), max(b.ref_end for b in self.blocks)

    @property
    def identity(self) -> Optional[float]:
        """Identity to the reference, weighted by aligned bp (None without it)."""
        return weighted_identity(self.blocks)


def weighted_identity(blocks: Iterable[Block]) -> Optional[float]:
    pairs = [(b.identity, b.union_bp) for b in blocks if b.identity is not None]
    w = sum(bp for _, bp in pairs)
    return sum(i * bp for i, bp in pairs) / w if w else None


@dataclass
class Side:
    """One side of a junction.  A side of a Hi-C drop (``HIC_DROP``) with no
    macro block has no reference: ``ref_id`` is empty, ``subgenome`` is
    ``ANY_SUBGENOME`` and the reference positions are None."""

    ref_id: str
    subgenome: str
    ref_pos: int          # reference position of the block end nearest the junction
    strand: str           # strand of that block
    aligned_bp: int       # aligned bp of the whole run
    qstart: int           # run extent on the contig
    qend: int
    ref_start: int        # run extent on the reference
    ref_end: int
    piled: bool = False   # the run is piled onto a short stretch of reference
    identity: Optional[float] = None   # the run's identity to the reference


@dataclass(frozen=True)
class Repeat:
    """Reference both sides of a copy switch hold: the stretch from the
    first to the last shared base, and the shared bp in it."""

    ref_start: int
    ref_end: int
    bp: int
    # the last block of the copy before the switch and the first after it
    # (main strand, stray hits dropped): the sides' reference positions
    left_end: Optional["Block"] = field(default=None, compare=False, repr=False)
    right_start: Optional["Block"] = field(default=None, compare=False, repr=False)


@dataclass
class Junction:
    """A switch between reference chromosomes along a contig."""

    contig: str
    contig_len: int
    index: int            # 1-based, in contig order
    left: Side
    right: Side
    start: int            # junction interval on the contig (0-based, half-open)
    end: int
    kind: str = CHROMOSOME_SWITCH
    repeat: Optional[Repeat] = None   # copy_switch: reference both sides hold

    @property
    def junction_id(self) -> str:
        return f"{self.contig}:{'h' if self.kind == HIC_DROP else 'j'}{self.index}"

    @property
    def subgenomes(self) -> Tuple[str, ...]:
        return tuple(sorted({self.left.subgenome, self.right.subgenome}))


def _int(row: dict, key: str) -> int:
    return int(float(row[key]))


def read_reference_lengths(results_dir: Path) -> Tuple[Dict[str, int], Optional[set]]:
    """Reference lengths and nuclear chromosome ids of a dnadis run.

    From ``<results_dir>/reference/reference.ref_lengths.tsv``; the id set
    is None when the file or its ``kind`` column is missing.
    """
    path = Path(results_dir) / "reference" / "reference.ref_lengths.tsv"
    lengths: Dict[str, int] = {}
    nuclear: Optional[set] = None
    if not path.exists():
        return lengths, nuclear
    with open_maybe_gzip(path, "rt") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        has_kind = "kind" in (reader.fieldnames or [])
        if has_kind:
            nuclear = set()
        for row in reader:
            lengths[row["ref_id"]] = _int(row, "ref_len")
            if has_kind and row["kind"] == "nuclear":
                nuclear.add(row["ref_id"])
    return lengths, nuclear


def read_macro_blocks(
    path: Path, chromosomes: Optional[Collection[str]] = None,
) -> Dict[str, List[Block]]:
    """contig -> its macro blocks on nuclear chromosomes, sorted along the contig.

    With *chromosomes*, only blocks on those reference sequences are kept;
    otherwise blocks on organelle sequences are dropped (organelle-derived
    insertions in nuclear sequence are expected).
    """
    out: Dict[str, List[Block]] = defaultdict(list)
    with open_maybe_gzip(Path(path), "rt") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if chromosomes is not None:
                if row["ref_id"] not in chromosomes:
                    continue
            elif normalize_organelle_id(row["ref_id"]):
                continue
            out[row["contig"]].append(Block(
                contig=row["contig"],
                contig_len=_int(row, "contig_len"),
                ref_id=row["ref_id"],
                subgenome=row.get("subgenome") or "",
                strand=row["strand"],
                qstart=_int(row, "qstart"),
                qend=_int(row, "qend"),
                ref_start=_int(row, "ref_start"),
                ref_end=_int(row, "ref_end"),
                union_bp=_int(row, "union_bp"),
                identity=float(row["identity"]) if row.get("identity") not in (None, "", "NA") else None,
            ))
    return {c: sorted(bs, key=lambda b: b.sort_key) for c, bs in out.items()}


def _merge_adjacent(runs: List[Run]) -> List[Run]:
    merged: List[Run] = []
    for r in runs:
        if merged and merged[-1].ref_id == r.ref_id:
            merged[-1].blocks.extend(r.blocks)
        else:
            merged.append(Run(r.ref_id, list(r.blocks)))
    return merged


def piled_on_reference(run: Run) -> bool:
    """Whether *run* covers less reference than half its query span or half
    its aligned bp (``clears_ref_span``, over merged chain ranges)."""
    _, ref = merge_intervals([(b.ref_start, b.ref_end) for b in run.blocks])
    _, query = merge_intervals([(b.qstart, b.qend) for b in run.blocks])
    return not (clears_ref_span(ref, query) and clears_ref_span(ref, run.aligned_bp))


def build_runs(blocks: Iterable[Block], min_block_bp: int, min_side_bp: int) -> List[Run]:
    """Group blocks into runs per reference chromosome along the contig.

    Blocks under *min_block_bp* aligned bp are ignored.  Runs under
    *min_side_bp* are removed one at a time, smallest first (ties:
    leftmost), re-merging their neighbours after each removal.
    """
    kept = sorted((b for b in blocks if b.union_bp >= min_block_bp), key=lambda b: b.sort_key)
    runs = _merge_adjacent([Run(b.ref_id, [b]) for b in kept])
    while runs:
        small = [(r.aligned_bp, r.qstart, i) for i, r in enumerate(runs) if r.aligned_bp < min_side_bp]
        if not small:
            break
        _, _, i = min(small)
        runs = _merge_adjacent(runs[:i] + runs[i + 1:])
    return runs


def _start_pos(b: Block) -> int:
    """Reference position of a block's first base along the contig."""
    return b.ref_start if b.strand == "+" else b.ref_end


def _end_pos(b: Block) -> int:
    """Reference position of a block's last base along the contig."""
    return b.ref_end if b.strand == "+" else b.ref_start


def _last(blocks: Sequence[Block]) -> Block:
    return max(blocks, key=lambda b: (b.qend, b.union_bp, b.qstart))


def _first(blocks: Sequence[Block]) -> Block:
    return min(blocks, key=lambda b: (b.qstart, -b.union_bp, b.qend))


def _back(left: Sequence[Block], right: Sequence[Block]) -> int:
    """How far the reference runs back from the end of *left* to the start
    of *right* (blocks of one strand, along the contig): positive when the
    right piece starts on the reference before the left piece ends."""
    a, b = _end_pos(_last(left)), _start_pos(_first(right))
    return a - b if _first(right).strand == "+" else b - a


def _ref_overlap(
    left: Sequence[Block], right: Sequence[Block], max_gap: int,
) -> Tuple[int, Tuple[int, int]]:
    """Reference the chain ranges of *left* and *right* share: the bp and
    the stretch from the first to the last shared base, in the cluster of
    shared intervals (gaps of at most *max_gap* between them) with the most
    bp, so a stray hit far from the rest does not stretch it."""
    a, _ = merge_intervals([(b.ref_start, b.ref_end) for b in left])
    b, _ = merge_intervals([(x.ref_start, x.ref_end) for x in right])
    shared: List[Tuple[int, int]] = []
    i = k = 0
    while i < len(a) and k < len(b):
        lo, hi = max(a[i][0], b[k][0]), min(a[i][1], b[k][1])
        if hi > lo:
            shared.append((lo, hi))
        if a[i][1] <= b[k][1]:
            i += 1
        else:
            k += 1
    clusters: List[List[Tuple[int, int]]] = []
    for iv in shared:
        if clusters and iv[0] - clusters[-1][-1][1] <= max_gap:
            clusters[-1].append(iv)
        else:
            clusters.append([iv])
    if not clusters:
        return 0, (0, 0)
    best = max(clusters, key=lambda c: (sum(e - s for s, e in c), -c[0][0]))
    return sum(e - s for s, e in best), (best[0][0], best[-1][1])


def _collinear_pieces(blocks: Sequence[Block], max_jump: int) -> List[List[Block]]:
    """Blocks (one strand, in contig order) split wherever the reference
    jumps back or ahead by more than *max_jump* from the end of the piece so
    far to the next block.  A block within the contig span of the piece's
    last block (a nested alignment) stays in the piece."""
    pieces: List[List[Block]] = []
    last: Optional[Block] = None
    for b in blocks:
        if last is not None and (b.qend <= last.qend or abs(_back([last], [b])) <= max_jump):
            pieces[-1].append(b)
            last = _last([last, b])
            continue
        pieces.append([b])
        last = b
    return pieces


def _main_strand(blocks: Sequence[Block]) -> List[Block]:
    """The blocks on the strand with the most aligned bp."""
    by_strand: Dict[str, int] = defaultdict(int)
    for b in blocks:
        by_strand[b.strand] += b.union_bp
    strand = max(sorted(by_strand), key=lambda s: by_strand[s])
    return [b for b in blocks if b.strand == strand]


def copy_cuts(
    run: Run, min_repeat_bp: int, min_copy_bp: int, min_repeat_frac: float = 0.5,
) -> List[Tuple[int, int, "Repeat"]]:
    """Where *run* switches from one copy of its chromosome to another.

    Along the run's main strand (most aligned bp), the blocks are split
    into collinear pieces wherever the reference jumps by more than
    *min_repeat_bp* from one block to the next.  Pieces with less than
    *min_copy_bp* aligned are dropped, smallest first, and the rest split
    again (a repeat block aligned elsewhere on the chromosome makes a short
    piece of its own).  Neighboring pieces are then joined unless the
    reference runs back by more than *min_repeat_bp* between them: a jump
    ahead is a deletion relative to the reference, or sequence the
    reference does not align to, and the strand of an inversion is not the
    main strand.  The joined pieces on either side of a jump back must
    share *min_repeat_bp* of reference (their merged chain ranges), over at
    least *min_repeat_frac* of the stretch from the first to the last
    shared base (``_ref_overlap``): the reference stretch they share occurs
    twice along the contig.  Otherwise they are joined too: a segment moved
    within the chromosome shares no reference with its neighbors, and segmental
    duplications around a centromere share scattered stretches.  A tandem
    duplication shorter than *min_repeat_bp* is not a copy switch.

    Returns [(left piece end, right piece start, shared reference)] in
    contig order.
    """
    kept = sorted(_main_strand(run.blocks), key=lambda b: b.sort_key)
    while True:
        pieces = _collinear_pieces(kept, min_repeat_bp)
        small = [(sum(b.union_bp for b in pc), pc[0].qstart, i)
                 for i, pc in enumerate(pieces) if sum(b.union_bp for b in pc) < min_copy_bp]
        if not small:
            break
        _, _, i = min(small)
        drop = set(map(id, pieces[i]))
        kept = [b for b in kept if id(b) not in drop]
    segs: List[List[Block]] = []
    for pc in pieces:
        if segs and _back(segs[-1], pc) <= min_repeat_bp:
            segs[-1].extend(pc)
        else:
            segs.append(list(pc))
    while True:
        shared = [_ref_overlap(a, b, min_repeat_bp) for a, b in zip(segs, segs[1:])]
        weak = [i for i, (bp, (lo, hi)) in enumerate(shared)
                if bp < min_repeat_bp or bp < min_repeat_frac * (hi - lo)]
        if not weak:
            break
        i = weak[0]
        segs[i:i + 2] = [segs[i] + segs[i + 1]]
    return [(_last(a).qend, _first(b).qstart,
             Repeat(stretch[0], stretch[1], bp, left_end=_last(a), right_start=_first(b)))
            for a, b, (bp, stretch) in zip(segs, segs[1:], shared)]


def bridge_copy_switches(
    runs: List[Run], max_bridge_bp: int, min_repeat_bp: int, min_copy_bp: int,
    min_repeat_frac: float = 0.5,
) -> List[Tuple[Run, Optional[Repeat]]]:
    """Runs, with short runs of other chromosomes between two copies of one
    chromosome dropped.

    Where the next run on a run's chromosome starts less than
    *max_bridge_bp* along the contig after it ends, each run between them
    spans less than *max_bridge_bp* and ends within the next run's extent,
    and ``copy_cuts`` on the blocks of the two cuts between them, the runs
    between them are
    dropped and the two stay apart (a run of another chromosome there,
    often repeats the reference holds elsewhere, would otherwise give two
    chromosome switches around a short insert).  Returns [(run, the
    reference it shares with the run before it, or None)].
    """
    out: List[Tuple[Run, Optional[Repeat]]] = []
    incoming: Optional[Repeat] = None
    i = 0
    while i < len(runs):
        run = runs[i]
        out.append((run, incoming))
        incoming, nxt = None, i + 1
        k = next((k for k in range(i + 2, len(runs)) if runs[k].ref_id == run.ref_id), None)
        # the runs between must lie within the gap's reach, not run on past it
        if (min_repeat_bp > 0 and max_bridge_bp > 0 and k is not None
                and runs[k].qstart - run.qend < max_bridge_bp
                and all(runs[m].qend - runs[m].qstart < max_bridge_bp
                        and runs[m].qend <= runs[k].qend for m in range(i + 1, k))):
            both = Run(run.ref_id, run.blocks + runs[k].blocks)
            across = [r for a, b, r in copy_cuts(both, min_repeat_bp, min_copy_bp, min_repeat_frac)
                      if a <= run.qend and b >= runs[k].qstart]
            if across:
                incoming, nxt = across[0], k
        i = nxt
    return out


def split_copies(
    runs: Sequence[Tuple[Run, Optional[Repeat]]], min_repeat_bp: int, min_copy_bp: int,
    min_repeat_frac: float = 0.5,
) -> List[Tuple[Run, Optional[Repeat]]]:
    """Runs split at copy switches (``copy_cuts``).

    *runs*: [(run, the reference it shares with the run before it, or
    None)], as from ``bridge_copy_switches``.  Each block goes to the side
    of a cut its midpoint lies on.  Returns the parts in the same form.
    """
    out: List[Tuple[Run, Optional[Repeat]]] = []
    for run, incoming in runs:
        cuts = copy_cuts(run, min_repeat_bp, min_copy_bp, min_repeat_frac) if min_repeat_bp > 0 else []
        if not cuts:
            out.append((run, incoming))
            continue
        mids = [(a + b) / 2 for a, b, _ in cuts]
        parts: List[List[Block]] = [[] for _ in range(len(cuts) + 1)]
        for b in run.blocks:
            m = (b.qstart + b.qend) / 2
            parts[sum(m >= x for x in mids)].append(b)
        pending: Optional[Repeat] = None
        for blocks, rep in zip(parts, [incoming] + [r for _, _, r in cuts]):
            # a part without blocks joins two cuts into one: keep the larger repeat
            if rep is not None and (pending is None or rep.bp > pending.bp):
                pending = rep
            if blocks:
                out.append((Run(run.ref_id, blocks), pending))
                pending = None
    return out


def _side(run: Run, nearest: Block, at_end: bool, gate: bool) -> Side:
    pos = _end_pos(nearest) if at_end else _start_pos(nearest)
    rs, re_ = run.ref_span()
    return Side(
        ref_id=run.ref_id, subgenome=nearest.subgenome, ref_pos=pos,
        strand=nearest.strand, aligned_bp=run.aligned_bp,
        qstart=run.qstart, qend=run.qend, ref_start=rs, ref_end=re_,
        piled=gate and piled_on_reference(run), identity=run.identity,
    )


def find_junctions(
    blocks_by_contig: Dict[str, List[Block]],
    min_block_bp: int = 10_000,
    min_side_bp: int = 50_000,
    ref_span_gate: bool = True,
    min_repeat_bp: int = 0,
    min_copy_bp: int = 0,
    min_repeat_frac: float = 0.5,
    max_bridge_bp: int = 0,
) -> List[Junction]:
    """All reference-chromosome switches, and with *min_repeat_bp* the copy
    switches (``copy_cuts``, ``bridge_copy_switches``), contigs in name order."""
    out: List[Junction] = []
    copy_bp = max(min_copy_bp, min_side_bp)
    for contig in sorted(blocks_by_contig):
        blocks = blocks_by_contig[contig]
        runs = build_runs(blocks, min_block_bp, min_side_bp)
        runs = split_copies(
            bridge_copy_switches(runs, max_bridge_bp, min_repeat_bp, copy_bp, min_repeat_frac),
            min_repeat_bp, copy_bp, min_repeat_frac)
        for n, ((left, _), (right, repeat)) in enumerate(zip(runs, runs[1:]), start=1):
            a, b = left.qend, right.qstart
            # a copy switch's sides end where the copies do, not at an
            # inverted block or a stray repeat hit
            lb, rb = _last(left.blocks), _first(right.blocks)
            if (repeat is not None and any(x is repeat.left_end for x in left.blocks)
                    and any(x is repeat.right_start for x in right.blocks)):
                lb, rb = repeat.left_end, repeat.right_start
            out.append(Junction(
                contig=contig,
                contig_len=blocks[0].contig_len,
                index=n,
                left=_side(left, lb, at_end=True, gate=ref_span_gate),
                right=_side(right, rb, at_end=False, gate=ref_span_gate),
                start=min(a, b),
                end=max(a, b),
                kind=COPY_SWITCH if repeat is not None else CHROMOSOME_SWITCH,
                repeat=repeat,
            ))
    return out


_CHROM_RE = re.compile(r"^\D*?(\d+)")


def chromosome_number(ref_id: str) -> Optional[str]:
    """Chromosome number of a reference id (``chr05A`` -> ``5``), or None."""
    m = _CHROM_RE.match(ref_id)
    if not m:
        return None
    return m.group(1).lstrip("0") or "0"


def is_homeolog_switch(j: Junction) -> bool:
    """Both sides on the same chromosome number of different subgenomes."""
    if j.left.ref_id == j.right.ref_id:
        return False
    a, b = chromosome_number(j.left.ref_id), chromosome_number(j.right.ref_id)
    return a is not None and a == b


def find_partners(junctions: List[Junction], max_ref_dist: int = 1_000_000) -> Dict[str, str]:
    """Reciprocal partner of each junction among the other contigs' junctions.

    Two junctions are partners when they join the same two reference
    chromosomes, each at a reference position within *max_ref_dist* of the
    other's (the two products of one exchange, real or a repeat swap).
    Copy switches have none: the other product of a switch between two
    copies that repeats a stretch of the reference lacks that stretch, which
    is not a copy switch.
    Returns {junction_id: partner junction_id}; the closest partner wins.
    """
    by_pair: Dict[Tuple[str, str], List[Junction]] = defaultdict(list)
    for j in junctions:
        if j.kind != COPY_SWITCH:
            by_pair[tuple(sorted((j.left.ref_id, j.right.ref_id)))].append(j)
    out: Dict[str, str] = {}
    for js in by_pair.values():
        for j in js:
            pos_j = {j.left.ref_id: j.left.ref_pos, j.right.ref_id: j.right.ref_pos}
            best: Optional[Tuple[int, str]] = None
            for k in js:
                if k.contig == j.contig:
                    continue
                pos_k = {k.left.ref_id: k.left.ref_pos, k.right.ref_id: k.right.ref_pos}
                d = max(abs(pos_j[r] - pos_k[r]) for r in pos_j)
                if d <= max_ref_dist and (best is None or (d, k.junction_id) < best):
                    best = (d, k.junction_id)
            if best:
                out[j.junction_id] = best[1]
    return out


def _reach(side: Side, left: bool) -> int:
    """Where a side's run lies on the reference from its junction position:
    +1 above it, -1 below it."""
    return (1 if side.strand == "+" else -1) * (-1 if left else 1)


def join_match(a: Junction, b: Junction) -> Optional[Tuple[str, int]]:
    """How *b* relates to *a* when both join the same two reference
    chromosomes: ``same`` (the same join: each chromosome's run lies on the
    same side of its junction position on the reference, whichever way the
    contigs run) or ``reciprocal`` (the other product of an exchange: each
    lies on the other side), with the largest reference distance between
    the junction positions of one chromosome; None otherwise (another join
    of the two chromosomes, such as one arm of one joined to the other arm
    of the other).  Copy switches match nothing (see ``find_partners``).
    """
    if COPY_SWITCH in (a.kind, b.kind):
        return None
    if any(x.strand not in ("+", "-") for x in (a.left, a.right, b.left, b.right)):
        return None
    ra = {a.left.ref_id: (_reach(a.left, True), a.left.ref_pos),
          a.right.ref_id: (_reach(a.right, False), a.right.ref_pos)}
    rb = {b.left.ref_id: (_reach(b.left, True), b.left.ref_pos),
          b.right.ref_id: (_reach(b.right, False), b.right.ref_pos)}
    if len(ra) != 2 or set(ra) != set(rb):
        return None
    same = [ra[r][0] == rb[r][0] for r in ra]
    if all(same):
        kind = "same"
    elif not any(same):
        kind = "reciprocal"
    else:
        return None
    return kind, max(abs(ra[r][1] - rb[r][1]) for r in ra)


def matching_joins(
    junctions: List[Junction], max_ref_dist: int,
) -> Dict[str, List[Tuple[int, str, str]]]:
    """Junctions of other contigs that are the same join or its reciprocal
    product (``join_match()``), with junction positions at most
    *max_ref_dist* apart on the reference: {junction_id: [(distance,
    junction_id, kind), ...]}, closest first."""
    by_pair: Dict[Tuple[str, str], List[Junction]] = defaultdict(list)
    for j in junctions:
        by_pair[tuple(sorted((j.left.ref_id, j.right.ref_id)))].append(j)
    out: Dict[str, List[Tuple[int, str, str]]] = {}
    for js in by_pair.values():
        for j in js:
            near = []
            for k in js:
                if k.contig == j.contig:
                    continue
                m = join_match(j, k)
                if m is not None and m[1] <= max_ref_dist:
                    near.append((m[1], k.junction_id, m[0]))
            if near:
                out[j.junction_id] = sorted(near)
    return out
