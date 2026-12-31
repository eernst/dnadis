"""Read evidence at a candidate break: split-read clusters and spanning reads.

Reads aligned to the assembly's input contigs (BAM/CRAM with index) are
examined around each break:

* clipped alignment ends (primary or supplementary, MAPQ >= ``min_mapq``,
  clip >= ``min_clip``) inside the break interval, grouped by position
  (consecutive ends within ``bin_bp``); the largest group is the read-derived
  break position.  It is evidence of a break only when its reads are at least
  ``min_split_share`` of the reads there (those ending in it plus those
  running through its position): in repeats, reads from other copies end
  where their copy differs while most reads run through.  A smaller group
  that is still at least ``min_mixed_share`` of them (``split_mixed()``)
  keeps spanning reads from keeping the join.  What the clipped
  part of the read does (from the ``SA`` tag, ``clip_kind()``) decides
  whether an end counts.  One that rejoins the contig collinearly (same
  strand, in read order) within ``rejoin_max_gap`` bp of where it left,
  running on at least ``rejoin_min_past`` bp past that point, is an
  insertion in the read relative to the assembly (a transposon copy the
  assembly lacks), a deletion of up to ``rejoin_max_gap`` bp (a copy the
  assembly has and the read lacks) or a tandem duplication of up to that
  size (a copy the assembly collapsed), and the read runs through: the
  sequence on both sides is adjacent in the sample (a read that ends
  sooner only has to run on past it).  ``rejoin_max_gap`` stays below the
  shortest junction side, so a read skipping a whole side (a misjoined
  insert) is still split.  One whose clipped part aligns only to repeat
  copies (all pieces below ``min_mapq``, less than ``min_clip`` unaligned)
  ends inside such an insertion as well as it would at a join through that
  repeat, so it does not show where the sequence continues.  Neither counts
  as split.
* spanning reads: alignments (MAPQ >= ``min_mapq``) through the break with
  ``flank`` bp of sequence on each side: primary alignments, and pieces of
  a read joined across an insertion or deletion in the read
  (``joined_span()``, which may be supplementary when the read's primary
  alignment is the inserted repeat elsewhere).  For a single break the
  count is the fewest reads through any point of its interval, since a
  junction can lie anywhere in it; a repeat break needs reads that cover
  the whole shared segment.  Uniquely placed reads through a point show that
  the sequence is contiguous there in the sample.  They do not show that
  the two ends of the interval are joined: at a join through a repeat copy
  shared with another contig, reads from the left run to the far edge of the
  repeat and reads from the right start at its near edge, so every point has
  reads while none crosses the repeat.  So where enough reads run through
  every point, the fewest reads crossing any window of the interval that
  reads are cut in (split there, where the whole read would cross it; not
  reads that fold back on themselves, each at a place of its own) are
  counted too (``window_reads()``), for the widest window that reads would
  cross in contiguous sequence, from the reads beside the interval
  (``crossable_width()``).  For a repeat break the
  reads running through the edge itself are also counted (``edge_through``):
  reads that leave one edge of a segment and run through the other place
  the segment with the side they run into.  Where repeat sequence continues
  outside the edge, those reads must cover it too, since reads from a copy
  missing from the assembly align there with a high MAPQ.

Inside a tandem array (``tandem_run()``: k-mers recurring within a few kb,
from the contig sequence) reads from other arrays of the same repeat align
anywhere, are clipped where their copy differs, and get a MAPQ from small
copy differences.  There, a spanning read must cover the whole array plus
``flank``, and clipped ends inside the array (more than ``flank`` from its
edges) are not counted.
"""
from __future__ import annotations

import math
import re
from bisect import bisect_left
from collections import Counter
from dataclasses import dataclass, replace
from itertools import accumulate, groupby
from pathlib import Path
from typing import List, Optional, Sequence, Tuple

from dnadis.utils.io_utils import merge_intervals


@dataclass
class ReadParams:
    min_mapq: int = 20
    min_clip: int = 1_000
    bin_bp: int = 25
    pad: int = 5_000
    flank: int = 2_000
    min_split: int = 3
    min_spanning: int = 3
    min_split_share: float = 0.5
    min_mixed_share: float = 0.25
    tandem_k: int = 21
    tandem_bin: int = 1_000
    tandem_window: int = 10_000
    tandem_min_frac: float = 0.5
    tandem_min_bp: int = 5_000
    tandem_max_bp: int = 500_000
    rejoin_max_gap: int = 20_000
    rejoin_min_past: int = 1_000
    rejoin_max_overlap: int = 1_000     # on the read, between joined pieces
    # windows of a break interval reads must cross (``crossable_width()``),
    # where at least cross_min_cut reads are cut (``window_reads()``)
    cross_max_p: float = 0.2
    cross_min_cut: int = 2
    cross_reach: int = 100_000
    # count secondary alignments too: reads whose primary alignment is on
    # another copy of the sequence (``read_power()``'s reads at any MAPQ)
    secondary: bool = False


@dataclass
class ReadEvidence:
    split_reads: int = 0
    split_pos: Optional[int] = None
    split_through: int = 0          # reads running through split_pos
    spanning: int = 0
    edge_through: Optional[int] = None   # repeat edge: reads running through the edge
    # reads clipped at clipped_pos (split_pos, or without split reads the
    # largest cluster of other clipped ends) that are not split reads:
    clipped_pos: Optional[int] = None
    split_insert: int = 0           # rejoin the contig (insertion or deletion in the read)
    split_repeat: int = 0           # clipped part only in repeat copies
    # single break: width of the windows of its interval that reads should
    # cross, and the fewest reads crossing one that reads are cut in
    # (None: not measured, or no such window)
    window_bp: Optional[int] = None
    window_reads: Optional[int] = None

    @property
    def uncrossed(self) -> bool:
        """Whether no read crosses some window of the break interval that
        reads are long enough to cross and are cut in: reads through every
        point then do not show that its two ends are joined."""
        return self.window_reads == 0

    def split_supported(self, p: "ReadParams") -> bool:
        """Whether the clipped-end cluster is evidence of a break."""
        n = self.split_reads
        return n >= p.min_split and n >= p.min_split_share * (n + self.split_through)

    def split_mixed(self, p: "ReadParams") -> bool:
        """Whether the clipped-end cluster, below ``min_split_share`` or not,
        is too large a share of the reads at its position
        (``min_mixed_share``) for spanning reads to keep the join."""
        n = self.split_reads
        return n >= p.min_split and n >= p.min_mixed_share * (n + self.split_through)


def _clip_ends(aln) -> List[Tuple[int, int]]:
    """(position, clip length) for both ends of an alignment."""
    c = aln.cigartuples or []
    if not c:
        return []
    return [(aln.reference_start, _clipped(c)), (aln.reference_end, _clipped(c[::-1]))]


@dataclass(frozen=True)
class Piece:
    """One alignment of a read: reference interval (0-based, half-open) and
    the aligned part of the read as sequenced (forward read coordinates)."""

    contig: str
    start: int
    end: int
    reverse: bool
    qstart: int
    qend: int
    mapq: int


_CIGAR = re.compile(r"(\d+)([MIDNSHP=X])")
_QUERY_OPS = {0, 1, 7, 8}         # M I = X
_REF_OPS = {0, 2, 3, 7, 8}        # M D N = X
_OP = {c: i for i, c in enumerate("MIDNSHP=X")}


def _clipped(ops: Sequence[Tuple[int, int]]) -> int:
    """Clipped bases (hard and soft) at the start of *ops*."""
    n = 0
    for op, length in ops:
        if op not in (4, 5):
            break
        n += length
    return n


def _piece(contig: str, start: int, reverse: bool, ops: Sequence[Tuple[int, int]],
           mapq: int) -> Piece:
    lead = _clipped(ops)
    tail = _clipped(ops[::-1]) if lead < sum(n for _, n in ops) else 0
    qlen = sum(n for op, n in ops if op in _QUERY_OPS)
    rlen = sum(n for op, n in ops if op in _REF_OPS)
    # CIGARs run along the reference; a reverse-strand alignment's trailing
    # clip is the start of the read as sequenced
    q0 = tail if reverse else lead
    return Piece(contig, start, start + rlen, reverse, q0, q0 + qlen, mapq)


def read_pieces(aln) -> Tuple[Piece, List[Piece], int]:
    """The alignment itself, the read's other alignments (``SA`` tag) and the
    read length."""
    ops = aln.cigartuples or []
    own = _piece(aln.reference_name, aln.reference_start, aln.is_reverse, ops,
                 aln.mapping_quality)
    length = sum(n for op, n in ops if op in _QUERY_OPS or op in (4, 5))
    others = []
    if aln.has_tag("SA"):
        for entry in str(aln.get_tag("SA")).rstrip(";").split(";"):
            f = entry.split(",")
            if len(f) < 5:
                continue
            sa_ops = [(_OP[o], int(n)) for n, o in _CIGAR.findall(f[3])]
            others.append(_piece(f[0], int(f[1]) - 1, f[2] == "-", sa_ops, int(f[4])))
    return own, others, length


def _rejoins(own: Piece, other: Piece, right: bool, p: ReadParams,
             min_past: Optional[int] = None) -> bool:
    """*other* continues *own* on the contig past its *right* (else left)
    end, same strand: it starts within ``rejoin_max_gap`` bp of that end,
    after it or before it (a tandem duplication in the read), and runs on at
    least *min_past* (default ``rejoin_min_past``) bp past it.  A piece that
    stops at the end (a duplication in the read followed by other sequence)
    does not show what follows the end."""
    if other.contig != own.contig or other.reverse != own.reverse or other.mapq < p.min_mapq:
        return False
    if right:
        gap, past = other.start - own.end, other.end - own.end
    else:
        gap, past = own.start - other.end, own.start - other.start
    need = p.rejoin_min_past if min_past is None else min_past
    return past >= need and abs(gap) <= p.rejoin_max_gap


def clip_kind(aln, right: bool, p: ReadParams) -> str:
    """What the clipped part beyond the alignment's *right* (else left) end
    on the reference does: ``insert`` (it rejoins the contig collinearly
    within ``rejoin_max_gap`` and runs on past the end, ``_rejoins()``: an
    insertion, deletion or tandem duplication in the read relative to the
    assembly; a piece that ends less than ``min_clip`` from the read's end
    only has to reach past it), ``repeat`` (it aligns only below
    ``min_mapq``, with less than ``min_clip`` unaligned) or ``split`` (it
    aligns uniquely elsewhere, or not at all)."""
    own, others, length = read_pieces(aln)
    # the clipped part as sequenced: after the alignment, or before it on
    # the reverse strand
    after = right != own.reverse
    lo, hi = (own.qend, length) if after else (0, own.qstart)
    beyond = [o for o in others if lo <= (o.qstart + o.qend) / 2 <= hi]

    def min_past(o: Piece) -> Optional[int]:
        rest = length - o.qend if after else o.qstart
        return 1 if rest < p.min_clip else None

    if any(_rejoins(own, o, right, p, min_past(o)) for o in beyond):
        return "insert"
    if beyond and all(o.mapq < p.min_mapq for o in beyond):
        _, aligned = merge_intervals([(max(lo, o.qstart), min(hi, o.qend)) for o in beyond])
        if hi - lo - aligned < p.min_clip:
            return "repeat"
    return "split"


def joined_span(aln, p: ReadParams) -> Tuple[int, int, int]:
    """(start, end, pieces): the alignment extended over the read's other
    pieces (MAPQ >= ``min_mapq``) that continue it collinearly on the same
    contig and strand (``_rejoins()``), in read order, overlapping on the
    read by at most ``rejoin_max_overlap``: a read with an insertion,
    deletion or tandem duplication relative to the assembly, aligned in
    pieces."""
    own, others, _ = read_pieces(aln)
    same = sorted([own] + [o for o in others if o.contig == own.contig
                           and o.reverse == own.reverse and o.mapq >= p.min_mapq],
                  key=lambda x: (x.qstart, x.qend))
    i = same.index(own)

    def joint(a: Piece, b: Piece) -> bool:     # b follows a on the read
        if b.qstart < a.qend - p.rejoin_max_overlap:
            return False
        return _rejoins(b, a, True, p) if own.reverse else _rejoins(a, b, True, p)

    lo = hi = i
    while lo > 0 and joint(same[lo - 1], same[lo]):
        lo -= 1
    while hi + 1 < len(same) and joint(same[hi], same[hi + 1]):
        hi += 1
    run = same[lo:hi + 1]
    return min(x.start for x in run), max(x.end for x in run), len(run)


def _tandem_bin(seq: str, start: int, p: ReadParams) -> bool:
    """Whether most k-mers of the bin at *start* recur within ``tandem_window``."""
    k = p.tandem_k
    s, e = max(0, start - p.tandem_window), min(len(seq), start + p.tandem_bin + p.tandem_window)
    win = seq[s:e].upper()
    counts = Counter(win[i:i + k] for i in range(len(win) - k + 1))
    bs, be = start - s, min(start + p.tandem_bin, len(seq)) - s - k + 1
    kmers = [win[i:i + k] for i in range(bs, be)]
    kmers = [x for x in kmers if "N" not in x]
    if not kmers:
        return False
    return sum(counts[x] >= 2 for x in kmers) >= p.tandem_min_frac * len(kmers)


def tandem_run(seq: str, pos: int, p: ReadParams) -> Optional[Tuple[int, int]]:
    """The tandem array at *pos* (bins of ``tandem_bin`` bp), or None.

    A bin belongs to an array when at least ``tandem_min_frac`` of its
    k-mers occur again within ``tandem_window`` bp.  The run is grown from
    the bins at and next to *pos* by up to ``tandem_max_bp`` on each side and
    kept when at least ``tandem_min_bp`` long.
    """
    B = p.tandem_bin
    n_bins = (len(seq) + B - 1) // B
    here = min(pos // B, n_bins - 1)
    # the bin holding the break, else a neighbour (a break at the array edge)
    seed = next((b for b in (here, here - 1, here + 1)
                 if 0 <= b < n_bins and _tandem_bin(seq, b * B, p)), None)
    if seed is None:
        return None
    s = e = seed
    max_bins = p.tandem_max_bp // B
    while s > 0 and seed - s < max_bins and _tandem_bin(seq, (s - 1) * B, p):
        s -= 1
    while e + 1 < n_bins and e - seed < max_bins and _tandem_bin(seq, (e + 1) * B, p):
        e += 1
    start, end = s * B, min(len(seq), (e + 1) * B)
    return (start, end) if end - start >= p.tandem_min_bp else None


def clipped_ends(
    bam, contig: str, lo: int, hi: int, p: ReadParams,
    repeat: Optional[Tuple[int, int]] = None,
    bounds: Optional[Tuple[Optional[int], Optional[int]]] = None,
) -> List[Tuple[int, str, str]]:
    """Clipped read ends in [lo - pad, hi + pad]: [(pos, read name, kind)],
    sorted, with the kind from ``clip_kind()``.

    Ends inside *repeat* (a tandem array), more than ``flank`` from its
    edges, are left out; with *bounds* (either end None: open), so are
    ends outside them.
    """
    a, b = max(0, lo - p.pad), hi + p.pad
    if bounds is not None:
        if bounds[0] is not None:
            a = max(a, bounds[0])
        if bounds[1] is not None:
            b = min(b, bounds[1])
    inner = (repeat[0] + p.flank, repeat[1] - p.flank) if repeat else None
    ends: List[Tuple[int, str, str]] = []
    for r in bam.fetch(contig, a, b):
        if (r.is_secondary and not p.secondary) or r.is_unmapped or r.mapping_quality < p.min_mapq:
            continue
        for right, (pos, clip) in zip((False, True), _clip_ends(r)):
            if inner and inner[0] < pos < inner[1]:
                continue
            if a <= pos <= b and clip >= p.min_clip:
                ends.append((pos, r.query_name, clip_kind(r, right, p)))
    ends.sort()
    return ends


def _clusters(ends: Sequence[Tuple[int, str]], p: ReadParams
              ) -> List[Tuple[int, List[Tuple[int, str]]]]:
    """Ends grouped by position (consecutive ends within ``bin_bp``), most
    reads first: [(low median position, [(pos, read name), ...]), ...]."""
    groups: List[List[Tuple[int, str]]] = []
    for e in sorted(ends):
        if groups and e[0] - groups[-1][-1][0] <= p.bin_bp:
            groups[-1].append(e)
        else:
            groups.append([e])
    out = []
    for g in groups:
        pos = sorted(x[0] for x in g)[(len(g) - 1) // 2]
        out.append((pos, g))
    out.sort(key=lambda x: (-len({n for _, n in x[1]}), x[0]))
    return out


def split_clusters(
    bam, contig: str, lo: int, hi: int, p: ReadParams,
    repeat: Optional[Tuple[int, int]] = None,
    bounds: Optional[Tuple[Optional[int], Optional[int]]] = None,
) -> List[Tuple[int, List[Tuple[int, str]]]]:
    """Clusters of split read ends (``clipped_ends()`` of kind ``split``),
    largest first: [(position, [(pos, read name), ...]), ...]; position is
    the low median of the cluster."""
    ends = clipped_ends(bam, contig, lo, hi, p, repeat, bounds)
    return _clusters([(x, n) for x, n, k in ends if k == "split"], p)


def _through(bam, contig: str, lo: int, hi: int, p: ReadParams) -> List[Tuple[int, int]]:
    """For reads overlapping [lo, hi]: the positions each runs through with
    *flank* bp on both sides, as closed intervals.

    A read is its primary alignment, extended across insertions and
    deletions in the read (``joined_span()``); pieces joined that way count also when the primary
    alignment is elsewhere (the inserted repeat).  Each read counts once per
    joined span.
    """
    out = []
    seen = set()
    pad = max(0, p.rejoin_max_gap) + 1
    for r in bam.fetch(contig, max(0, lo - pad), hi + pad):
        if (r.is_secondary and not p.secondary) or r.is_unmapped or r.mapping_quality < p.min_mapq:
            continue
        start, end, n = joined_span(r, p)
        if r.is_supplementary and n < 2:
            continue
        key = (r.query_name, start, end)
        if key in seen:
            continue
        seen.add(key)
        a, b = start + p.flank, end - p.flank
        if a <= b:
            out.append((a, b))
    return out


def spanning_reads(bam, contig: str, lo: int, hi: int, p: ReadParams) -> int:
    """Reads (``_through()``) covering [lo, hi] with *flank* bp on each side."""
    return sum(1 for a, b in _through(bam, contig, lo, hi, p) if a <= lo and b >= hi)


def _fewest(spans: Sequence[Tuple[int, int]], lo: int, hi: int) -> int:
    """The fewest closed intervals *spans* over any point of [lo, hi]."""
    events: Counter = Counter()
    for a, b in spans:
        a, b = max(a, lo), min(b, hi)
        if a <= b:
            events[a] += 1
            events[b + 1] -= 1
    keys = sorted(k for k in events if k <= hi)
    if not keys or keys[0] > lo:
        return 0
    depth, least = 0, None
    for i, k in enumerate(keys):
        depth += events[k]
        nxt = keys[i + 1] if i + 1 < len(keys) else hi + 1
        if nxt > k:                     # depth holds on [k, nxt - 1]
            least = depth if least is None else min(least, depth)
    return least or 0


def tiled_reads(bam, contig: str, lo: int, hi: int, p: ReadParams) -> int:
    """The fewest reads running through any point of [lo, hi] (with *flank*
    bp on both sides of the point)."""
    return _fewest(_through(bam, contig, lo, hi, p), lo, hi)


def uncrossed_stretches(bam, contig: str, lo: int, hi: int, p: ReadParams) -> List[Tuple[int, int]]:
    """Stretches (closed) of [lo, hi] at whose points fewer than
    ``min_spanning`` reads run through (as ``tiled_reads()`` counts them)."""
    events: Counter = Counter({lo: 0})
    for a, b in _through(bam, contig, lo, hi, p):
        a, b = max(a, lo), min(b, hi)
        if a <= b:
            events[a] += 1
            events[b + 1] -= 1
    out: List[Tuple[int, int]] = []
    keys = sorted(k for k in events if k <= hi)
    depth = 0
    for k, nxt in zip(keys, keys[1:] + [hi + 1]):
        depth += events[k]
        if depth < p.min_spanning:
            if out and out[-1][1] == k - 1:
                out[-1] = (out[-1][0], nxt - 1)
            else:
                out.append((k, nxt - 1))
    return out


def _beside(
    contig_len: int, lo: int, hi: int, p: ReadParams, keep_out: Sequence[Tuple[int, int]],
) -> Tuple[List[Tuple[int, int]], bool]:
    """The sequence beside [lo, hi] that shows how reads cover the contig:
    ``cross_reach`` bp on each side, up to the nearest *keep_out* interval;
    and whether these sides are at least half that long.  A shorter side is
    given only without a longer one, and not under a tenth of it."""
    left = max([0, lo - p.cross_reach] + [min(e, lo) for s, e in keep_out if s < lo])
    right = min([contig_len, hi + p.cross_reach] + [max(s, hi) for s, e in keep_out if e > hi])
    sides = [(a, b) for a, b in ((left, lo), (hi, right)) if b - a >= p.cross_reach / 10]
    full = [(a, b) for a, b in sides if b - a >= p.cross_reach / 2]
    return full or sides, bool(full)


def stretch_chance(
    bam, contig: str, contig_len: int, s: int, e: int, lo: int, hi: int, p: ReadParams,
    gaps: Sequence[Tuple[int, int]] = (), keep_out: Sequence[Tuple[int, int]] = (),
) -> Optional[float]:
    """The chance that contiguous sequence [lo, hi] holds a stretch as long
    as [s, e] that as few reads run through any part of (at most 1).

    With n reads per bp running through l bp each, n * (e - s + l) of them
    run through some part of the stretch on average, and the stretch can
    begin at about 1 + n * (hi - lo - (e - s)) places.  Reads end at scaffold
    gaps (*gaps*) and at the contig's ends, so beside one only the reads that
    fit are expected.  n and l are measured beside [lo, hi] (``_beside()``,
    clear of *gaps* and *keep_out*) at any MAPQ, and n is scaled by the share
    of reads that place (MAPQ >= ``min_mapq``) in [lo, hi] outside the
    stretch: where many place badly, in repeats, fewer run through any point.
    Where that is under a tenth of ``cross_reach``, [lo, hi] is widened on
    both sides until it is not.  The share counts as at least half of the
    better side's, so that an array filling most of [lo, hi] does not pass
    for chance.
    Of two long sides the one that makes the stretch more likely counts, of
    two short ones the other, as in ``crossable_width()``.  None without
    either."""
    seen = sum(1 for a, b in _through(bam, contig, s, e, p) if a <= e and b >= s)
    left = max([0] + [y for x, y in gaps if y <= s]) + p.flank
    right = min([contig_len] + [x for x, y in gaps if x >= e]) - p.flank
    sides, full = _beside(contig_len, lo, hi, p, [*gaps, *keep_out])
    any_mapq = replace(p, min_mapq=0)

    def cover(q: ReadParams, *parts: Tuple[int, int]) -> int:
        return sum(max(0, min(b, y) - max(a, x)) for x, y in parts
                   for a, b in _through(bam, contig, x, y, q))

    def share(*parts: Tuple[int, int]) -> float:
        return min(1.0, cover(p, *parts) / max(1, cover(any_mapq, *parts)))

    placed = max((share(side) for side in sides), default=0.0)
    short = max(0, p.cross_reach // 10 - (s - lo + hi - e))
    around = (max(0, lo - (short + 1) // 2), s), (e, min(contig_len, hi + (short + 1) // 2))
    placed = max(share(*((x, y) for x, y in around if y > x)), placed / 2)
    chances = []
    for x, y in sides:
        starts = sum(x <= a < y for a, _ in _through(bam, contig, x, y, any_mapq))
        if not starts:
            chances.append(1.0)
            continue
        run = cover(any_mapq, (x, y)) / starts
        n = placed * starts / (y - x)
        mean = n * max(0.0, min(e + run, right) - max(s - run, left) - run)
        term = total = math.exp(-mean)
        for i in range(1, seen + 1):
            term *= mean / i
            total += term
        chances.append(min(1.0, (1 + n * max(0, hi - lo - (e - s))) * total))
    if not chances:
        return None
    return max(chances) if full else min(chances)


def _folds_back(aln, right: bool, p: ReadParams) -> bool:
    """Whether the read turns back at the alignment's *right* (else left) end
    on the reference: the next piece of the read aligns to the other strand
    of the sequence just aligned (at least half of the shorter of the two),
    from where the read turned: the unaligned read between the pieces and the
    distance between their ends on the contig differ by less than
    ``min_clip`` (an arm can stop short of the turn).  Nanopore reads often
    hold both strands of a molecule this way, so such an end says nothing
    about what follows it on the contig.  A read that goes on to other
    sequence, assembled or not, and turns back there is cut here all the
    same, and so is one that goes on through a repeat with an inverted copy
    in the sequence just aligned."""
    own, others, _ = read_pieces(aln)
    if right != own.reverse:                    # the read goes on past own.qend
        rest = [o for o in others if o.qstart + o.qend > 2 * own.qend]
        nxt = min(rest, key=lambda o: o.qstart, default=None)
        between = nxt.qstart - own.qend if nxt else 0
    else:
        rest = [o for o in others if o.qstart + o.qend < 2 * own.qstart]
        nxt = max(rest, key=lambda o: o.qend, default=None)
        between = own.qstart - nxt.qend if nxt else 0
    if nxt is None or nxt.contig != own.contig or nxt.reverse == own.reverse:
        return False
    both = min(own.end, nxt.end) - max(own.start, nxt.start)
    apart = abs(own.end - nxt.end) if right else abs(own.start - nxt.start)
    return (2 * both >= min(own.end - own.start, nxt.end - nxt.start)
            and abs(max(0, between) - apart) < p.min_clip)


def _cut(bam, contig: str, lo: int, hi: int, width: int, p: ReadParams,
         repeat: Optional[Tuple[int, int]] = None) -> List[Tuple[int, int]]:
    """For each read cut in [lo, hi], the starts of the windows of *width* bp
    it is cut in: its aligned part enters the window from one side and ends
    there, clipped by ``min_clip`` bp or more, and would cross the window (with
    *flank* bp on both sides) if the clipped sequence were aligned too.  Reads
    that end in the window without a clip are not cut, nor are those whose
    clipped part is not ``split`` (``clip_kind()``): around an insertion the
    assembly lacks, reads end inside it, and those running through may be too
    short to cross the window as well.  Reads that fold back on themselves
    (``_folds_back()``) and ends inside *repeat* (a tandem array, where reads
    of other arrays align; more than ``flank`` from its edges, as in
    ``clipped_ends()``) are left out too.  Molecules fold back anywhere, so
    ``min_split`` or more reads that turn within ``bin_bp`` of each other are
    an inverted duplication in the sample, and are cut there."""
    inner = (repeat[0] + p.flank, repeat[1] - p.flank) if repeat else None

    def split(r, right: bool, pos: int, clip: int) -> bool:
        return (clip >= p.min_clip and not (inner and inner[0] < pos < inner[1])
                and clip_kind(r, right, p) == "split")

    cuts = {}
    folds = {True: [], False: []}               # (position, read name, starts) by end
    for r in bam.fetch(contig, max(0, lo), hi + 1):
        if (r.is_secondary and not p.secondary) or r.is_unmapped or r.mapping_quality < p.min_mapq:
            continue
        ends = _clip_ends(r)
        if not ends:
            continue
        (start, left), (end, right) = ends
        for at_right, pos, clip in ((True, end, right), (False, start, left)):
            if not split(r, at_right, pos, clip):
                continue
            if at_right:
                a = max(start + p.flank, end - p.flank - width + 1)
                b = min(end, end + right - p.flank - width)
            else:
                a = max(start - width, start - left + p.flank)
                b = min(start + p.flank - 1, end - p.flank - width)
            if _folds_back(r, at_right, p):
                folds[at_right].append((pos, r.query_name, (a, b)))
            elif a <= b:
                cuts.setdefault(r.query_name, []).append((a, b + 1))
    for ends in folds.values():
        shared = {x for _, group in _clusters([e[:2] for e in ends], p)
                  if len({n for _, n in group}) >= p.min_split for x in group}
        for pos, name, (a, b) in ends:
            if (pos, name) in shared and a <= b:
                cuts.setdefault(name, []).append((a, b + 1))
    return [(a, b - 1) for iv in cuts.values() for a, b in merge_intervals(iv)[0]]


def window_reads(bam, contig: str, lo: int, hi: int, width: int, p: ReadParams,
                 repeat: Optional[Tuple[int, int]] = None) -> Optional[int]:
    """The fewest reads crossing any window of *width* bp within [lo, hi]
    (all of it, when it is shorter), with *flank* bp on both sides, among the
    windows ``cross_min_cut`` or more reads are cut in (``_cut()``; *repeat*:
    a tandem array at the break); None without such a window.

    Read cover is less even than chance, so in correct sequence too a window
    can have no read across it, more often the longer the interval; reads
    then end around it, but are not cut."""
    width = min(width, hi - lo)
    last = hi - width
    events: Counter = Counter({(lo, 0): 0})
    for i, spans in enumerate((
        [(a, b - width) for a, b in _through(bam, contig, lo, hi, p)],
        _cut(bam, contig, lo, hi, width, p, repeat),
    )):
        for a, b in spans:
            a, b = max(a, lo), min(b, last)
            if a <= b:
                events[a, i] += 1
                events[b + 1, i] -= 1
    n, least = [0, 0], None                     # reads across, reads cut
    for start, group in groupby(sorted(events), key=lambda e: e[0]):
        for e in group:
            n[e[1]] += events[e]
        if start <= last and n[1] >= p.cross_min_cut:
            least = n[0] if least is None else min(least, n[0])
    return least


def crossable_width(
    bam, contig: str, contig_len: int, lo: int, hi: int, p: ReadParams,
    keep_out: Sequence[Tuple[int, int]] = (),
) -> Optional[int]:
    """The widest window (at most hi - lo) that reads would cross everywhere
    in [lo, hi] if it were contiguous in the sample: the chance that some
    window of that width has no read is at most ``cross_max_p``.

    A read running through [a, b] crosses the windows of width w starting in
    [a, b - w].  With n such reads per bp and m of them across a window on
    average, a window has none with chance exp(-m), and gaps in the cover of
    the hi - lo - w further starts begin at n * exp(-m) per bp, so the chance
    of a gap is at most (1 + n * (hi - lo - w)) * exp(-m): the wider the
    interval, the more reads each window needs.  n and m are measured in the
    ``cross_reach`` bp on each side of [lo, hi], up to the nearest *keep_out*
    interval (scaffold gaps, other junctions), over the window starts that
    fit there.  The narrower of the two widths is taken, since the sides of a
    wrong join can differ in depth.  A side shorter than half of
    ``cross_reach`` counts only without a longer one, and then the wider
    width is taken: reads that stop at another wrong join make a short side
    look thin.  A side under a tenth of ``cross_reach`` is left out; None
    without either."""
    sides, full = _beside(contig_len, lo, hi, p, keep_out)
    if not sides:
        return None
    widths = []
    for a, b in sides:
        runs = sorted(min(y, b) - max(x, a) for x, y in _through(bam, contig, a, b, p)
                      if min(y, b) > max(x, a))
        total = list(accumulate(runs, initial=0))
        top = min(hi - lo, b - a)
        for w in [top, *range((top - 1) // 50 * 50, 0, -50), 0]:
            k = bisect_left(runs, w)            # runs[k:] are at least w long
            n, starts = len(runs) - k, b - a - w + 1
            m = (total[-1] - total[k] - n * (w - 1)) / starts
            if (1 + n / starts * (hi - lo - w)) * math.exp(-m) <= p.cross_max_p:
                break
        widths.append(w)
    return min(widths) if full else max(widths)


def crossing_count(
    bam, contig: str, span_lo: int, span_hi: int, p: ReadParams,
    repeat: Optional[Tuple[int, int]] = None, whole: bool = False,
) -> int:
    """Reads crossing [span_lo, span_hi] as ``read_evidence()`` counts them:
    the fewest through any point of it (``tiled_reads()``), or with *whole*
    those covering all of it; with *repeat* (a tandem array) they must also
    cover the whole array."""
    if whole:
        if repeat:
            span_lo, span_hi = min(span_lo, repeat[0]), max(span_hi, repeat[1])
        return spanning_reads(bam, contig, span_lo, span_hi, p)
    n = tiled_reads(bam, contig, span_lo, span_hi, p)
    if repeat:
        n = min(n, spanning_reads(bam, contig, *repeat, p))
    return n


def mapq_share(bam, contig: str, lo: int, hi: int, min_mapq: int) -> Tuple[int, Optional[float]]:
    """Primary alignments overlapping [lo, hi) and the share of them with
    MAPQ >= *min_mapq* (None without reads): how uniquely reads of this
    stretch place."""
    n = good = 0
    for r in bam.fetch(contig, max(0, lo), max(lo + 1, hi)):
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        n += 1
        good += r.mapping_quality >= min_mapq
    return n, (good / n if n else None)


@dataclass
class ReadPower:
    """What reads could show at a break if its join were real.

    ``controls`` are crossing counts (``crossing_count()`` at ``min_mapq``)
    of windows of the break's shape placed in the contig's flanks;
    ``expected`` and ``sd`` their mean and standard deviation; ``p_none``
    the chance of no crossing read at a real join (``p_no_reads()``).
    ``anchor_share`` is the MAPQ >= ``min_mapq`` share of reads just outside
    the window on each side, ``control_share`` the median over the control
    windows of the lower of their two.  ``crossing_any`` counts crossing
    reads at any MAPQ, secondary alignments included (a read with a primary
    and a secondary alignment across the window counts twice; only whether
    any cross decides a call), ``crossing_low``
    primary alignments at MAPQ >= 1 (0 where none of them crosses a window
    of a break interval that reads should cross, ``crossable_width()``).
    """

    controls: List[int]
    expected: float
    sd: float
    p_none: float
    anchor_share: Tuple[Optional[float], Optional[float]]
    control_share: Optional[float]
    crossing_any: int
    crossing_low: int

    def anchors_unique(self, min_ratio: float) -> bool:
        """Whether reads place at both anchors about as uniquely as at the
        controls (at least *min_ratio* of their share): a read crossing the
        window then anchors uniquely on both sides."""
        if self.control_share is None or any(s is None for s in self.anchor_share):
            return False
        return min(self.anchor_share) >= min_ratio * self.control_share


def p_no_reads(counts: Sequence[int], z: float = 1.645) -> Tuple[float, float, float]:
    """(mean, sd, chance of a count of 0) for a window like the *counts*.

    The counts are taken as Poisson, or negative binomial when they vary
    more than a Poisson would (method of moments), with the mean lowered to
    its one-sided lower confidence bound (*z* standard errors), so that a
    small or uneven set of control windows does not overstate how many
    reads a real join would have.  Without counts: (0, 0, 1)."""
    n = len(counts)
    if not n:
        return 0.0, 0.0, 1.0
    m = sum(counts) / n
    v = sum((c - m) ** 2 for c in counts) / (n - 1) if n > 1 else m
    low = max(0.0, m - z * (v / n) ** 0.5)
    if low <= 0:
        return m, v ** 0.5, 1.0
    if v <= m:
        return m, v ** 0.5, math.exp(-low)
    r = m * m / (v - m)
    return m, v ** 0.5, (r / (r + low)) ** r


def control_starts(
    lo: int, hi: int, contig_len: int, reach: int, keep_out: Sequence[Tuple[int, int]],
    n: int,
) -> List[int]:
    """Up to *n* start positions for windows of [lo, hi)'s width within
    *reach* bp of it on the contig, evenly spaced over the positions whose
    window overlaps none of *keep_out* (which should hold the window itself
    with its anchors), nearest first."""
    w = hi - lo
    a, b = max(0, lo - reach), min(contig_len, hi + reach) - w
    if b < a:
        return []
    # allowed starts: [a, b] minus starts whose window overlaps a keep-out
    blocked = sorted((max(a, s - w), min(b, e)) for s, e in keep_out if e > a - w and s < b + w)
    free, x = [], a
    for s, e in blocked:
        if s > x:
            free.append((x, s))
        x = max(x, e)
    if x < b:
        free.append((x, b))
    total = sum(e - s for s, e in free)
    if total <= 0:
        return []
    k = min(n, max(1, total // max(1, w)))      # windows need not overlap much
    out = []
    for i in range(k):
        t = (i + 0.5) * total / k
        for s, e in free:
            if t < e - s:
                out.append(int(s + t))
                break
            t -= e - s
    mid = (lo + hi) / 2
    return sorted(out, key=lambda s: abs(s + w / 2 - mid))


def read_power(
    bam, contig: str, contig_len: int, span_lo: int, span_hi: int, p: ReadParams,
    repeat: Optional[Tuple[int, int]] = None, whole: bool = False,
    keep_out: Sequence[Tuple[int, int]] = (), n_windows: int = 20, reach: int = 250_000,
    anchor_bp: int = 5_000, is_repeat=None,
) -> Optional[ReadPower]:
    """Crossing reads expected at a break whose join is real, from windows of
    the same shape in the contig's flanks (see ``ReadPower``).

    The window is [span_lo, span_hi] widened to *repeat*; a crossing read
    also needs ``flank`` bp beyond it, and its anchors are the *anchor_bp*
    beyond those.  Control windows lie within *reach* of it and overlap
    neither it with its anchors nor *keep_out* (scaffold gaps, other
    junctions); *is_repeat(start, end)* rejects windows holding a tandem
    array.  Each control is measured with the same statistic as the break
    (``crossing_count()``).  None when *contig* is not in the alignment.
    """
    if contig not in bam.references:
        return None
    g_lo, g_hi = span_lo, span_hi
    if repeat:
        g_lo, g_hi = min(g_lo, repeat[0]), max(g_hi, repeat[1])
    pad = p.flank + anchor_bp
    out = [(g_lo - pad, g_hi + pad)] + [(s - pad, e + pad) for s, e in keep_out]

    def anchors(lo: int, hi: int) -> Tuple[Optional[float], Optional[float]]:
        return (mapq_share(bam, contig, lo - pad, lo - p.flank, p.min_mapq)[1],
                mapq_share(bam, contig, hi + p.flank, hi + pad, p.min_mapq)[1])

    controls, shares = [], []
    for s in control_starts(g_lo, g_hi, contig_len, reach, out, 3 * n_windows):
        if len(controls) >= n_windows:
            break
        d = s - g_lo
        if s - pad < 0 or s + (g_hi - g_lo) + pad > contig_len:
            continue
        if is_repeat is not None and is_repeat(s, s + g_hi - g_lo):
            continue
        rep = (repeat[0] + d, repeat[1] + d) if repeat else None
        controls.append(crossing_count(bam, contig, span_lo + d, span_hi + d, p, rep, whole))
        a = anchors(s, s + g_hi - g_lo)
        if all(x is not None for x in a):
            shares.append(min(a))
    m, sd, p0 = p_no_reads(controls)
    shares.sort()
    low = replace(p, min_mapq=1)
    crossing_low = crossing_count(bam, contig, span_lo, span_hi, low, repeat, whole)
    if crossing_low and not whole and span_hi > span_lo:
        width = crossable_width(bam, contig, contig_len, span_lo, span_hi, p, keep_out)
        if width is not None and window_reads(
                bam, contig, span_lo, span_hi, width, low, repeat) == 0:
            crossing_low = 0
    return ReadPower(
        controls=controls, expected=m, sd=sd, p_none=p0,
        anchor_share=anchors(g_lo, g_hi),
        control_share=shares[(len(shares) - 1) // 2] if shares else None,
        # secondary alignments too: a read crossing a real join in sequence
        # another contig shares may have its primary alignment there
        crossing_any=crossing_count(bam, contig, span_lo, span_hi,
                                    replace(p, min_mapq=0, secondary=True), repeat, whole),
        crossing_low=crossing_low,
    )


def open_alignments(path: Path, reference: Optional[Path] = None):
    import pysam  # optional dependency, imported only when reads are given

    mode = "rc" if str(path).endswith(".cram") else "rb"
    kwargs = {"reference_filename": str(reference)} if reference and mode == "rc" else {}
    return pysam.AlignmentFile(str(path), mode, **kwargs)


def read_evidence(
    bam, contig: str, lo: int, hi: int, span_lo: int, span_hi: int, p: ReadParams,
    repeat: Optional[Tuple[int, int]] = None, whole: bool = False,
    bounds: Optional[Tuple[Optional[int], Optional[int]]] = None,
    edge: Optional[Tuple[int, int]] = None,
    keep_out: Sequence[Tuple[int, int]] = (),
) -> Optional[ReadEvidence]:
    """Split reads in [lo, hi] (within *bounds*); reads through [span_lo, span_hi].

    Spanning reads are the fewest through any point of [span_lo, span_hi],
    or with *whole* (a shared repeat segment) those covering all of it.
    With *repeat* (a tandem array at the break) they must also cover the
    whole array, and clipped ends inside it are not counted.  With *edge*
    (the edge of a shared segment, widened over repeat sequence outside
    it), ``edge_through`` counts the reads covering all of it.  Where
    ``min_spanning`` reads run through every point of the interval,
    ``window_reads`` says whether they also cross it (``crossable_width()``,
    which stays clear of *keep_out*).  Returns None when *contig* is not in
    the alignment file.
    """
    if contig not in bam.references:
        return None
    ev = ReadEvidence()
    ends = clipped_ends(bam, contig, lo, hi, p, repeat, bounds)
    clusters = _clusters([(x, n) for x, n, k in ends if k == "split"], p)
    if clusters:
        pos, group = clusters[0]
        ev.split_reads = len({n for _, n in group})
        ev.split_pos = pos
        ev.split_through = spanning_reads(bam, contig, pos, pos, p)
    else:
        other = _clusters([(x, n) for x, n, k in ends if k != "split"], p)
        pos, group = other[0] if other else (None, [])
    if group:
        ev.clipped_pos = pos
        # reads clipped at the same place that are not split reads
        a, b = group[0][0] - p.bin_bp, group[-1][0] + p.bin_bp
        near = [(n, k) for x, n, k in ends if k != "split" and a <= x <= b]
        inserts = {n for n, k in near if k == "insert"}
        ev.split_insert = len(inserts)
        ev.split_repeat = len({n for n, k in near if k == "repeat"} - inserts)
    if edge is not None:
        if repeat:
            edge = (min(edge[0], repeat[0]), max(edge[1], repeat[1]))
        ev.edge_through = spanning_reads(bam, contig, *edge, p)
    ev.spanning = crossing_count(bam, contig, span_lo, span_hi, p, repeat, whole)
    if not whole and span_hi > span_lo and ev.spanning >= p.min_spanning:
        ev.window_bp = crossable_width(bam, contig, bam.get_reference_length(contig),
                                       span_lo, span_hi, p, keep_out)
        if ev.window_bp is not None:
            ev.window_reads = window_reads(bam, contig, span_lo, span_hi, ev.window_bp, p,
                                           repeat)
    return ev
