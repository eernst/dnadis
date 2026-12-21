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
  the sequence is contiguous there in the sample.  For a repeat break the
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
from collections import Counter
from dataclasses import dataclass, replace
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


def tiled_reads(bam, contig: str, lo: int, hi: int, p: ReadParams) -> int:
    """The fewest reads running through any point of [lo, hi] (with *flank*
    bp on both sides of the point)."""
    events: Counter = Counter()
    for a, b in _through(bam, contig, lo, hi, p):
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
    primary alignments at MAPQ >= 1.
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
    return ReadPower(
        controls=controls, expected=m, sd=sd, p_none=p0,
        anchor_share=anchors(g_lo, g_hi),
        control_share=shares[(len(shares) - 1) // 2] if shares else None,
        # secondary alignments too: a read crossing a real join in sequence
        # another contig shares may have its primary alignment there
        crossing_any=crossing_count(bam, contig, span_lo, span_hi,
                                    replace(p, min_mapq=0, secondary=True), repeat, whole),
        crossing_low=crossing_count(bam, contig, span_lo, span_hi,
                                    replace(p, min_mapq=1), repeat, whole),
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
) -> Optional[ReadEvidence]:
    """Split reads in [lo, hi] (within *bounds*); reads through [span_lo, span_hi].

    Spanning reads are the fewest through any point of [span_lo, span_hi],
    or with *whole* (a shared repeat segment) those covering all of it.
    With *repeat* (a tandem array at the break) they must also cover the
    whole array, and clipped ends inside it are not counted.  With *edge*
    (the edge of a shared segment, widened over repeat sequence outside
    it), ``edge_through`` counts the reads covering all of it.  Returns
    None when *contig* is not in the alignment file.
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
    return ev
