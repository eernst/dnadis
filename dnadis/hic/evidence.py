"""Hi-C support for joins (points on input sequences) and between sequence ends.

**Joins.**  For a point x on a sequence and a window W, the crossing count is
the number of unique (both mates MAPQ >= the index threshold) cis pairs with
one mate on each side of x and the two at most h apart, where
h = min(W, the room the caller allows on each side of x): the distance to the
sequence ends, to the neighboring tested points, and for a misjoin junction
to the ends of its two side runs, so that the window tests this join and no
other.  Counts are on the index's fine bins (``contacts.py``).

The expected count comes from control points every ``control_step`` on the
same sequence, at least h from its ends and from every tested point and gap,
measured with the same h (median and 5th percentile).  With fewer than
``min_controls`` there, controls of every sequence are pooled (flag
``hic_genome_controls``).

A window has power when the controls' 5th percentile is at least
``min_expected`` pairs and both flanks ([x - h, x) and [x, x + h)) hold at
least ``anchor_min_ratio`` of the unique contacts the controls' flanks hold
(median of the lower flank).  A flank short of unique contacts with enough
contacts at any MAPQ is ``hic_low_mapq`` (pairs there, not placed uniquely:
near-identical homeologous or haplotype copies), otherwise
``hic_low_coverage``.  With power the window ``supports`` (n >=
``support_ratio`` x median), ``contradicts`` (n < ``contradict_ratio`` x
median and n < 5th percentile) or is ``weak``.  The point ``supports`` when
any powered window does (a join with sequence missing between its sides is
low at 100 kb but supported at 1 Mb), ``contradicts`` when every powered window
does, and is ``uninformative`` otherwise.

**Partners.**  Each flank's strongest partner end: the outer
min(``end_bp``, half the length) of another sequence, or an end of its own
sequence more than ``end_bp`` away, by observed / expected contacts on the
coarse bins, expected = coverage(flank) x coverage(end) / coverage total^2
x all trans pairs x 2 (coverage: every unique pair at the bin, cis and trans),
so that pairs between unlinked stretches score about 1 whatever their size or
mappability (raw counts would make the largest sequence every flank's
partner, and trans-only marginals are large exactly where ends belong
together).

**Ends.**  ``end_pairs()`` scores every pair of ends of sequences of at least
``min_end_seq`` the same way, with each pair's percentile among all pairs and
whether the two are each other's best partner: the table phase 3 scores
proposed joins with.

**Drops.**  ``scan_drops()`` proposes misjoin candidates where cis contacts
drop inside a sequence, as YaHS contig error correction finds them: every
fine-bin boundary at least ``drop_min_side`` from the ends of its stretch
(a sequence, or the part of it between gaps), with the smallest window
clipped to the room on each side.  A boundary drops when the window
contradicts, by the rule above (``unique`` pairs); or, where a unique flank
is below ``anchor_min_ratio`` of the controls' (sequence placed at low
MAPQ), when pairs at any MAPQ cross at fewer than ``contradict_ratio`` of
the controls' median at any MAPQ times the two flanks' coverage at any MAPQ
relative to the controls', each flank at ``drop_min_flank`` or more
(``any_mapq``).  Adjacent dropping boundaries form one drop, placed at the
lowest ratio, and the drop is kept when it holds at the largest window too
(clipped to the room; halved, down to twice the smallest, while the
controls are too few: sequences shorter than twice the window give none),
since a missing stretch of sequence or a local hole in mappability lowers
the near contacts only, and a misjoin the far ones as well (with no more
room than the smallest window, that window is the largest).
"""
from __future__ import annotations

import math
import threading
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

from dnadis.hic.contacts import ContactIndex

VERDICT_SUPPORTS = "supports"
VERDICT_CONTRADICTS = "contradicts"
VERDICT_UNINFORMATIVE = "uninformative"


@dataclass
class HicParams:
    windows: Tuple[int, ...] = (100_000, 1_000_000)
    control_step: int = 20_000
    min_controls: int = 10
    min_expected: float = 20.0
    anchor_min_ratio: float = 0.5
    support_ratio: float = 0.3
    contradict_ratio: float = 0.1
    end_bp: int = 1_000_000
    min_end_seq: int = 1_000_000
    partner_min_pairs: int = 10
    flank_bp: int = 100_000
    strong_percentile: float = 99.0
    drop_min_side: int = 100_000
    drop_min_flank: float = 0.2


@dataclass
class Point:
    """A position to test on *seq*, at most *room_left*/*room_right* bp of
    which the window may use on each side; *key* identifies it to the caller."""

    seq: str
    pos: int
    room_left: int
    room_right: int
    key: object = None


@dataclass
class WindowEvidence:
    window: int
    h: int = 0
    n: Optional[int] = None
    n_low: Optional[int] = None
    expected: Optional[float] = None
    p05: Optional[float] = None
    expected_all: Optional[float] = None       # controls' median at any MAPQ
    n_controls: int = 0
    flank_ratio: Optional[float] = None       # lower flank / controls' median
    flags: List[str] = field(default_factory=list)
    verdict: str = "untested"                  # supports | contradicts | weak | untested

    @property
    def powered(self) -> bool:
        return self.verdict in (VERDICT_SUPPORTS, VERDICT_CONTRADICTS, "weak")

    @property
    def ratio(self) -> Optional[float]:
        if self.n is None or not self.expected:
            return None
        return self.n / self.expected


@dataclass
class PointEvidence:
    point: Point
    windows: List[WindowEvidence]
    verdict: str = VERDICT_UNINFORMATIVE
    flags: List[str] = field(default_factory=list)
    left_partner: str = ""
    right_partner: str = ""

    def window(self, w: int) -> Optional[WindowEvidence]:
        return next((x for x in self.windows if x.window == w), None)


@dataclass
class Drop:
    """Cis contacts dropping inside *seq* at *pos* (over [lo, hi]); counts
    of the ``pairs`` class (``unique``, or ``any_mapq`` with the expected
    counts scaled by the flanks' coverage) at the smallest window (*h*) and
    the largest (*h_long*)."""

    seq: str
    pos: int
    lo: int
    hi: int
    pairs: str
    h: int
    n: int
    expected: float
    h_long: int
    n_long: int
    expected_long: float
    flank_ratio: float

    @property
    def ratio(self) -> float:
        return self.n / self.expected if self.expected else 0.0

    @property
    def ratio_long(self) -> float:
        return self.n_long / self.expected_long if self.expected_long else 0.0


@dataclass
class EndPair:
    a: str          # seq:L|R
    b: str
    pairs: int
    oe: float
    percentile: float
    best_a: bool    # b is a's best partner
    best_b: bool


class HicEvidence:
    def __init__(self, index: ContactIndex, params: Optional[HicParams] = None):
        self.idx = index
        self.p = params or HicParams()
        self.b = index.params.fine_bin
        self._prefix: Dict[Tuple[str, str], np.ndarray] = {}
        self._marg: Dict[Tuple[str, str], np.ndarray] = {}
        self._coarse = None
        self._trans_marg = None
        # dnadis scaffold scores chromosome groups in threads
        self._lock = threading.Lock()

    def __getstate__(self):
        d = dict(self.__dict__)
        d.pop("_lock", None)
        return d

    def __setstate__(self, d):
        self.__dict__.update(d)
        self._lock = threading.Lock()

    # ----------------------------------------------------------- fine bins
    def prefix(self, seq: str, cls: str) -> np.ndarray:
        key = (seq, cls)
        if key not in self._prefix:
            m = self.idx.cis_block(seq, cls).astype(np.int64)
            p = np.zeros((m.shape[0] + 1, m.shape[1]), dtype=np.int64)
            np.cumsum(m, axis=0, out=p[1:])
            self._prefix[key] = p
        return self._prefix[key]

    def marginal_prefix(self, seq: str, cls: str) -> np.ndarray:
        """Prefix sums of per-bin near-range contacts (each pair counted at
        both its bins)."""
        key = (seq, cls)
        if key not in self._marg:
            m = self.idx.cis_block(seq, cls).astype(np.int64)
            n, w = m.shape
            per = m.sum(axis=1)
            for d in range(1, min(w, n)):
                per[d:] += m[:n - d, d]
            p = np.zeros(n + 1, dtype=np.int64)
            np.cumsum(per, out=p[1:])
            self._marg[key] = p
        return self._marg[key]

    def crossing(self, seq: str, bx: np.ndarray, k: int, cls: str = "unique") -> np.ndarray:
        """Pairs between bins i < bx <= j with j - i <= k, at each boundary bx."""
        p = self.prefix(seq, cls)
        k = min(k, p.shape[1] - 1)
        bx = np.asarray(bx, dtype=np.int64)
        if k < 1 or not len(bx):
            return np.zeros(len(bx), dtype=np.int64)
        d = np.arange(1, k + 1)
        hi = p[bx[:, None], d[None, :]]
        lo = p[np.clip(bx[:, None] - d[None, :], 0, None), d[None, :]]
        return (hi - lo).sum(axis=1)

    def flanks(self, seq: str, bx: np.ndarray, k: int, cls: str = "unique"
               ) -> Tuple[np.ndarray, np.ndarray]:
        p = self.marginal_prefix(seq, cls)
        n = len(p) - 1
        bx = np.asarray(bx, dtype=np.int64)
        left = p[bx] - p[np.clip(bx - k, 0, n)]
        right = p[np.clip(bx + k, 0, n)] - p[bx]
        return left, right

    # ------------------------------------------------------------ controls
    def _control_bins(self, seq: str, k: int, exclude: Sequence[Tuple[int, int]]) -> np.ndarray:
        n = len(self.prefix(seq, "unique")) - 1
        step = max(1, self.p.control_step // self.b)
        c = np.arange(k, n - k + 1, step, dtype=np.int64)
        if not len(c):
            return c
        keep = np.ones(len(c), dtype=bool)
        for s, e in exclude:
            bs, be = s // self.b, -(-e // self.b)
            keep &= (c <= bs - k) | (c >= be + k)
        return c[keep]

    def _flank_bins(self, k: int) -> int:
        return max(1, min(k, self.p.flank_bp // self.b))

    def _controls(self, seq: Optional[str], k: int, exclude: Dict[str, List[Tuple[int, int]]]):
        """(unique crossing counts, all-MAPQ crossing counts, lower near-flank
        unique marginals) at the control boundaries of *seq*, or of every
        sequence (pooled) when *seq* is None."""
        seqs = [seq] if seq is not None else self.idx.names
        out_n, out_a, out_f = [], [], []
        f = self._flank_bins(k)
        for s in seqs:
            c = self._control_bins(s, k, exclude.get(s, []))
            if not len(c):
                continue
            n = self.crossing(s, c, k)
            out_n.append(n)
            out_a.append(n + self.crossing(s, c, k, "low"))
            lu, ru = self.flanks(s, c, f)
            out_f.append(np.minimum(lu, ru))
        if not out_n:
            z = np.zeros(0, dtype=np.int64)
            return z, z, z
        return np.concatenate(out_n), np.concatenate(out_a), np.concatenate(out_f)

    # -------------------------------------------------------------- points
    def evaluate(self, points: Sequence[Point],
                 gaps: Optional[Dict[str, List[Tuple[int, int]]]] = None) -> List[PointEvidence]:
        """Evidence at every point; controls keep out of every point and gap."""
        exclude: Dict[str, List[Tuple[int, int]]] = {}
        for pt in points:
            exclude.setdefault(pt.seq, []).append((pt.pos, pt.pos + 1))
        for s, gs in (gaps or {}).items():
            exclude.setdefault(s, []).extend(gs)
        cache: Dict[Tuple[Optional[str], int], Tuple[np.ndarray, ...]] = {}
        names = set(self.idx.names)
        out = []
        for pt in points:
            wins = [self._window(pt, w, names, exclude, cache) for w in self.p.windows]
            ev = PointEvidence(pt, wins)
            powered = [x for x in wins if x.powered]
            if any(x.verdict == VERDICT_SUPPORTS for x in powered):
                ev.verdict = VERDICT_SUPPORTS
            elif powered and all(x.verdict == VERDICT_CONTRADICTS for x in powered):
                ev.verdict = VERDICT_CONTRADICTS
            ev.flags = list(dict.fromkeys(f for x in wins for f in x.flags))
            if pt.seq in names:
                h = max(x.h for x in wins) or self.p.windows[0]
                ev.left_partner = self.partner(pt.seq, max(0, pt.pos - h), pt.pos)
                ev.right_partner = self.partner(pt.seq, pt.pos, pt.pos + h)
            out.append(ev)
        return out

    def _window(self, pt: Point, w: int, names, exclude, cache) -> WindowEvidence:
        we = WindowEvidence(window=w)
        if pt.seq not in names:
            we.flags.append("hic_no_sequence")
            return we
        h = max(0, min(w, pt.room_left, pt.room_right))
        k = h // self.b
        we.h = k * self.b
        if k < 2:
            we.flags.append("hic_window_small")
            return we
        bx = np.array([int(round(pt.pos / self.b))])
        we.n = int(self.crossing(pt.seq, bx, k)[0])
        we.n_low = int(self.crossing(pt.seq, bx, k, "low")[0])
        def controls(seq):
            key = (seq, k)
            if key not in cache:
                cache[key] = self._controls(seq, k, exclude)
            cn, ca, cf = cache[key]
            # controls as well anchored as a tested point must be: those in
            # sequence placed at low MAPQ would read as missing contacts
            ctrl_f = float(np.median(cf)) if len(cf) else 0.0
            ok = cf >= self.p.anchor_min_ratio * ctrl_f
            return cn[ok], ca[ok], ctrl_f

        cn, ca, ctrl_f = controls(pt.seq)
        if len(cn) < self.p.min_controls:
            # too few on the point's own sequence once filtered: pool them
            cn, ca, ctrl_f = controls(None)
            we.flags.append("hic_genome_controls")
        we.n_controls = int(len(cn))
        if len(cn) < self.p.min_controls:
            we.flags.append("hic_few_controls")
            return we
        we.expected = float(np.median(cn))
        we.p05 = float(np.percentile(cn, 5))
        we.expected_all = float(np.median(ca))
        # flanks next to the point: crossing pairs come mostly from near it
        f = self._flank_bins(k)
        lu, ru = self.flanks(pt.seq, bx, f)
        la, ra = self.flanks(pt.seq, bx, f, "low")
        low = min(int(lu[0]), int(ru[0]))
        we.flank_ratio = low / ctrl_f if ctrl_f > 0 else None
        if we.flank_ratio is None or we.flank_ratio < self.p.anchor_min_ratio:
            # a flank short of unique contacts: placed at low MAPQ, or none
            side_low = int(la[0]) if lu[0] <= ru[0] else int(ra[0])
            we.flags.append("hic_low_mapq" if low + side_low
                            >= self.p.anchor_min_ratio * ctrl_f else "hic_low_coverage")
            return we
        if we.p05 < self.p.min_expected:
            we.flags.append("hic_low_expected")
            return we
        if we.n >= self.p.support_ratio * we.expected:
            we.verdict = VERDICT_SUPPORTS
        elif we.n < self.p.contradict_ratio * we.expected and we.n < we.p05:
            if we.n + we.n_low >= self.p.support_ratio * we.expected_all:
                # pairs cross at low MAPQ: the join may be there, placed on
                # another copy of the sequence; Hi-C cannot tell
                we.flags.append("hic_low_mapq")
            else:
                we.verdict = VERDICT_CONTRADICTS
        else:
            we.verdict = "weak"
        return we

    # --------------------------------------------------------------- drops
    def _drop_controls(self, seq: str, k: int, exclude: Dict[str, List[Tuple[int, int]]],
                       cache: Dict) -> Optional[Tuple[float, ...]]:
        """(unique median, unique 5th percentile, any-MAPQ median, any-MAPQ
        5th percentile, lower unique flank median, lower any-MAPQ flank
        median) of the control boundaries at *k* bins, as ``_window`` takes
        them (anchor-filtered, pooled from every sequence when the
        sequence's own are too few), or None."""
        f = self._flank_bins(k)

        def stats(s: Optional[str]):
            key = ("drop", s, k)
            if key in cache:
                return cache[key]
            cn, ca, cf = self._controls(s, k, exclude)
            ctrl_f = float(np.median(cf)) if len(cf) else 0.0
            ok = cf >= self.p.anchor_min_ratio * ctrl_f
            out = None
            if ok.sum() >= self.p.min_controls:
                flanks_any = []
                for q in ([s] if s is not None else self.idx.names):
                    c = self._control_bins(q, k, exclude.get(q, []))
                    if len(c):
                        lu, ru = self.flanks(q, c, f)
                        la, ra = self.flanks(q, c, f, "low")
                        flanks_any.append(np.minimum(lu + la, ru + ra))
                fa = float(np.median(np.concatenate(flanks_any))) if flanks_any else 0.0
                out = (float(np.median(cn[ok])), float(np.percentile(cn[ok], 5)),
                       float(np.median(ca[ok])), float(np.percentile(ca[ok], 5)), ctrl_f, fa)
            cache[key] = out
            return out

        return stats(seq) or stats(None)

    def _drop_test(self, seq: str, bx: np.ndarray, k: int, exclude, cache):
        """Per boundary (class: 0 none, 1 unique, 2 any MAPQ; count;
        expected; flank ratio) at *k* bins."""
        z = np.zeros(len(bx))
        ctrl = self._drop_controls(seq, k, exclude, cache)
        if ctrl is None:
            return z.astype(int), z, z, z
        med, p05, med_all, p05_all, ctrl_f, ctrl_fa = ctrl
        p = self.p
        n = self.crossing(seq, bx, k)
        nl = self.crossing(seq, bx, k, "low")
        f = self._flank_bins(k)
        lu, ru = self.flanks(seq, bx, f)
        la, ra = self.flanks(seq, bx, f, "low")
        low = np.minimum(lu, ru)
        informative = low >= p.anchor_min_ratio * ctrl_f if ctrl_f > 0 else z.astype(bool)
        unique = (informative & (p05 >= p.min_expected) & (n < p.contradict_ratio * med)
                  & (n < p05) & (n + nl < p.support_ratio * med_all))
        if ctrl_fa > 0:
            fl = np.minimum(1.0, (lu + la) / ctrl_fa)
            fr = np.minimum(1.0, (ru + ra) / ctrl_fa)
        else:
            fl = fr = z
        scale = fl * fr
        any_mapq = (~informative & (fl >= p.drop_min_flank) & (fr >= p.drop_min_flank)
                    & (p05_all * scale >= p.min_expected)
                    & (n + nl < p.contradict_ratio * med_all * scale))
        cls = np.where(unique, 1, np.where(any_mapq, 2, 0))
        count = np.where(cls == 1, n, n + nl)
        expected = np.where(cls == 1, med, med_all * scale)
        ratio = np.where(cls == 1, low / ctrl_f if ctrl_f > 0 else 0.0, np.minimum(fl, fr))
        return cls, count, expected, ratio

    def scan_drops(self, seq: str, gaps: Sequence[Tuple[int, int]] = (), edge_tol: int = 0,
                   exclude: Optional[Dict[str, List[Tuple[int, int]]]] = None,
                   cache: Optional[Dict] = None) -> List[Drop]:
        """Drops of cis contacts inside *seq* (see the module docstring).
        *gaps* (sequence gaps and joins) bound the stretches scanned; no
        boundary within *edge_tol* of one is scanned.  *exclude* keeps
        controls out of gaps (sequence -> intervals); *cache* is shared
        across the sequences of one assembly."""
        if seq not in self.idx.names:
            return []
        cache = {} if cache is None else cache
        exclude = exclude or {}
        b = self.b
        length = self.idx.lengths[self.idx.seq_index(seq)]
        n_bins = len(self.prefix(seq, "unique")) - 1
        bx = np.arange(1, n_bins, dtype=np.int64)
        pos = bx * b
        start = np.zeros(len(pos), dtype=np.int64)       # stretch bounds
        end = np.full(len(pos), length, dtype=np.int64)
        near_gap = np.zeros(len(pos), dtype=bool)
        for s, e in gaps:
            start = np.where(pos >= e, np.maximum(start, e), start)
            end = np.where(pos <= s, np.minimum(end, s), end)
            near_gap |= (pos > s - edge_tol) & (pos < e + edge_tol)
        left, right = pos - start, end - pos
        side = self.p.drop_min_side
        ok = (left >= side) & (right >= side) & ~near_gap
        w0, w1 = self.p.windows[0], self.p.windows[-1]
        k0 = np.minimum(w0, np.minimum(left, right)) // b
        ok &= k0 >= 2
        cls = np.zeros(len(pos), dtype=int)
        count = np.zeros(len(pos))
        expected = np.zeros(len(pos))
        flank = np.zeros(len(pos))
        for k in np.unique(k0[ok]):
            sel = np.nonzero(ok & (k0 == k))[0]
            c, n, e, f = self._drop_test(seq, bx[sel], int(k), exclude, cache)
            cls[sel], count[sel], expected[sel], flank[sel] = c, n, e, f
        hits = np.nonzero(cls > 0)[0]
        groups: List[List[int]] = []
        for i in hits:
            # adjacent boundaries (one bin apart at most) of one stretch
            if groups and i - groups[-1][-1] <= 2 and start[i] == start[groups[-1][-1]]:
                groups[-1].append(int(i))
            else:
                groups.append([int(i)])
        out: List[Drop] = []
        for g in groups:
            mid = (g[0] + g[-1]) / 2
            i = min(g, key=lambda j: (count[j] / expected[j] if expected[j] else 0.0,
                                      abs(j - mid), j))
            # the largest window with enough controls, halved down to about
            # twice the smallest (none: not told from a local drop)
            k_long, e_long = int(min(w1, left[i], right[i]) // b), None
            while k_long >= k0[i]:
                e_long = self._expected_long(seq, int(bx[i]), k_long, int(cls[i]), exclude,
                                             cache)
                if e_long is not None or k_long < 4 * k0[i]:
                    break
                k_long //= 2
            if e_long is None:
                continue
            n_long = int(self.crossing(seq, bx[i:i + 1], k_long)[0])
            if cls[i] == 2:
                n_long += int(self.crossing(seq, bx[i:i + 1], k_long, "low")[0])
            if n_long >= self.p.contradict_ratio * e_long:
                continue
            out.append(Drop(seq, int(pos[i]), int(pos[g[0]]), int(pos[g[-1]]),
                            "unique" if cls[i] == 1 else "any_mapq", int(k0[i]) * b,
                            int(count[i]), float(expected[i]), k_long * b, n_long,
                            float(e_long), float(flank[i])))
        return out

    def _expected_long(self, seq: str, x: int, k: int, cls: int, exclude, cache
                       ) -> Optional[float]:
        """Expected crossing pairs at boundary *x* at *k* bins: the controls'
        median of the class, for ``any_mapq`` times the flanks' coverage."""
        ctrl = self._drop_controls(seq, k, exclude, cache)
        if ctrl is None:
            return None
        med, _, med_all, _, _, ctrl_fa = ctrl
        if cls == 1:
            return med
        if ctrl_fa <= 0:
            return None
        f = self._flank_bins(k)
        bx = np.array([x], dtype=np.int64)
        lu, ru = self.flanks(seq, bx, f)
        la, ra = self.flanks(seq, bx, f, "low")
        scale = min(1.0, float(lu[0] + la[0]) / ctrl_fa) * min(1.0, float(ru[0] + ra[0]) / ctrl_fa)
        return med_all * scale

    # ---------------------------------------------------------- coarse bins
    def coarse(self):
        """Symmetric sparse coarse matrix (CSR) of unique pairs, and the
        per-bin expected-contact factor: coverage x sqrt(2 x trans pairs) /
        coverage total, so that expected(a, b) = factor(a) x factor(b)."""
        with self._lock:
            if self._coarse is None:
                self._build_coarse()
        return self._coarse, self._trans_marg

    def _build_coarse(self) -> None:
        from scipy import sparse

        g = self.idx.n_coarse
        k, c = self.idx.coarse_keys["unique"], self.idx.coarse_counts["unique"]
        i, j = k // g, k % g
        off = i != j
        rows = np.concatenate([i, j[off]])
        cols = np.concatenate([j, i[off]])
        vals = np.concatenate([c, c[off]]).astype(np.float64)
        m = sparse.csr_matrix((vals, (rows, cols)), shape=(g, g))
        seq_of = np.repeat(np.arange(len(self.idx.names)), np.diff(self.idx.coarse_offsets))
        cov = np.asarray(m.sum(axis=1)).ravel()
        trans2 = float(vals[seq_of[rows] != seq_of[cols]].sum())     # both orders
        total = float(cov.sum())
        factor = cov * (math.sqrt(trans2) / total) if total > 0 else cov * 0
        self._trans_marg, self._seq_of = factor, seq_of
        self._coarse = m          # last: the others are set once it is

    def _coarse_range(self, seq: str, start: int, end: int) -> Tuple[int, int]:
        i = self.idx.seq_index(seq)
        cb = self.idx.params.coarse_bin
        o = int(self.idx.coarse_offsets[i])
        n = int(self.idx.coarse_offsets[i + 1]) - o
        a = min(n - 1, max(0, start // cb))
        b = min(n, max(a + 1, -(-end // cb)))
        return o + a, o + b

    def ends(self, min_len: Optional[int] = None) -> List[Tuple[str, str, int, int]]:
        """(label seq:L|R, seq, global bin start, end) of every sequence end of
        sequences of at least *min_len*."""
        cb = self.idx.params.coarse_bin
        out = []
        for s, ln in zip(self.idx.names, self.idx.lengths):
            if min_len is not None and ln < min_len:
                continue
            e = min(self.p.end_bp, ln // 2)
            if e < cb:
                continue
            out.append((f"{s}:L", s, *self._coarse_range(s, 0, e)))
            out.append((f"{s}:R", s, *self._coarse_range(s, ln - e, ln)))
        return out

    def partner(self, seq: str, start: int, end: int) -> str:
        """Strongest partner end of [start, end) on *seq*: ``seq:L|R:pairs:oe``."""
        m, tm = self.coarse()
        a, b = self._coarse_range(seq, start, end)
        row = np.asarray(m[a:b].sum(axis=0)).ravel()
        flank_tm = float(tm[a:b].sum())
        if flank_tm <= 0:
            return ""
        best = None
        for label, s, ea, eb in self.ends(self.p.min_end_seq):
            if s == seq:
                # own ends only when farther than end_bp from the flank
                if ea < b + self.p.end_bp // self.idx.params.coarse_bin and eb > a - (
                        self.p.end_bp // self.idx.params.coarse_bin):
                    continue
            obs = float(row[ea:eb].sum())
            if obs < self.p.partner_min_pairs:
                continue
            exp = flank_tm * float(tm[ea:eb].sum())
            if exp <= 0:
                continue
            oe = obs / exp
            if best is None or oe > best[2]:
                best = (label, int(obs), oe)
        return f"{best[0]}:{best[1]}:{best[2]:.2f}" if best else ""

    def end_pairs(self) -> List[EndPair]:
        """Every pair of ends of different sequences of at least
        ``min_end_seq``, by observed / expected unique pairs."""
        from scipy import sparse

        m, tm = self.coarse()
        ends = self.ends(self.p.min_end_seq)
        if len(ends) < 4:
            return []
        g = self.idx.n_coarse
        rows, cols = [], []
        for e, (_, _, a, b) in enumerate(ends):
            rows.extend(range(a, b))
            cols.extend([e] * (b - a))
        ind = sparse.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(g, len(ends)))
        obs = np.asarray((ind.T @ m @ ind).todense())
        etm = np.asarray(ind.T @ tm).ravel()
        exp = np.outer(etm, etm)
        with np.errstate(divide="ignore", invalid="ignore"):
            oe = np.where(exp > 0, obs / exp, 0.0)
        seqs = [s for _, s, _, _ in ends]
        n = len(ends)
        valid = np.array([[seqs[i] != seqs[j] for j in range(n)] for i in range(n)])
        oe_masked = np.where(valid, oe, -np.inf)
        best = oe_masked.argmax(axis=1)
        iu = [(i, j) for i in range(n) for j in range(i + 1, n) if valid[i, j]]
        vals = np.array([oe[i, j] for i, j in iu])
        order = np.sort(vals)
        out = []
        for (i, j), v in zip(iu, vals):
            pct = 100.0 * np.searchsorted(order, v, side="right") / len(order)
            out.append(EndPair(ends[i][0], ends[j][0], int(obs[i, j]), float(v), float(pct),
                               bool(best[i] == j), bool(best[j] == i)))
        out.sort(key=lambda e: -e.oe)
        return out


def end_pair_strength(e: EndPair, p: HicParams) -> str:
    """``strong`` (percentile >= ``strong_percentile`` and mutual best),
    ``best`` (one end's best partner), else empty."""
    if e.percentile >= p.strong_percentile and e.best_a and e.best_b:
        return "strong"
    if e.best_a or e.best_b:
        return "best"
    return ""


def fmt_ratio(v: Optional[float]) -> str:
    return "" if v is None or (isinstance(v, float) and math.isnan(v)) else f"{v:.3f}"
