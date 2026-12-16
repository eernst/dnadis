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
