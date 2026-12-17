"""Hi-C scores for joins a scaffolder proposes (phase 3 of ``docs/hic_evidence.md``).

A join puts two sequence stretches side by side: the facing ends of two
components (each the outer min(``end_bp``, half the length) of its sequence),
or a gap flank of an anchor and the facing end of a fragment placed into the
gap.  Stretches are whole coarse bins (``HicEvidence.coarse()``).

**Accept, at matched size.**  Contacts between adjacent stretches fall off
as about 1 / their size, so stretches are compared like for like: both are
clipped to the smaller (in coarse bins, keeping the bins at the join), and
the observed / expected unique pairs between them (expected from coverage,
so that unlinked stretches score about 1) are ranked among every pair of
ends of that size of different sequences of at least ``min_end_seq``: the
background (one per size), in which ends that belong together are the top
percent or so.  Each stretch's rival is its best partner among the ends of
that size of the other sequences of at least ``rival_min_seq`` (any that a
join can be scored on: a short fragment is often the true neighbor) and of
the other sequence of the join (its far end: the other orientation), its own
sequence and the other stretch left out, with at least
``partner_min_pairs`` pairs.  An end of a sequence too short for ends of
that size is scored at its own size and brought to the join's by the
controls' ratio of adjacent obs/exp at the two sizes (``size_factor()``).

**Veto, from missing contacts.**  A real join of stretches of these sizes
has about as many pairs as two adjacent stretches of the same sizes inside a
sequence, scaled by coverage: the controls (``power()``), taken every
stretch length along every sequence, away from input gaps, with both
stretches at least ``control_anchor_ratio`` and at most ``coverage_cap``
times the median coverage.  Coverage factors are capped per bin at
``coverage_cap`` times the median bin's, for the controls and the join: a
collapsed repeat (a satellite, knob or rDNA array assembled as one copy) has
coverage scaled by its copy number, but its pairs with the neighbor are not,
so an uncapped factor would expect far more pairs than any join has.  Since
sequence may be missing at a join (contacts fall off with distance, so a
join across a few Mb keeps a fraction of them), the join is vetoed only when
its pairs are fewer than ``absent_ratio`` of the controls': as for reads at a
misjoin (``misjoin.reads.p_no_reads()``), the controls' counts at the join's
coverage, times ``absent_ratio``, are taken as Poisson, or negative binomial
when they vary more, with the mean lowered to its one-sided lower bound, and
the join is vetoed when its count is at or below the ``max_p`` tail.  When
that lowered mean is under ``min_expected`` pairs (low coverage: repeats,
low-MAPQ sequence) the join cannot be tested.

* ``reference`` with reason ``hic_orientation``: a stretch's rival is the far
  end of the other component of the join (not of a gap flank's anchor) and
  scores above the join, at ``veto_percentile`` or above (a weaker one is
  noise between unlinked stretches, which must not shield them from a
  veto), so Hi-C
  favors the other orientation of that component (or cannot tell the two
  apart).  Never accepted, never vetoed for this: the reference orientation
  stands, without a Hi-C label (the scaffolder does not reorient).
* ``accept``: percentile >= ``accept_percentile`` and, for both stretches, the
  join scores at least 1 / ``best_within`` of the rival.
* ``veto`` with reason ``hic_absent``: not accepted, and fewer pairs than a
  real join would have, with power (above).
* ``veto`` with reason ``hic_other_partner``: not accepted, the power test
  can test the join (``rival_needs_power``), and a stretch's rival is strong
  (percentile >= ``veto_percentile``) and scores at least
  ``rival_veto_ratio`` times the join, both at the join's matched size: a
  misplaced component next to its true neighbor's neighbor still has many
  pairs, too many for the power veto, but fewer than its true neighbor.
  Which component either veto leaves out is the scaffolder's choice
  (``scaffold_joins.choose_out()``), from the stretches ``pulled`` by a
  strong rival (percentile >= ``veto_percentile``, above the join).
* ``reference``: otherwise (Hi-C neither confirms nor refutes the join);
  reason ``hic_low_power`` when the veto test had no power.
* ``uninformative``: a stretch shorter than one coarse bin (a sequence
  shorter than ``2 x coarse_bin``), no coverage, or no background.
"""
from __future__ import annotations

import math
import threading
from dataclasses import dataclass
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

import numpy as np

from dnadis.hic.evidence import HicEvidence

ACCEPT = "accept"
VETO = "veto"
REFERENCE = "reference"
UNINFORMATIVE = "uninformative"
REASON_ABSENT = "hic_absent"
REASON_LOW_POWER = "hic_low_power"
REASON_OTHER_PARTNER = "hic_other_partner"

# why a vetoed join leaves a component out, for log lines
VETO_WHY = {
    "curator_break": "it would rejoin a curator break",
    REASON_ABSENT: "Hi-C has far fewer pairs across the join than adjacent sequence has",
    REASON_OTHER_PARTNER: "Hi-C links its end to another sequence end several times more",
}


def veto_why(reason: str) -> str:
    return VETO_WHY.get(reason, f"Hi-C vetoes the join ({reason})")


@dataclass
class JoinParams:
    accept_percentile: float = 99.0
    best_within: float = 2.0
    # rivals: ends of sequences of at least this length (None: two coarse
    # bins, every sequence a join can be scored on), plus always the far end
    # of the other sequence of the join (its other orientation)
    rival_min_seq: Optional[int] = None
    # a rival at this percentile or above, scoring above the join, "pulls"
    # its stretch (which component a veto leaves out)
    veto_percentile: float = 95.0
    # rival veto: a strong rival (as above) scoring at least this many times
    # the join at the join's matched size; only for a join the power test
    # can test (``rival_needs_power``), so a stretch with too few unique
    # pairs to score anything is not vetoed for scoring low against a rival
    rival_veto_ratio: float = 3.0
    rival_needs_power: bool = True
    # power veto: a join keeping at most ``absent_ratio`` of an adjacent
    # join's pairs (missing sequence of ~5 Mb between 1 Mb stretches, or
    # ~1.5 Mb between 200 kb ones, keeps about 0.1) with chance at most
    # ``max_p``; it runs only when that share is expected to be at least
    # ``min_expected`` pairs
    absent_ratio: float = 0.1
    max_p: float = 0.001
    min_expected: float = 10.0
    z: float = 1.645
    min_controls: int = 20
    control_anchor_ratio: float = 0.5
    coverage_cap: float = 2.0
    # an input gap is locked (no fragment goes in) only when the pairs
    # crossing it reach this share of the controls' median: with contacts
    # decaying as ~1/distance, a gap missing 50 kb keeps ~0.5 of them over a
    # 100 kb window, enough for "supports" (0.3) but not for a complete join
    gap_lock_ratio: float = 0.8


@dataclass(frozen=True)
class Stretch:
    """[start, end) of *seq*, facing a join at its start (``facing`` "L")
    or end ("R"); *label* names it in tables."""

    seq: str
    start: int
    end: int
    label: str
    facing: str = "L"


@dataclass
class Rival:
    """A stretch's best partner elsewhere: *oe* and *percentile* at the
    rival end's own size (fewer bins than the join's for a short sequence),
    *rel* its obs/exp, brought to the join's size, over the join's (None:
    ``oe`` over the join's)."""

    label: str
    pairs: int
    oe: float
    percentile: float
    rel: Optional[float] = None

    def text(self) -> str:
        return f"{self.label}:{self.pairs}:{self.oe:.2f}"

    def ratio(self, oe: Optional[float]) -> float:
        """How much more the rival scores than a join of obs/exp *oe*."""
        if self.rel is not None:
            return self.rel
        if not oe:
            return math.inf if self.oe > 0 else 0.0
        return self.oe / oe


@dataclass
class Power:
    """What a real join of these stretches would show (``JoinScorer.power()``):
    the pairs observed between the whole stretches, the controls' mean at
    the join's coverage (an adjacent join's pairs), its one-sided lower
    bound, and the chance of at most the observed pairs at a join keeping
    ``absent_ratio`` of them."""

    observed: int
    expected: float
    low: float
    p: float
    n_controls: int

    def testable(self, p: "JoinParams") -> bool:
        return (self.n_controls >= p.min_controls
                and self.low * p.absent_ratio >= p.min_expected)


@dataclass
class JoinScore:
    left: str
    right: str
    verdict: str
    pairs: Optional[int] = None
    oe: Optional[float] = None
    percentile: Optional[float] = None
    left_rival: Optional[Rival] = None
    right_rival: Optional[Rival] = None
    reason: str = ""
    # which stretch has a strong rival (left, right): the end linked elsewhere
    pulled: Tuple[bool, bool] = (False, False)
    bins: Optional[int] = None              # matched size, in coarse bins
    power: Optional[Power] = None


def p_at_most(observed: float, counts: np.ndarray, z: float) -> Tuple[float, float, float]:
    """(mean, lower bound, chance of at most *observed*) for a count like
    *counts*: Poisson, or negative binomial when they vary more (method of
    moments), at the mean lowered by *z* standard errors (as
    ``misjoin.reads.p_no_reads()``)."""
    from scipy import stats

    n = len(counts)
    if not n:
        return 0.0, 0.0, 1.0
    m = float(np.mean(counts))
    v = float(np.var(counts, ddof=1)) if n > 1 else m
    low = max(0.0, m - z * math.sqrt(v / n))
    if low <= 0:
        return m, low, 1.0
    if v <= m:
        return m, low, float(stats.poisson.cdf(observed, low))
    r = m * m / (v - m)
    return m, low, float(stats.nbinom.cdf(observed, r, r / (r + low)))


class JoinScorer:
    def __init__(self, ev: HicEvidence, params: Optional[JoinParams] = None):
        self.ev = ev
        self.p = params or JoinParams()
        self.cb = ev.idx.params.coarse_bin
        self._lengths = dict(zip(ev.idx.names, ev.idx.lengths))
        self._bg: Dict[int, np.ndarray] = {}
        self._ends: Dict[Tuple[int, int], List[Tuple[str, str, int, int]]] = {}
        self._rows: Dict[Tuple[int, int], Tuple[np.ndarray, float]] = {}
        self._ctrl: Dict[Tuple[int, int], np.ndarray] = {}
        self._diag: List[np.ndarray] = []
        self._gap_bin: Optional[np.ndarray] = None
        self._cap: Optional[np.ndarray] = None
        self._sf: Dict[Tuple[int, int], float] = {}
        # scaffold groups are scored in threads: caches are filled under it
        self._lock = threading.RLock()

    def __getstate__(self):
        d = dict(self.__dict__)
        d.pop("_lock", None)
        return d

    def __setstate__(self, d):
        self.__dict__.update(d)
        self._lock = threading.RLock()

    # ------------------------------------------------------------ stretches
    def length(self, seq: str) -> Optional[int]:
        return self._lengths.get(seq)

    def end(self, seq: str, side: str) -> Optional[Stretch]:
        """The outer min(``end_bp``, half the length) of *seq* at side L or R;
        None for a sequence not in the index or shorter than two coarse bins."""
        ln = self._lengths.get(seq)
        if ln is None or ln < 2 * self.cb:
            return None
        e = min(self.ev.p.end_bp, ln // 2)
        if side == "L":
            return Stretch(seq, 0, e, f"{seq}:L", "L")
        return Stretch(seq, ln - e, ln, f"{seq}:R", "R")

    def flank(self, seq: str, pos: int, side: str, limit: int) -> Optional[Stretch]:
        """Up to ``end_bp`` of *seq* left (side L: [max(limit, pos - end_bp),
        pos)) or right (R: [pos, min(limit, pos + end_bp))) of *pos*, e.g.
        a gap flank up to the next gap; None when shorter than a coarse bin."""
        if seq not in self._lengths:
            return None
        if side == "L":
            a, b = max(limit, pos - self.ev.p.end_bp), pos
        else:
            a, b = pos, min(limit, pos + self.ev.p.end_bp)
        if b - a < self.cb:
            return None
        return Stretch(seq, a, b, f"{seq}:{a + 1}-{b}", "R" if side == "L" else "L")

    def is_end(self, s: Stretch) -> bool:
        """Whether *s* is the end of its sequence that it faces (a component
        end, not a gap flank: a flank reaching the sequence's start faces
        the gap, away from that end)."""
        if s.facing == "L":
            return s.start == 0
        return s.end == self._lengths.get(s.seq)

    def bins(self, s: Stretch) -> Tuple[int, int]:
        """Global coarse bin range [a, b) of *s*."""
        return self.ev._coarse_range(s.seq, s.start, s.end)

    def clip(self, s: Stretch, k: int) -> Tuple[int, int]:
        """The *k* bins of *s* at the join."""
        a, b = self.bins(s)
        if b - a <= k:
            return a, b
        return (a, a + k) if s.facing == "L" else (b - k, b)

    def set_gaps(self, gaps: Dict[str, Sequence[Tuple[int, int]]]) -> None:
        """Input gaps (sequence -> [(start, end)]): no control pair spans one."""
        g = self.ev.idx.n_coarse
        mask = np.zeros(g, dtype=bool)
        for seq, gs in (gaps or {}).items():
            if seq not in self._lengths:
                continue
            for s, e in gs:
                a, b = self.ev._coarse_range(seq, s, max(s + 1, e))
                mask[a:b] = True
        with self._lock:
            self._gap_bin = mask
            self._ctrl.clear()
            self._sf.clear()

    # -------------------------------------------------------------- matrix
    def _row(self, a: int, b: int) -> Tuple[np.ndarray, float]:
        key = (a, b)
        if key not in self._rows:
            m, tm = self.ev.coarse()
            self._rows[key] = (np.asarray(m[a:b].sum(axis=0)).ravel(), float(tm[a:b].sum()))
        return self._rows[key]

    def _pair(self, x: Tuple[int, int], y: Tuple[int, int]) -> Tuple[int, Optional[float]]:
        row, fx = self._row(*x)
        _, fy = self._row(*y)
        obs = float(row[y[0]:y[1]].sum())
        exp = fx * fy
        return int(obs), (obs / exp if exp > 0 else None)

    def oe(self, x: Stretch, y: Stretch) -> Tuple[int, Optional[float]]:
        """Pairs and obs/exp between the whole stretches."""
        return self._pair(self.bins(x), self.bins(y))

    # ------------------------------------------------------- backgrounds
    def _seq_ends(self, s: str, k: int) -> List[Tuple[str, str, int, int]]:
        o, n = self.ev._coarse_range(s, 0, self._lengths[s])
        n -= o
        e = min(k, n // 2)
        if e < 1:
            return []
        return [(f"{s}:L", s, o, o + e), (f"{s}:R", s, o + n - e, o + n)]

    def ends(self, k: int, min_seq: Optional[int] = None) -> List[Tuple[str, str, int, int]]:
        """(label, seq, bin start, end) of the ends of *k* bins (or half the
        sequence) of every sequence of at least *min_seq* (default
        ``min_end_seq``)."""
        ms = self.ev.p.min_end_seq if min_seq is None else min_seq
        with self._lock:
            if (k, ms) not in self._ends:
                self._ends[(k, ms)] = [e for s, ln in zip(self.ev.idx.names, self.ev.idx.lengths)
                                       if ln >= ms for e in self._seq_ends(s, k)]
            return self._ends[(k, ms)]

    def background(self, k: int) -> np.ndarray:
        """Sorted obs/exp of every pair of ends of *k* bins of different
        sequences (ends of sequences too short for *k*-bin ends left out,
        unless that leaves fewer than four)."""
        with self._lock:
            return self._background(k)

    def _background(self, k: int) -> np.ndarray:
        if k not in self._bg:
            from scipy import sparse

            m, tm = self.ev.coarse()
            ends = self.ends(k)
            full = [e for e in ends if e[3] - e[2] == k]
            if len(full) >= 4:
                ends = full
            vals = np.zeros(0)
            if len(ends) >= 4:
                g = self.ev.idx.n_coarse
                rows, cols = [], []
                for e, (_, _, a, b) in enumerate(ends):
                    rows.extend(range(a, b))
                    cols.extend([e] * (b - a))
                ind = sparse.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(g, len(ends)))
                obs = np.asarray((ind.T @ m @ ind).todense())
                etm = np.asarray(ind.T @ tm).ravel()
                exp = np.outer(etm, etm)
                seqs = np.array([s for _, s, _, _ in ends])
                iu = np.triu_indices(len(ends), 1)
                ok = seqs[iu[0]] != seqs[iu[1]]
                with np.errstate(divide="ignore", invalid="ignore"):
                    oe = np.where(exp > 0, obs / exp, 0.0)
                vals = oe[iu][ok]
            self._bg[k] = np.sort(vals)
        return self._bg[k]

    def percentile(self, oe: float, k: Optional[int] = None) -> Optional[float]:
        bg = self.background(k if k is not None else max(1, self.ev.p.end_bp // self.cb))
        if not len(bg):
            return None
        return 100.0 * float(np.searchsorted(bg, oe, side="right")) / len(bg)

    def size_factor(self, e: int, k: int) -> float:
        """Obs/exp of adjacent stretches of *e* bins over that of *k* bins:
        the medians of the controls (``control_ratios()``); 1 without
        controls."""
        if e == k:
            return 1.0
        with self._lock:
            if (e, k) not in self._sf:
                ce, ck = self.control_ratios(e, e), self.control_ratios(k, k)
                f = 1.0
                if len(ce) and len(ck):
                    me, mk = float(np.median(ce)), float(np.median(ck))
                    f = me / mk if me > 0 and mk > 0 else 1.0
                self._sf[(e, k)] = f
            return self._sf[(e, k)]

    def rival(self, x: Stretch, y: Stretch, k: int, oe: float) -> Optional[Rival]:
        """Best partner of *x* (clipped to *k* bins at the join with *y*,
        obs/exp *oe*) among ends of other sequences of at least
        ``rival_min_seq`` and the ends of *y*'s sequence, leaving out *x*'s
        sequence and ends overlapping *y*'s clipped bins.  An end of a
        sequence too short for *k* bins (e < k) is compared at its own size:
        with *x* clipped to e bins, ranked among ends of e bins, and its
        obs/exp divided by ``size_factor(e, k)`` (adjacent stretches score
        higher the smaller they are) before it is set against *oe*.  The
        best is the one scoring most above the join."""
        _, tm = self.ev.coarse()
        oa, ob = self.clip(y, k)
        rm = 2 * self.cb if self.p.rival_min_seq is None else self.p.rival_min_seq
        cands = self.ends(k, rm)
        if self._lengths.get(y.seq, 0) < rm:
            cands = cands + self._seq_ends(y.seq, k)
        best = None
        m = None
        rows: Dict[Tuple[int, int], Tuple[np.ndarray, float]] = {}     # x clipped shorter
        for label, s, a, b in cands:
            if s == x.seq or (a < ob and oa < b):
                continue
            e = b - a
            xe = self.clip(x, e)
            if e >= k:
                row, fx = self._row(*xe)
            else:
                if xe not in rows:
                    if m is None:
                        m, _ = self.ev.coarse()
                    rows[xe] = (np.asarray(m[xe[0]:xe[1]].sum(axis=0)).ravel(),
                                float(tm[xe[0]:xe[1]].sum()))
                row, fx = rows[xe]
            obs = float(row[a:b].sum())
            if fx <= 0 or obs < self.ev.p.partner_min_pairs:
                continue
            exp = fx * float(tm[a:b].sum())
            if exp <= 0:
                continue
            v = obs / exp
            matched = v / self.size_factor(e, k)
            if best is None or matched > best[3]:
                best = (label, int(obs), v, matched, e)
        if best is None:
            return None
        label, obs, v, matched, e = best
        rel = matched / oe if oe > 0 else math.inf
        return Rival(label, obs, v, self.percentile(v, e) or 0.0, rel)

    # --------------------------------------------------------------- power
    def _diagonals(self, d_max: int) -> List[np.ndarray]:
        """Coarse diagonals 0..d_max, each padded to the matrix size (under
        ``_lock``)."""
        g = self.ev.idx.n_coarse
        if len(self._diag) < min(d_max, g - 1) + 1:
            m, _ = self.ev.coarse()
            self._diag = [np.concatenate([np.asarray(m.diagonal(d)).ravel(), np.zeros(d)])
                          for d in range(0, min(d_max, g - 1) + 1)]
        return self._diag

    def control_ratios(self, k1: int, k2: int) -> np.ndarray:
        """Pairs / (coverage factor product) of adjacent stretches of *k1*
        then *k2* bins inside sequences, every max(k1, k2) bins, away from
        input gaps, both stretches at least ``control_anchor_ratio`` and at
        most ``coverage_cap`` of the median coverage; factors capped
        (``factors()``)."""
        with self._lock:
            return self._control_ratios(k1, k2)

    def factors(self) -> np.ndarray:
        """Per-bin coverage factors capped at ``coverage_cap`` times the
        median of the bins with coverage."""
        with self._lock:
            if self._cap is None:
                _, tm = self.ev.coarse()
                tm = np.asarray(tm, dtype=float)
                pos = tm[tm > 0]
                cap = self.p.coverage_cap * float(np.median(pos)) if len(pos) else np.inf
                self._cap = np.minimum(tm, cap)
            return self._cap

    def _control_ratios(self, k1: int, k2: int) -> np.ndarray:
        key = (k1, k2)
        if key not in self._ctrl:
            tm = self.factors()
            diag = self._diagonals(k1 + k2 - 1)
            off = np.asarray(self.ev.idx.coarse_offsets, dtype=np.int64)
            step = max(k1, k2)
            xs = np.concatenate([np.arange(o + k1, e - k2 + 1, step, dtype=np.int64)
                                 for o, e in zip(off[:-1], off[1:])] or [np.zeros(0, np.int64)])
            if self._gap_bin is not None and len(xs):
                cg = np.concatenate([[0], np.cumsum(self._gap_bin)])
                xs = xs[cg[xs + k2] - cg[xs - k1] == 0]
            obs = np.zeros(len(xs))
            for u in range(1, k1 + 1):
                for v in range(k2):
                    d = u + v
                    if d < len(diag):
                        obs += diag[d][xs - u]
            ct = np.concatenate([[0.0], np.cumsum(tm)])
            fl = ct[xs] - ct[xs - k1]
            fr = ct[xs + k2] - ct[xs]
            ratios = np.zeros(0)
            if len(xs):
                ml, mr = np.median(fl), np.median(fr)
                ok = ((fl >= self.p.control_anchor_ratio * ml) & (fr >= self.p.control_anchor_ratio * mr)
                      & (fl <= self.p.coverage_cap * ml) & (fr <= self.p.coverage_cap * mr)
                      & (fl > 0) & (fr > 0))
                ratios = obs[ok] / (fl[ok] * fr[ok])
            self._ctrl[key] = ratios
        return self._ctrl[key]

    def power(self, x: Stretch, y: Stretch) -> Optional[Power]:
        """Whether the pairs between whole stretches *x* and *y* are fewer
        than a real join of their sizes would have (see the module doc)."""
        bx, by = self.bins(x), self.bins(y)
        row, _ = self._row(*bx)
        obs = int(row[by[0]:by[1]].sum())
        tm = self.factors()
        fx, fy = float(tm[bx[0]:bx[1]].sum()), float(tm[by[0]:by[1]].sum())
        k1, k2 = bx[1] - bx[0], by[1] - by[0]
        ratios = self.control_ratios(k1, k2)
        if not len(ratios) or fx <= 0 or fy <= 0:
            return Power(obs, 0.0, 0.0, 1.0, len(ratios))
        counts = ratios * fx * fy
        m, low, _ = p_at_most(obs, counts, self.p.z)
        _, _, pv = p_at_most(obs, counts * self.p.absent_ratio, self.p.z)
        return Power(obs, m, low, pv, len(ratios))

    # -------------------------------------------------------------- scoring
    def score(self, x: Optional[Stretch], y: Optional[Stretch],
              labels: Tuple[str, str] = ("", "")) -> JoinScore:
        lx = x.label if x else labels[0]
        ly = y.label if y else labels[1]
        if x is None or y is None:
            return JoinScore(lx, ly, UNINFORMATIVE, reason="short_end")
        ax, ay = self.bins(x), self.bins(y)
        k = min(ax[1] - ax[0], ay[1] - ay[0])
        xm, ym = self.clip(x, k), self.clip(y, k)
        pairs, oe = self._pair(xm, ym)
        if oe is None:
            return JoinScore(lx, ly, UNINFORMATIVE, pairs=pairs, reason="no_coverage", bins=k)
        pct = self.percentile(oe, k)
        if pct is None:
            return JoinScore(lx, ly, UNINFORMATIVE, pairs=pairs, oe=oe, reason="no_background",
                             bins=k)
        rx, ry = self.rival(x, y, k, oe), self.rival(y, x, k, oe)
        js = JoinScore(lx, ly, REFERENCE, pairs, oe, pct, rx, ry, bins=k)
        js.pulled = tuple(r is not None and r.percentile >= self.p.veto_percentile
                          and r.ratio(oe) > 1 for r in (rx, ry))
        # a rival on the other stretch's sequence is its other orientation
        # only when that stretch is a sequence end (a gap flank's anchor
        # cannot be reversed: its ends are just other partners)
        if any(strong and rival_on(r, other.seq) and self.is_end(other)
               for r, other, strong in ((rx, y, js.pulled[0]), (ry, x, js.pulled[1]))):
            js.reason = "hic_orientation"
            return js
        within = all(r is None or r.ratio(oe) <= self.p.best_within for r in (rx, ry))
        if pct >= self.p.accept_percentile and within:
            js.verdict = ACCEPT
            return js
        js.power = self.power(x, y)
        testable = js.power.testable(self.p)
        if testable and js.power.p <= self.p.max_p:
            js.verdict, js.reason = VETO, REASON_ABSENT
        elif (testable or not self.p.rival_needs_power) and any(
                strong and r.ratio(oe) >= self.p.rival_veto_ratio
                for r, strong in zip((rx, ry), js.pulled)):
            js.verdict, js.reason = VETO, REASON_OTHER_PARTNER
        elif not testable:
            js.reason = REASON_LOW_POWER
        return js


def rival_on(r: Rival, seq: str) -> bool:
    """Whether rival *r* (``seq:L|R``) is an end of *seq*."""
    return r.label.rsplit(":", 1)[0] == seq


def orientation_rival(js: JoinScore) -> Tuple[Optional[Rival], str]:
    """The rival behind a ``hic_orientation`` join (an end of the other
    component scoring above the join, strong enough to pull its stretch) and
    that component, which Hi-C would orient otherwise; (None, "") when there
    is none."""
    lseq, rseq = js.left.rsplit(":", 1)[0], js.right.rsplit(":", 1)[0]
    for r, other, strong in ((js.left_rival, rseq, js.pulled[0]),
                             (js.right_rival, lseq, js.pulled[1])):
        if r is not None and js.oe is not None and strong and rival_on(r, other):
            return r, other
    return None, ""


def fmt(v: Optional[float], digits: int = 2) -> str:
    return "" if v is None else f"{v:.{digits}f}"


JOIN_COLUMNS = ["scaffold", "kind", "left", "right", "verdict", "reason", "bins", "pairs",
                "oe", "percentile", "left_rival", "right_rival", "observed", "expected",
                "expected_low", "p_absent", "action"]


def join_row(scaffold: str, kind: str, js: JoinScore, action: str) -> List[str]:
    pw = js.power
    return [scaffold, kind, js.left, js.right, js.verdict, js.reason,
            "" if js.bins is None else str(js.bins),
            "" if js.pairs is None else str(js.pairs), fmt(js.oe), fmt(js.percentile, 1),
            js.left_rival.text() if js.left_rival else "",
            js.right_rival.text() if js.right_rival else "",
            "" if pw is None else str(pw.observed), "" if pw is None else fmt(pw.expected, 1),
            "" if pw is None else fmt(pw.low, 1), "" if pw is None else f"{pw.p:.3g}", action]


def write_join_rows(rows: Iterable[List[str]], path) -> int:
    n = 0
    with open(path, "w") as fh:
        fh.write("\t".join(JOIN_COLUMNS) + "\n")
        for r in rows:
            fh.write("\t".join(r) + "\n")
            n += 1
    return n
