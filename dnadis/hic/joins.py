"""Hi-C scores for joins a scaffolder proposes (phase 3 of ``docs/hic_evidence.md``).

A join puts two sequence stretches side by side: the facing ends of two
components (each the outer min(``end_bp``, half the length) of its sequence),
or a gap flank of an anchor and the facing end of a fragment placed into the
gap.  Its score is observed / expected unique pairs between the two stretches
on the coarse bins (``HicEvidence.coarse()``: expected from coverage, so
that pairs between unlinked stretches score about 1), with its percentile
among every pair of ends of different sequences of at least ``min_end_seq``
(``HicEvidence.end_pairs()``): the background, in which ends that belong
together are the top percent or so.

Each stretch's rival is its best partner among the ends of the other
sequences of at least ``min_end_seq`` (its own sequence and the other
stretch of the join left out), with at least ``partner_min_pairs`` pairs.

* ``reference`` with reason ``hic_orientation``: a stretch's rival is the far
  end of the other component of the join and scores above the join, so Hi-C
  favors the other orientation of that component (or cannot tell the two
  apart).  Never accepted, never vetoed for this: the reference orientation
  stands, without a Hi-C label (the scaffolder does not reorient).
* ``accept``: percentile >= ``accept_percentile`` and, for both stretches, the
  join scores at least 1 / ``best_within`` of the rival.
* ``veto``: not accepted, and a rival at percentile >= ``veto_percentile``
  scores at least ``veto_ratio`` x the join: that end is linked elsewhere.
* ``reference``: otherwise (Hi-C neither confirms nor refutes the join).
* ``uninformative``: a stretch shorter than one coarse bin (a sequence
  shorter than ``2 x coarse_bin``), no coverage, or no background.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, Iterable, List, Optional, Tuple

import numpy as np

from dnadis.hic.evidence import HicEvidence

ACCEPT = "accept"
VETO = "veto"
REFERENCE = "reference"
UNINFORMATIVE = "uninformative"


@dataclass
class JoinParams:
    accept_percentile: float = 99.0
    best_within: float = 2.0
    veto_ratio: float = 3.0
    veto_percentile: float = 95.0
    # an input gap is locked (no fragment goes in) only when the pairs
    # crossing it reach this share of the controls' median: with contacts
    # decaying as ~1/distance, a gap missing 50 kb keeps ~0.5 of them over a
    # 100 kb window, enough for "supports" (0.3) but not for a complete join
    gap_lock_ratio: float = 0.8


@dataclass(frozen=True)
class Stretch:
    """[start, end) of *seq*, facing a join; *label* names it in tables."""

    seq: str
    start: int
    end: int
    label: str


@dataclass
class Rival:
    label: str
    pairs: int
    oe: float
    percentile: float

    def text(self) -> str:
        return f"{self.label}:{self.pairs}:{self.oe:.2f}"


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
    # which stretch has a rival strong enough to veto (left, right)
    pulled: Tuple[bool, bool] = (False, False)


class JoinScorer:
    def __init__(self, ev: HicEvidence, params: Optional[JoinParams] = None):
        self.ev = ev
        self.p = params or JoinParams()
        self.cb = ev.idx.params.coarse_bin
        self._lengths = dict(zip(ev.idx.names, ev.idx.lengths))
        self._bg: Optional[np.ndarray] = None
        self._rows: Dict[Tuple[str, int, int], Tuple[np.ndarray, float, int, int]] = {}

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
            return Stretch(seq, 0, e, f"{seq}:L")
        return Stretch(seq, ln - e, ln, f"{seq}:R")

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
        return Stretch(seq, a, b, f"{seq}:{a + 1}-{b}")

    # -------------------------------------------------------------- scoring
    def background(self) -> np.ndarray:
        if self._bg is None:
            self._bg = np.sort(np.array([e.oe for e in self.ev.end_pairs()], dtype=float))
        return self._bg

    def percentile(self, oe: float) -> Optional[float]:
        bg = self.background()
        if not len(bg):
            return None
        return 100.0 * float(np.searchsorted(bg, oe, side="right")) / len(bg)

    def _row(self, s: Stretch):
        key = (s.seq, s.start, s.end)
        if key not in self._rows:
            m, tm = self.ev.coarse()
            a, b = self.ev._coarse_range(s.seq, s.start, s.end)
            self._rows[key] = (np.asarray(m[a:b].sum(axis=0)).ravel(), float(tm[a:b].sum()), a, b)
        return self._rows[key]

    def oe(self, x: Stretch, y: Stretch) -> Tuple[int, Optional[float]]:
        row, fx, _, _ = self._row(x)
        _, fy, a, b = self._row(y)
        obs = float(row[a:b].sum())
        exp = fx * fy
        return int(obs), (obs / exp if exp > 0 else None)

    def rival(self, x: Stretch, other: Stretch) -> Optional[Rival]:
        """Best partner of *x* among ends of other sequences of at least
        ``min_end_seq``, leaving out ends overlapping *other*."""
        row, fx, _, _ = self._row(x)
        if fx <= 0:
            return None
        m, tm = self.ev.coarse()
        oa, ob = self.ev._coarse_range(other.seq, other.start, other.end)
        best = None
        for label, seq, a, b in self.ev.ends(self.ev.p.min_end_seq):
            if seq == x.seq or (seq == other.seq and a < ob and oa < b):
                continue
            obs = float(row[a:b].sum())
            if obs < self.ev.p.partner_min_pairs:
                continue
            exp = fx * float(tm[a:b].sum())
            if exp <= 0:
                continue
            v = obs / exp
            if best is None or v > best[2]:
                best = (label, int(obs), v)
        if best is None:
            return None
        return Rival(best[0], best[1], best[2], self.percentile(best[2]) or 0.0)

    def score(self, x: Optional[Stretch], y: Optional[Stretch],
              labels: Tuple[str, str] = ("", "")) -> JoinScore:
        lx = x.label if x else labels[0]
        ly = y.label if y else labels[1]
        if x is None or y is None:
            return JoinScore(lx, ly, UNINFORMATIVE, reason="short_end")
        pairs, oe = self.oe(x, y)
        if oe is None:
            return JoinScore(lx, ly, UNINFORMATIVE, pairs=pairs, reason="no_coverage")
        pct = self.percentile(oe)
        if pct is None:
            return JoinScore(lx, ly, UNINFORMATIVE, pairs=pairs, oe=oe, reason="no_background")
        rx, ry = self.rival(x, y), self.rival(y, x)
        js = JoinScore(lx, ly, REFERENCE, pairs, oe, pct, rx, ry)
        if ((rx is not None and rival_on(rx, y.seq) and rx.oe > oe)
                or (ry is not None and rival_on(ry, x.seq) and ry.oe > oe)):
            js.reason = "hic_orientation"
            return js
        within = all(r is None or oe * self.p.best_within >= r.oe for r in (rx, ry))
        if pct >= self.p.accept_percentile and within:
            js.verdict = ACCEPT
            return js
        pulled = tuple(r is not None and r.percentile >= self.p.veto_percentile
                       and r.oe >= self.p.veto_ratio * oe for r in (rx, ry))
        if any(pulled):
            js.verdict, js.reason, js.pulled = VETO, "hic_other_partner", pulled
        return js


def rival_on(r: Rival, seq: str) -> bool:
    """Whether rival *r* (``seq:L|R``) is an end of *seq*."""
    return r.label.rsplit(":", 1)[0] == seq


def orientation_rival(js: JoinScore) -> Tuple[Optional[Rival], str]:
    """The rival behind a ``hic_orientation`` join (an end of the other
    component scoring above the join) and that component, which Hi-C would
    orient otherwise; (None, "") when there is none."""
    lseq, rseq = js.left.rsplit(":", 1)[0], js.right.rsplit(":", 1)[0]
    for r, other in ((js.left_rival, rseq), (js.right_rival, lseq)):
        if r is not None and js.oe is not None and rival_on(r, other) and r.oe > js.oe:
            return r, other
    return None, ""


def fmt(v: Optional[float], digits: int = 2) -> str:
    return "" if v is None else f"{v:.{digits}f}"


JOIN_COLUMNS = ["scaffold", "kind", "left", "right", "verdict", "reason", "pairs", "oe",
                "percentile", "left_rival", "right_rival", "action"]


def join_row(scaffold: str, kind: str, js: JoinScore, action: str) -> List[str]:
    return [scaffold, kind, js.left, js.right, js.verdict, js.reason,
            "" if js.pairs is None else str(js.pairs), fmt(js.oe), fmt(js.percentile, 1),
            js.left_rival.text() if js.left_rival else "",
            js.right_rival.text() if js.right_rival else "", action]


def write_join_rows(rows: Iterable[List[str]], path) -> int:
    n = 0
    with open(path, "w") as fh:
        fh.write("\t".join(JOIN_COLUMNS) + "\n")
        for r in rows:
            fh.write("\t".join(r) + "\n")
            n += 1
    return n
