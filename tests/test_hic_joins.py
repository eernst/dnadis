"""Tests for the matched-size accept and the power veto of ``dnadis.hic.joins``."""
from __future__ import annotations

import numpy as np
import pytest

from dnadis.hic import agp as ag
from dnadis.hic import contacts as hc
from dnadis.hic import evidence as he
from dnadis.hic import joins as hj

MB = 1_000_000
KB = 1_000
TRUTH = {"chrA": 8 * MB, "chrB": 6 * MB, "chrC": 6 * MB, "chrD": 4 * MB}
NAMES = list(TRUTH)
# chrA cut into a long piece, three 300 kb pieces and a long remainder
AGP_ROWS = [
    "L\t1\t3000000\t1\tW\tchrA\t1\t3000000\t+",
    "P1\t1\t300000\t1\tW\tchrA\t3000001\t3300000\t+",
    "P2\t1\t300000\t1\tW\tchrA\t3300001\t3600000\t+",
    "P3\t1\t300000\t1\tW\tchrA\t3600001\t3900000\t+",
    "R\t1\t4100000\t1\tW\tchrA\t3900001\t8000000\t+",
    "B\t1\t6000000\t1\tW\tchrB\t1\t6000000\t+",
    "C\t1\t6000000\t1\tW\tchrC\t1\t6000000\t+",
    "D\t1\t4000000\t1\tW\tchrD\t1\t4000000\t+",
]
PARAMS = hc.IndexParams(min_mapq=10, fine_bin=5_000, max_cis=1 * MB, coarse_bin=100_000)


class Rec:
    __slots__ = ("query_name", "flag", "reference_id", "reference_start", "mapping_quality",
                 "reference_end")

    def __init__(self, q, flag, ref, start, mapq):
        self.query_name, self.flag, self.reference_id = q, flag, ref
        self.reference_start, self.mapping_quality = start, mapq
        self.reference_end = start + 100


def simulate(n_pairs=400_000, seed=5):
    """Contacts falling off as ~1 / distance (a Pareto tail), 1% trans."""
    rng = np.random.default_rng(seed)
    lens = np.array([TRUTH[n] for n in NAMES])
    chrom = rng.choice(len(NAMES), n_pairs, p=lens / lens.sum())
    p1 = (rng.random(n_pairs) * lens[chrom]).astype(int)
    d = (5_000 * (1 + rng.pareto(1.0, n_pairs))).astype(int) * rng.choice([-1, 1], n_pairs)
    p2 = p1 + d
    p2 = np.where((p2 < 0) | (p2 >= lens[chrom]), p1 - d, p2)
    p2 = np.clip(p2, 0, lens[chrom] - 1)
    trans = rng.random(n_pairs) < 0.01
    c2 = np.where(trans, rng.choice(len(NAMES), n_pairs, p=lens / lens.sum()), chrom)
    p2 = np.where(trans, (rng.random(n_pairs) * lens[c2]).astype(int), p2)
    recs = []
    for i in range(n_pairs):
        recs.append(Rec(f"r{i}", 0x41, int(chrom[i]), int(p1[i]), 40))
        recs.append(Rec(f"r{i}", 0x81, int(c2[i]), int(p2[i]), 40))
    return recs


@pytest.fixture(scope="module")
def ev(tmp_path_factory):
    path = tmp_path_factory.mktemp("hic_joins") / "asm.agp"
    path.write_text("\n".join(AGP_ROWS) + "\n")
    a = ag.read_agp(path)
    lift = ag.Lift(TRUTH, list(a.objects), ag.resolve(a, [], stop=set(TRUTH)))
    idx = hc.build_index(None, lift, [a.length(o) for o in a.objects], PARAMS,
                         records=iter(simulate()))
    return he.HicEvidence(idx, he.HicParams())


def scorer(ev, **kw):
    kw.setdefault("accept_percentile", 95.0)
    kw.setdefault("min_controls", 5)
    return hj.JoinScorer(ev, hj.JoinParams(**kw))


def join(sc, a, sa, b, sb):
    return sc.score(sc.end(a, sa), sc.end(b, sb))


def test_matched_size_accepts_a_short_piece_beside_a_long_one(ev):
    sc = scorer(ev)
    js = join(sc, "L", "R", "P1", "L")
    # both stretches clipped to the piece's end (its outer 150 kb: 2 bins)
    assert js.bins == 2 and js.verdict == hj.ACCEPT
    assert js.percentile >= 99


def test_flipped_piece_is_an_orientation_conflict(ev):
    """The far end of the piece is a rival even though the piece is shorter
    than the background's sequences."""
    sc = scorer(ev)
    js = join(sc, "L", "R", "P1", "R")
    assert js.verdict == hj.REFERENCE and js.reason == "hic_orientation"
    assert js.left_rival.label == "P1:L"


def test_skipping_a_piece_is_caught_by_its_true_neighbor_as_rival(ev):
    js = join(scorer(ev), "P1", "R", "P3", "L")       # P2 belongs between
    assert js.verdict != hj.ACCEPT
    assert {js.left_rival.label, js.right_rival.label} == {"P2:L", "P2:R"}
    # with rivals among 1 Mb sequences only, P2 is no candidate
    js = join(scorer(ev, rival_min_seq=1 * MB), "P1", "R", "P3", "L")
    assert js.right_rival is None or js.right_rival.label != "P2:R"


def test_true_neighbors_accepted_with_short_rivals(ev):
    sc = scorer(ev)
    for a, b in (("P1", "P2"), ("P2", "P3")):
        assert join(sc, a, "R", b, "L").verdict == hj.ACCEPT


def test_power_veto_of_unlinked_ends(ev):
    js = join(scorer(ev), "B", "R", "C", "L")
    assert js.verdict == hj.VETO and js.reason == hj.REASON_ABSENT
    pw = js.power
    assert pw.testable(scorer(ev).p) and pw.observed < 0.3 * pw.low and pw.p < 1e-6
    assert not any(js.pulled)


def test_no_veto_without_power(ev):
    js = join(scorer(ev, min_expected=1e9), "B", "R", "C", "L")
    assert js.verdict == hj.REFERENCE and js.reason == hj.REASON_LOW_POWER


def test_controls_avoid_gaps_and_stay_inside_sequences(ev):
    sc = scorer(ev)
    n = len(sc.control_ratios(10, 10))
    # 1 Mb + 1 Mb pairs every 1 Mb: L 2, R 3, B 5, C 5, D 3 (pieces too short)
    assert n <= 18
    sc.set_gaps({"B": [(2_950_000, 3_050_000)], "C": [(100_000, 5_900_000)]})
    assert len(sc.control_ratios(10, 10)) < n


def test_backgrounds_and_ends_cached_per_size(ev):
    sc = scorer(ev)
    b2, b10 = sc.background(2), sc.background(10)
    assert len(b2) == len(b10) and b2 is sc.background(2)
    assert {e[0] for e in sc.ends(2)} == {e[0] for e in sc.ends(10)}
    assert "P1:L" in {e[0] for e in sc.ends(2, 200 * KB)}
    assert "P1:L" not in {e[0] for e in sc.ends(2)}


def test_p_at_most_poisson_and_negative_binomial():
    from scipy import stats

    m, low, p = hj.p_at_most(0, np.full(30, 50.0), 1.645)
    assert m == 50 and low == 50 and p == pytest.approx(stats.poisson.cdf(0, 50))
    counts = np.array([20.0, 80.0] * 15)                # overdispersed
    m, low, p = hj.p_at_most(10, counts, 1.645)
    assert low < m and p < 0.5
    assert p > stats.poisson.cdf(10, low)               # NB tail is heavier
    assert hj.p_at_most(5, np.array([]), 1.645) == (0.0, 0.0, 1.0)
    assert hj.p_at_most(5, np.array([0.0, 0.0]), 1.645)[2] == 1.0


def test_short_rival_compared_at_its_own_size(ev):
    """L:R's true neighbor is the 300 kb piece P1 (1-bin ends); the join to R
    skips three pieces.  P1:L is compared with both clipped to one bin."""
    sc = scorer(ev)
    js = join(sc, "L", "R", "R", "L")
    assert js.bins == 10 and js.verdict != hj.ACCEPT
    r = js.left_rival
    assert r.label == "P1:L" and r.rel is not None and r.rel > 2
    assert r.percentile == sc.percentile(r.oe, 1)
    # brought to the join's size: adjacent 1-bin stretches score higher
    f = sc.size_factor(1, 10)
    assert f > 1 and r.rel == pytest.approx(r.oe / f / js.oe)


def test_anchor_end_is_no_orientation_rival_of_a_flank(ev):
    """A fragment beside a gap flank whose best partner is the anchor's own
    end: the anchor cannot be reversed, so no orientation conflict."""
    sc = scorer(ev)
    flank = sc.flank("L", 2_800_000, "L", 0)
    assert not sc.is_end(flank) and sc.is_end(sc.end("L", "R"))
    js = sc.score(flank, sc.end("P1", "L"))
    assert js.right_rival.label == "L:R" and js.pulled[1]
    assert js.reason != "hic_orientation"


def test_orientation_rival_needs_a_strong_rival():
    weak = hj.Rival("B:R", 30, 12.0, 90.0)
    strong = hj.Rival("A:L", 90, 40.0, 99.9)
    js = hj.JoinScore("A:R", "B:L", hj.REFERENCE, 20, 10.0, 80.0, left_rival=weak,
                      right_rival=strong, reason="hic_orientation", pulled=(False, True))
    assert hj.orientation_rival(js) == (strong, "A")



def test_collapsed_repeat_does_not_inflate_the_expectation(ev):
    """A bin at 100x the median coverage factor (an array assembled as one
    copy) at the end of a true join: the factor is capped at coverage_cap
    times the median, so the join keeps about the expectation it had and is
    not vetoed for lacking pairs its copy number would imply."""
    sc = scorer(ev)
    x, y = sc.end("L", "R"), sc.end("R", "L")
    a, b = sc.bins(x)
    base = sc.power(x, y)
    tm = ev.coarse()[1]
    med = float(np.median(tm[tm > 0]))
    hot = np.array(tm, dtype=float)
    hot[b - 1] = 100 * med
    sc2 = scorer(ev)
    sc2._cap = np.minimum(hot, sc2.p.coverage_cap * float(np.median(hot[hot > 0])))
    assert sc2.factors()[b - 1] == pytest.approx(2 * float(np.median(hot[hot > 0])))
    p2 = sc2.power(x, y)
    assert p2.observed == base.observed
    assert p2.expected < 1.3 * base.expected
    # uncapped, the hot bin would add about 99 median bins to the stretch's factor
    uncapped = base.expected * (float(hot[a:b].sum()) / float(np.asarray(tm[a:b]).sum()))
    assert uncapped > 5 * base.expected


def test_rival_veto_of_a_near_but_wrong_join(ev):
    """Skipping P1 still leaves many pairs (no power veto), but P1 scores
    far above the join at the same size: vetoed by the rival."""
    js = join(scorer(ev), "L", "R", "P2", "L")
    assert js.power.p > 0.01                         # the absence test alone keeps it
    assert js.verdict == hj.VETO and js.reason == hj.REASON_OTHER_PARTNER
    assert {js.left_rival.label, js.right_rival.label} <= {"P1:L", "P1:R"}
    assert all(js.pulled)
    js = join(scorer(ev, rival_veto_ratio=float("inf")), "L", "R", "P2", "L")
    assert js.verdict == hj.REFERENCE and js.reason == ""


def test_rival_veto_needs_power(ev):
    """A join the power test cannot test is not vetoed for scoring low
    against its rival (a stretch with too few unique pairs scores low
    against anything), unless ``rival_needs_power`` is off."""
    js = join(scorer(ev, min_expected=1e9), "L", "R", "P2", "L")
    assert js.verdict == hj.REFERENCE and js.reason == hj.REASON_LOW_POWER
    js = join(scorer(ev, min_expected=1e9, rival_needs_power=False), "L", "R", "P2", "L")
    assert js.verdict == hj.VETO and js.reason == hj.REASON_OTHER_PARTNER


def test_veto_reasons_have_log_text():
    for r in ("curator_break", hj.REASON_ABSENT, hj.REASON_OTHER_PARTNER):
        assert "Hi-C vetoes" not in hj.veto_why(r)
    assert "hic_x" in hj.veto_why("hic_x")


def test_gap_flank_is_no_sequence_end(ev):
    """A flank reaching its sequence's start or end faces the gap, away from
    that end: it is not a component end (its anchor cannot be reversed)."""
    sc = scorer(ev)
    assert sc.is_end(sc.end("L", "L")) and sc.is_end(sc.end("L", "R"))
    left = sc.flank("L", 600 * KB, "L", 0)           # [0, 600 kb), facing the gap
    right = sc.flank("L", 2_500 * KB, "R", 3 * MB)    # [2.5, 3 Mb), facing the gap
    assert left.start == 0 and right.end == sc.length("L")
    assert not sc.is_end(left) and not sc.is_end(right)


def test_rival_rows_of_shorter_clips_are_not_cached(ev):
    sc = scorer(ev)
    n = len(sc._rows)
    js = join(sc, "L", "R", "P1", "L")
    assert js.bins == 2 and len(sc._rows) - n <= 2     # the two clipped join stretches
    assert sc.size_factor(1, 2) == sc._sf[(1, 2)]
