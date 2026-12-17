"""Tests for Hi-C scores of scaffold joins (``dnadis.hic.joins``,
``dnadis.hic.scaffold_joins``) and their use in ``dnadis.output.scaffolding``."""
from __future__ import annotations

import argparse
import json
from dataclasses import dataclass

import numpy as np
import pytest

from dnadis.hic import agp as ag
from dnadis.hic import contacts as hc
from dnadis.hic import evidence as he
from dnadis.hic import joins as hj
from dnadis.hic import scaffold_joins as sj
from dnadis.misjoin.breaker import AgpPiece
from dnadis.output import scaffolding as sc

MB = 1_000_000
TRUTH = {"chrA": 4 * MB, "chrB": 4 * MB, "chrC": 3 * MB, "chrD": 3 * MB, "chrE": 2 * MB}
NAMES = list(TRUTH)
# AX = chrA[0, 1) + gap + chrA[3, 4): the gap lacks chrA[1, 3), which is AM.
# B = chrB with a gap at its true join; C, D, E whole chromosomes.
AGP_ROWS = [
    "AX\t1\t1000000\t1\tW\tchrA\t1\t1000000\t+",
    "AX\t1000001\t1000100\t2\tU\t100\tscaffold\tyes\tproximity_ligation",
    "AX\t1000101\t2000100\t3\tW\tchrA\t3000001\t4000000\t+",
    "AM\t1\t2000000\t1\tW\tchrA\t1000001\t3000000\t+",
    "B\t1\t2000000\t1\tW\tchrB\t1\t2000000\t+",
    "B\t2000001\t2000100\t2\tU\t100\tscaffold\tyes\tproximity_ligation",
    "B\t2000101\t4000100\t3\tW\tchrB\t2000001\t4000000\t+",
    "C\t1\t3000000\t1\tW\tchrC\t1\t3000000\t+",
    "D\t1\t3000000\t1\tW\tchrD\t1\t3000000\t+",
    "E\t1\t2000000\t1\tW\tchrE\t1\t2000000\t+",
]
AX_GAP = (1_000_000, 1_000_100)
B_GAP = (2_000_000, 2_000_100)
PARAMS = hc.IndexParams(min_mapq=10, fine_bin=5_000, max_cis=1 * MB, coarse_bin=100_000)
# a small genome: few control pairs of 1 Mb stretches, so a looser power test
JP = hj.JoinParams(accept_percentile=95.0, min_controls=3, max_p=0.01)


@dataclass
class Rec:
    query_name: str
    flag: int
    reference_id: int
    reference_start: int
    mapping_quality: int
    length: int = 100

    @property
    def reference_end(self):
        return self.reference_start + self.length


def simulate(n_pairs=250_000, seed=2):
    rng = np.random.default_rng(seed)
    lens = np.array([TRUTH[n] for n in NAMES])
    chrom = rng.choice(len(NAMES), n_pairs, p=lens / lens.sum())
    p1 = (rng.random(n_pairs) * lens[chrom]).astype(int)
    d = rng.exponential(250_000, n_pairs).astype(int) * rng.choice([-1, 1], n_pairs)
    p2 = p1 + d
    p2 = np.where((p2 < 0) | (p2 >= lens[chrom]), p1 - d, p2)
    p2 = np.clip(p2, 0, lens[chrom] - 1)
    trans = rng.random(n_pairs) < 0.1
    c2 = np.where(trans, rng.choice(len(NAMES), n_pairs, p=lens / lens.sum()), chrom)
    p2 = np.where(trans, (rng.random(n_pairs) * lens[c2]).astype(int), p2)
    recs = []
    for i in range(n_pairs):
        recs.append(Rec(f"r{i}", 0x41, int(chrom[i]), int(p1[i]), 40))
        recs.append(Rec(f"r{i}", 0x81, int(c2[i]), int(p2[i]), 40))
    return recs


@pytest.fixture(scope="module")
def records():
    return simulate()


@pytest.fixture(scope="module")
def asm(tmp_path_factory, records):
    tmp = tmp_path_factory.mktemp("hic_scaffold")
    path = tmp / "asm.agp"
    path.write_text("\n".join(AGP_ROWS) + "\n")
    a = ag.read_agp(path)
    lift = ag.Lift(TRUTH, list(a.objects), ag.resolve(a, [], stop=set(TRUTH)))
    idx = hc.build_index(None, lift, [a.length(o) for o in a.objects], PARAMS,
                         records=iter(records))
    ev = he.HicEvidence(idx, he.HicParams(min_expected=5))
    sh = sj.ScaffoldHic("x", a.lengths(), hj.JoinScorer(ev, JP),
                        gaps={"AX": [AX_GAP], "B": [B_GAP]})
    sh.scorer.set_gaps(sh.gaps)
    return a, path, sh, tmp


# ---------------------------------------------------------------------------
# Join scores
# ---------------------------------------------------------------------------
def test_facing_ends():
    assert sj.facing("c", "+", "R") == ("c", "R")
    assert sj.facing("c", "-", "R") == ("c", "L")
    assert sj.facing("c", "+", "L") == ("c", "L")
    assert sj.facing("c", "-", "L") == ("c", "R")


def test_adjacent_ends_accepted(asm):
    sh = asm[2]
    js = sh.join(("AX", "-"), ("AM", "+"))          # chrA 0-1 Mb beside chrA 1-2 Mb
    assert (js.left, js.right) == ("AX:L", "AM:L")
    assert js.verdict == hj.ACCEPT and js.percentile >= 95
    assert js.oe > 10


def test_end_linked_elsewhere_vetoed(asm):
    sh = asm[2]
    js = sh.join(("C", "+"), ("AM", "+"))            # AM:L belongs beside AX:L
    assert js.verdict == hj.VETO and js.reason == hj.REASON_ABSENT
    assert js.power.testable(JP) and js.power.observed < 0.1 * js.power.expected
    # the rival decides which component a veto leaves out, not whether
    assert js.pulled == (False, True)
    assert js.right_rival.label == "AX:L" and js.right_rival.oe >= 3 * js.oe


def test_neighbor_reversed_not_accepted(asm):
    """AM laid out reversed beside AX: AX:L's rival is AM's far end (AM:L)."""
    sh = asm[2]
    js = sh.join(("AX", "-"), ("AM", "-"))
    assert (js.left, js.right) == ("AX:L", "AM:R")
    assert js.verdict == hj.REFERENCE and js.reason == "hic_orientation"
    assert js.left_rival.label == "AM:L" and js.left_rival.oe > js.oe
    gh = sh.group("chrA")
    assert gh.evidence(("AX", "-"), ("AM", "-")) == sj.EVIDENCE_REFERENCE
    assert [j.reason for j in gh.orientation_conflicts()] == ["hic_orientation"]
    assert hj.orientation_rival(js) == (js.left_rival, "AM")
    # a rival on the neighbor that does not beat the join is not the reason
    weak = hj.JoinScore("s26:L", "s14:L", hj.REFERENCE, 129, 199.0, 99.9,
                        left_rival=hj.Rival("s14:R", 48, 11.6, 90.0),
                        right_rival=hj.Rival("s26:R", 201, 276.9, 100.0),
                        reason="hic_orientation", pulled=(False, True))
    assert hj.orientation_rival(weak) == (weak.right_rival, "s26")


def test_unlinked_ends_vetoed_for_missing_contacts(asm):
    # two whole chromosomes: no end is linked elsewhere, but the join has a
    # twentieth of the pairs adjacent 1 Mb stretches have
    js = asm[2].join(("C", "+"), ("D", "+"))
    assert js.verdict == hj.VETO and js.reason == hj.REASON_ABSENT
    assert js.oe < 2 and not any(js.pulled)


def test_short_or_missing_sequence_uninformative(asm):
    sh = asm[2]
    js = sh.join(("C", "+"), ("tiny", "+"))
    assert js.verdict == hj.UNINFORMATIVE and js.reason == "short_end"
    assert sh.sc().end("C", "L") == hj.Stretch("C", 0, 1 * MB, "C:L")


def test_curator_break_vetoed(asm):
    sh = sj.ScaffoldHic("x", {"C": 3 * MB, "D": 3 * MB}, None,
                        curator_breaks={frozenset({("C", "R"), ("D", "L")})})
    js = sh.join(("C", "+"), ("D", "+"))
    assert js.verdict == hj.VETO and js.reason == "curator_break"
    # the other orientation joins other ends
    assert sh.join(("C", "-"), ("D", "+")).verdict == hj.UNINFORMATIVE


# ---------------------------------------------------------------------------
# Layout guard and AGP evidence
# ---------------------------------------------------------------------------
def test_guard_leaves_out_component_between_linked_ends(asm):
    gh = asm[2].group("chrA")
    layout = [("AX", "-"), ("C", "+"), ("AM", "+")]
    flip, ooo, tel = sc._guard_layout(layout, set(), {}, {}, hic=gh)
    assert gh.excluded == {"C": hj.REASON_ABSENT}
    assert not flip and not ooo and not tel
    assert gh.rows[0][-1] == "left_out:C"


def test_choose_out_shorter_without_rival_in_layout():
    js = hj.JoinScore("a:R", "b:L", hj.VETO, pulled=(True, False),
                      left_rival=hj.Rival("z:L", 50, 9.0, 99.0))
    assert sj.choose_out(js, "a", "b", ["a", "b"], {"a": 5, "b": 3}) == "b"
    assert sj.choose_out(js, "a", "b", ["a", "b", "z"], {"a": 5, "b": 9}) == "b"
    js.pulled = (True, True)
    assert sj.choose_out(js, "a", "b", ["a", "b", "z"], {"a": 5, "b": 9}) == "a"


def test_choose_out_keeps_a_join_explained_by_orientation():
    # a's end pulled to z.  z beyond b: b is left out.  z behind a: b is
    # still a's odd partner, unless z-a is hic_orientation (a may be reversed)
    js = hj.JoinScore("a:R", "b:L", hj.VETO, pulled=(True, False),
                      left_rival=hj.Rival("z:R", 50, 9.0, 99.0))
    lens = {"a": 5, "b": 1, "z": 9}
    assert sj.choose_out(js, "a", "b", ["a", "b", "z"], lens) == "b"
    assert sj.choose_out(js, "a", "b", ["z", "a", "b"], lens) == "b"
    assert sj.choose_out(js, "a", "b", ["z", "a", "b"], lens,
                         ("hic_orientation", "")) is None
    assert sj.choose_out(js, "a", "b", ["z", "y", "a", "b"], lens,
                         ("hic_orientation", "")) == "b"     # z not a's neighbor
    # mirrored: b's end pulled to z
    js = hj.JoinScore("a:R", "b:L", hj.VETO, pulled=(False, True),
                      right_rival=hj.Rival("z:R", 50, 9.0, 99.0))
    assert sj.choose_out(js, "a", "b", ["z", "a", "b"], lens) == "a"
    assert sj.choose_out(js, "a", "b", ["a", "b", "z"], lens,
                         ("", "hic_orientation")) is None


class _StubHic(sj.ScaffoldHic):
    """A ScaffoldHic whose join scores are given: (left comp, right comp) ->
    JoinScore; others ``reference``."""

    def __init__(self, lengths, scores):
        super().__init__("x", lengths)
        self.scores = scores

    def join(self, left, right):
        js = self.scores.get((left[0], right[0]))
        return js if js is not None else hj.JoinScore(f"{left[0]}:R", f"{right[0]}:L",
                                                      hj.REFERENCE)


def test_guard_leaves_out_the_partner_of_a_rival_veto(caplog):
    # A B C laid out, B really belongs elsewhere: A:R is linked to C:L,
    # several times more than to B:L (a rival veto), so B is left out with
    # that reason and the log says why.
    ab = hj.JoinScore("A:R", "B:L", hj.VETO, 400, 60.0, 98.0, pulled=(True, False),
                      left_rival=hj.Rival("C:L", 900, 240.0, 99.9, rel=4.0),
                      reason=hj.REASON_OTHER_PARTNER)
    stub = _StubHic({"A": 9, "B": 5, "C": 7}, {("A", "B"): ab})
    gh = stub.group("chrA")
    with caplog.at_level("INFO"):
        sc._guard_layout([("A", "+"), ("B", "+"), ("C", "+")], set(), {}, {}, hic=gh)
        sc._log_hic_excluded("chrA", gh)
    assert gh.excluded == {"B": hj.REASON_OTHER_PARTNER}
    assert gh.rows[0][-1] == "left_out:B"
    assert "several times more" in caplog.text


def test_veto_keeps_a_join_whose_rival_is_behind():
    # Z(+) A(+) B(+) with A really reversed: A:R's best partner is Z:R.  Z-A
    # is only hic_orientation; A-B is vetoed (A:R pulled to Z), but B is not
    # between A and Z: nothing is left out, and A-B stays on the reference.
    za = hj.JoinScore("Z:R", "A:L", hj.REFERENCE, 20, 5.0, 99.0,
                      right_rival=hj.Rival("Z:L", 30, 9.0, 99.9), reason="hic_orientation")
    ab = hj.JoinScore("A:R", "B:L", hj.VETO, 2, 0.5, 40.0, pulled=(True, False),
                      left_rival=hj.Rival("Z:R", 60, 30.0, 99.9), reason="hic_absent")
    stub = _StubHic({"Z": 9, "A": 5, "B": 1}, {("Z", "A"): za, ("A", "B"): ab})
    gh = stub.group("chrZ")
    layout = [("Z", "+"), ("A", "+"), ("B", "+")]
    flip, ooo, tel = sc._guard_layout(layout, set(), {}, {}, hic=gh)
    assert gh.excluded == {} and not flip and not ooo and not tel
    kept = gh.join(("A", "+"), ("B", "+"))
    assert kept.verdict == hj.REFERENCE and kept.reason == sj.REASON_RIVAL_BEHIND
    assert gh.evidence(("A", "+"), ("B", "+")) == sj.EVIDENCE_REFERENCE
    assert kept in gh.orientation_conflicts()
    # beyond B, the rival makes B the one between: B is left out
    stub.scores[("A", "B")] = ab
    gh = stub.group("chrZ")
    sc._guard_layout([("A", "+"), ("B", "+"), ("Z", "+")], set(), {}, {}, hic=gh)
    assert gh.excluded == {"B": "hic_absent"}


def test_gap_fill_keeps_a_join_whose_rival_is_behind():
    # chain F1 F2 F3 in a gap: F2-F3 vetoed with F2's end pulled to F1, and
    # F1-F2 hic_orientation (F2 may be reversed): every fragment is placed,
    # F2-F3 on the reference
    js_ok = hj.JoinScore("l", "r", hj.REFERENCE)
    orient = hj.JoinScore("F1:R", "F2:L", hj.REFERENCE, reason="hic_orientation")
    veto = hj.JoinScore("F2:R", "F3:L", hj.VETO, 1, 0.1, 10.0, pulled=(True, False),
                        left_rival=hj.Rival("F1:L", 40, 12.0, 99.9),
                        reason="hic_absent")

    class Fill:
        lengths = {"F1": 3, "F2": 2, "F3": 1}
        rows = []

        def fill(self, anchor, gap, chain):
            names = [c for c, _ in chain]
            out = []
            for i in range(len(chain) + 1):
                pair = (names[i - 1] if i else "", names[i] if i < len(names) else "")
                out.append(veto if pair == ("F2", "F3") else orient if pair == ("F1", "F2")
                           else js_ok)
            return out

        def add_rows(self, rows):
            self.rows.extend(rows)

    hic = Fill()
    unplaced = {}
    chain, evidence = sc._hic_fill(hic, "AN", (10, 20), [("F1", "+"), ("F2", "+"), ("F3", "+")],
                                   unplaced, Fill.lengths)
    assert [c for c, _ in chain] == ["F1", "F2", "F3"] and not unplaced
    assert evidence == [sj.EVIDENCE_REFERENCE] * 4
    assert [r[4] for r in hic.rows] == [hj.REFERENCE] * 4
    assert hic.rows[2][5] == sj.REASON_RIVAL_BEHIND
    # without the orientation conflict, F3 (F2's odd partner) is not placed
    orient.reason = ""
    hic.rows.clear()
    unplaced = {}
    chain, _ = sc._hic_fill(hic, "AN", (10, 20), [("F1", "+"), ("F2", "+"), ("F3", "+")],
                            unplaced, Fill.lengths)
    assert [c for c, _ in chain] == ["F1", "F2"] and unplaced == {"F3": "hic_absent"}


def test_telomere_drops_recomputed_after_a_hic_veto():
    # Y X W with X's telomere facing Y: Y (shorter than X) is left out as
    # beyond X's telomere.  Hi-C then vetoes X-W and leaves X out (the
    # shorter); Y is no longer beyond any telomere and stays.
    xw = hj.JoinScore("X:R", "W:L", hj.VETO, 0, 0.0, 1.0, reason="hic_absent",
                      pulled=(True, True))
    stub = _StubHic({"Y": 1, "X": 2, "W": 5}, {("X", "W"): xw})
    gh = stub.group("chrX")
    layout = [("Y", "+"), ("X", "+"), ("W", "+")]
    lengths = {"Y": 1, "X": 2, "W": 5}
    flip, ooo, tel = sc._guard_layout(layout, set(), {}, {"X": (True, False)},
                                      lengths=lengths, hic=gh)
    assert gh.excluded == {"X": "hic_absent"}
    assert tel == {}
    # without Hi-C, Y stays left out beyond X's telomere
    flip, ooo, tel = sc._guard_layout(layout, set(), {}, {"X": (True, False)}, lengths=lengths)
    assert tel == {"Y": "X"}


def test_scaffold_group_ragtag_path_with_hic(tmp_path, monkeypatch):
    """The path real runs take: RagTag's AGP read by
    ``_scaffold_from_ragtag_agp(hic=...)`` inside ``_scaffold_group``."""
    seqs = {"P": "A" * 30, "Q": "C" * 20, "R": "G" * 25}
    rag = tmp_path / "ragtag.scaffold.agp"
    rag.write_text("\n".join([
        "chr1_RagTag\t1\t30\t1\tW\tP\t1\t30\t+",
        "chr1_RagTag\t31\t130\t2\tU\t100\tscaffold\tyes\talign_genus",
        "chr1_RagTag\t131\t150\t3\tW\tQ\t1\t20\t+",
        "chr1_RagTag\t151\t250\t4\tU\t100\tscaffold\tyes\talign_genus",
        "chr1_RagTag\t251\t275\t5\tW\tR\t1\t25\t-",
    ]) + "\n")
    monkeypatch.setattr(sc, "_run_ragtag_scaffold", lambda *a, **k: rag)
    pq = hj.JoinScore("P:R", "Q:L", hj.VETO, 0, 0.0, 1.0, reason="hic_absent",
                      pulled=(True, False), left_rival=hj.Rival("R:R", 50, 20.0, 99.9))
    pr = hj.JoinScore("P:R", "R:R", hj.ACCEPT, 80, 40.0, 99.9)
    stub = _StubHic({"P": 30, "Q": 20, "R": 25}, {("P", "Q"): pq, ("P", "R"): pr})

    def run(**kw):
        return sc._scaffold_group(
            scaffold_name="chr1", ref_id="chr1", contig_names=["P", "Q", "R"],
            query_seqs=seqs, ref_seqs={"chr1": "A" * 100}, contig_orientations={},
            qr_ref_ranges={("P", "chr1"): (0, 30), ("Q", "chr1"): (30, 50),
                           ("R", "chr1"): (50, 75)},
            ref_norm_to_orig=None, have_ragtag=True, work_dir=tmp_path / "w", threads=1,
            gap_size=10, hic=stub, **kw)

    res = run()
    w = [ln.split("\t") for ln in res.agp_lines]
    assert [f[5] for f in w if f[4] == "W"] == ["P", "R"]        # Q left out
    gaps = [f for f in w if f[4] == "N"]
    assert len(gaps) == 1 and gaps[0][8] == sj.EVIDENCE_HIC      # _annotate_gaps
    assert res.hic_excluded == {"Q": "hic_absent"}
    assert [r[-1] for r in stub.rows] == ["left_out:Q", "joined"]  # committed

    # RagTag's scaffold is not used (here: forced to fail after the guard
    # recorded its rows): those rows are not committed, only the built-in
    # fallback's, which scores the same joins once
    stub.rows.clear()
    real = sc._scaffold_from_ragtag_agp

    def failing(*a, **k):
        out = real(*a, **k)
        return (None, []) + out[2:]

    monkeypatch.setattr(sc, "_scaffold_from_ragtag_agp", failing)
    res = run()
    assert res.scaffold_seq and res.hic_excluded == {"Q": "hic_absent"}
    assert [r[-1] for r in stub.rows] == ["left_out:Q", "joined"]


def test_builtin_scaffold_writes_linkage_evidence(asm):
    sh = asm[2]
    seqs = {"AX": "A" * 50, "AM": "C" * 40, "C": "G" * 30}
    ranges = {("AX", "chrA"): (0, 1), ("AM", "chrA"): (2, 3), ("C", "chrA"): (4, 5)}
    gh = sh.group("chrA")
    seq, agp, ooo, tel, flip = sc._builtin_scaffold(
        ["AX", "AM", "C"], seqs, {"AX": True}, ranges, "chrA", "chrA", 10, hic=gh)
    gaps = [ln.split("\t") for ln in agp if ln.split("\t")[4] == "N"]
    assert len(gaps) == 1 and gaps[0][8] == "align_genus;proximity_ligation"
    assert gh.excluded == {"C": hj.REASON_ABSENT}
    assert [ln.split("\t")[5] for ln in agp if ln.split("\t")[4] == "W"] == ["AX", "AM"]
    gh.commit()
    assert [r[-1] for r in sh.rows][-1] == "joined"


def test_render_without_hic_keeps_align_genus():
    seq, agp = sc._render_parts("s", [("W", "a", 1, 3, "+"), sc._GAP_PART, ("W", "b", 1, 2, "+")],
                                {"a": "AAA", "b": "CC"}, 5)
    assert seq == "AAANNNNNCC"
    assert agp[1].split("\t")[8] == "align_genus"


# ---------------------------------------------------------------------------
# Gaps
# ---------------------------------------------------------------------------
def test_gap_locks(asm):
    sh = asm[2]
    assert sh.gap_lock("B", B_GAP) == "hic_gap_supported"      # its sides are adjacent
    assert sh.gap_lock("AX", AX_GAP) == ""                      # 2 Mb missing between them
    cur = sj.ScaffoldHic("x", {"X": 3 * MB}, None, curator_join_gaps={"X": [(10, 110)]})
    assert cur.gap_lock("X", (10, 110)) == "curator_join_gap"
    assert cur.gap_lock("X", (500, 600)) == ""


def test_gap_lock_needs_a_near_complete_join(asm):
    # "supports" (>= 0.3 of the controls) is reached over a gap missing a
    # 50-100 kb fragment; only a count near the controls' median locks it
    sh = asm[2]
    gap = (5_000, 5_100)

    def ev(n):
        w = he.WindowEvidence(window=100_000, h=100_000, n=n, expected=100.0,
                              verdict=he.VERDICT_SUPPORTS)
        return {gap: he.PointEvidence(he.Point("B", 5_050, 5_050, 5_050, key=gap), [w],
                                      verdict=he.VERDICT_SUPPORTS)}

    orig = sh._gap_evidence
    try:
        sh._gap_evidence = lambda anchor: ev(50)
        assert sh.gap_lock("B", gap) == ""
        sh._gap_evidence = lambda anchor: ev(85)
        assert sh.gap_lock("B", gap) == "hic_gap_supported"
    finally:
        sh._gap_evidence = orig


def test_gap_fill_scored(asm):
    sh = asm[2]
    unplaced = {}
    chain, evidence = sc._hic_fill(sh, "AX", AX_GAP, [("AM", "+")], unplaced,
                                   sh.lengths)
    assert chain == [("AM", "+")] and not unplaced
    assert evidence == [sj.EVIDENCE_HIC, sj.EVIDENCE_HIC]
    # reversed, its ends face the wrong flanks: placed on the reference alone
    chain, evidence = sc._hic_fill(sh, "AX", AX_GAP, [("AM", "-")], unplaced, sh.lengths)
    assert chain == [("AM", "-")] and not unplaced
    assert evidence == [sj.EVIDENCE_REFERENCE, sj.EVIDENCE_REFERENCE]
    # a fragment whose end belongs elsewhere is not placed
    chain, evidence = sc._hic_fill(sh, "B", B_GAP, [("AM", "+")], unplaced, sh.lengths)
    assert chain == [] and unplaced == {"AM": hj.REASON_ABSENT}


def test_gap_fill_in_composite_parts(asm):
    """``_place_fragments_in_gaps`` writes the fill's evidence into the
    composite's gap parts."""
    sh = asm[2]
    blk = sc._RefBlock
    ref_blocks = {
        ("AX", "chrA"): [blk(0, 1_000_000, "+", 0, 1_000_000, 1_000_000),
                         blk(1_000_100, 2_000_100, "+", 3_000_000, 4_000_000, 1_000_000)],
        ("AM", "chrA"): [blk(0, 2_000_000, "+", 1_000_000, 3_000_000, 2_000_000)],
    }
    comps, placed, unplaced = sc._place_fragments_in_gaps(
        ["AX"], ["AM"], "chrA", {"AX": [AX_GAP]}, ref_blocks, sh.lengths, hic=sh)
    assert "AM" in placed and not unplaced
    gaps = [p for p in comps["AX"] if p[0] == "N"]
    assert [g[1] for g in gaps] == [sj.EVIDENCE_HIC, sj.EVIDENCE_HIC]


# ---------------------------------------------------------------------------
# Curator edits on the FASTA scaffolded
# ---------------------------------------------------------------------------
def test_curator_layout_edits_input_and_broken():
    lengths = {"X": 3 * MB, "Y": 2 * MB}
    edits = [ag.AgpEdit("curator_break", [("X", 3 * MB), ("Y", 0)], []),
             ag.AgpEdit("curator_join", [("X", 500_000), ("X", 500_100)], [],
                        start=500_000, end=500_100, obj="X")]
    br, jg = sj.curator_layout_edits(edits, lengths, None, 50_000)
    assert br == {frozenset({("X", "R"), ("Y", "L")})}
    assert jg == {"X": [(500_000, 500_100)]}
    pieces = [AgpPiece("X_1", "X", 0, 600_000), AgpPiece("X_2", "X", 600_000, 3 * MB),
              AgpPiece("Y", "Y", 0, 2 * MB)]
    plens = {"X_1": 600_000, "X_2": 2_400_000, "Y": 2 * MB}
    br, jg = sj.curator_layout_edits(edits, plens, pieces, 50_000)
    assert br == {frozenset({("X_2", "R"), ("Y", "L")})}
    assert jg == {"X_1": [(500_000, 500_100)]}


# ---------------------------------------------------------------------------
# Setup: the index of a broken assembly composes the break AGP
# ---------------------------------------------------------------------------
def test_prepare_broken_assembly(asm, records, tmp_path, monkeypatch):
    a, agp_path, _, _ = asm
    from dnadis.misjoin import hic as mh

    # B broken at its gap; the others whole
    rows = ["B_1\t1\t2000000\t1\tW\tB\t1\t2000000\t+",
            "B_2\t1\t2000000\t1\tW\tB\t2000101\t4000100\t+"]
    lens = {"B_1": 2 * MB, "B_2": 2 * MB}
    for o in ("AX", "AM", "C", "D", "E"):
        n = a.length(o)
        rows.append(f"{o}\t1\t{n}\t1\tW\t{o}\t1\t{n}\t+")
        lens[o] = n
    brk = tmp_path / "broken.agp"
    brk.write_text("\n".join(rows) + "\n")
    fa = tmp_path / "broken.fa"
    with open(fa, "w") as fh:
        for o, n in lens.items():
            fh.write(f">{o}\n{'A' * n}\n")
    bam = tmp_path / "x.bam"
    bam.write_bytes(b"stub")
    monkeypatch.setattr(mh, "bam_references", lambda path: dict(TRUTH))
    orig = hc.build_index
    monkeypatch.setattr(hc, "build_index", lambda b, lift, lengths, params, threads=4:
                        orig(None, lift, lengths, params, records=iter(records)))
    args = argparse.Namespace(hic=[f"x={bam}"], assembly_agp=[f"x={agp_path}"],
                              scaffold_break_agps={"x": brk}, threads=1,
                              misjoin_hic_min_mapq=10)
    sh = sj.prepare_scaffold_hic("x", fa, args, tmp_path / "work")
    assert sorted(sh.sc().ev.idx.names) == sorted(lens)
    assert (tmp_path / "work" / "hic" / "x.x.contacts.npz").exists()
    sh.sc().p = JP
    assert sh.join(("B_1", "+"), ("B_2", "+")).verdict == hj.ACCEPT
    # without --hic or --assembly-agp for the assembly: nothing
    assert sj.prepare_scaffold_hic("y", fa, args, tmp_path / "work") is None
    args.no_hic = True
    assert sj.prepare_scaffold_hic("x", fa, args, tmp_path / "work") is None


def test_prepare_curated_agp_through_baseline(asm, records, tmp_path, monkeypatch):
    # pretext-to-asm output that keeps every YaHS name (nothing painted): the
    # curated objects have the YaHS scaffolds as components, and only the
    # baseline (YaHS) AGP reaches the contigs the BAM is aligned to
    a, agp_path, _, _ = asm
    from dnadis.misjoin import hic as mh

    cur = tmp_path / "cur.agp"
    cur.write_text("".join(f"{o}\t1\t{a.length(o)}\t1\tW\t{o}\t1\t{a.length(o)}\t+\n"
                           for o in a.objects))
    fa = tmp_path / "in.fa"
    fa.write_text("".join(f">{o}\n{'A' * a.length(o)}\n" for o in a.objects))
    bam = tmp_path / "x.bam"
    bam.write_bytes(b"stub")
    monkeypatch.setattr(mh, "bam_references", lambda path: dict(TRUTH))
    orig = hc.build_index
    built = []

    def build(b, lift, lengths, params, threads=4):
        built.append(lift)
        return orig(None, lift, lengths, params, records=iter(records))

    monkeypatch.setattr(hc, "build_index", build)
    args = argparse.Namespace(hic=[f"x={bam}"], assembly_agp=[f"x={cur}"],
                              assembly_agp_baseline=[f"x={agp_path}"], threads=1,
                              misjoin_hic_min_mapq=10)
    sh = sj.prepare_scaffold_hic("x", fa, args, tmp_path / "work")
    assert not built                              # built when first scored
    sh.sc()
    assert len(built[0].kstart) > 0               # the lift reaches the contigs
    assert not sh.curator_breaks and not sh.curator_join_gaps
    sh.sc().p = JP
    assert sh.join(("AX", "-"), ("AM", "+")).verdict == hj.ACCEPT
    # the cache key is the assessment's: same AGPs in the same order
    inp = mh.HicInputs(bam=bam, agp=cur, baseline=agp_path)
    _, sha1s = mh.make_lift(dict(TRUTH), a.lengths(), inp, mh.lift_agps(mh.read_agps(inp)))
    rec = json.loads((tmp_path / "work" / "hic" / "x.x.contacts.npz.json").read_text())
    assert rec["agps"] == sha1s


def test_assessed_order(tmp_path):
    d = tmp_path / "x"
    d.mkdir()
    (d / "x.contig_summary.tsv").write_text(
        "contig\toriginal_name\tlength\nchr1A\tb\t20\nchr2A\ta\t10\n")
    got = sj.assessed_order(tmp_path, "x", {"a": 10, "b": 20})
    assert list(got) == ["b", "a"]
    # other sequences (a broken FASTA): as given
    assert list(sj.assessed_order(tmp_path, "x", {"a": 10, "c": 5})) == ["a", "c"]
    assert list(sj.assessed_order(tmp_path, "y", {"a": 10})) == ["a"]


def test_write_join_rows(tmp_path):
    js = hj.JoinScore("a:R", "b:L", hj.ACCEPT, 120, 14.2, 99.5,
                      left_rival=hj.Rival("b:L", 120, 14.2, 99.5))
    p = tmp_path / "j.tsv"
    assert hj.write_join_rows([hj.join_row("chr1", "join", js, "joined")], p) == 1
    head, row = p.read_text().splitlines()
    assert head.split("\t") == hj.JOIN_COLUMNS
    assert row.split("\t") == ["chr1", "join", "a:R", "b:L", "accept", "", "", "120", "14.20",
                               "99.5", "b:L:120:14.20", "", "", "", "", "", "joined"]
    js.bins, js.power = 4, hj.Power(3, 250.0, 210.0, 1e-40, 30)
    js.verdict, js.reason = hj.VETO, hj.REASON_ABSENT
    row = hj.join_row("chr1", "join", js, "left_out:b")
    assert row[6] == "4" and row[12:16] == ["3", "250.0", "210.0", "1e-40"]


# ---------------------------------------------------------------------------
# Broken assemblies: the lift to the break AGP's pieces
# ---------------------------------------------------------------------------
def _break_agp(tmp_path):
    p = tmp_path / "brk.agp"
    p.write_text("c1\t1\t3000000\t1\tW\tc1\t1\t3000000\t+\n"
                 "c2_1\t1\t2000000\t1\tW\tc2\t1\t2000000\t+\n"
                 "c2_2\t1\t2000000\t1\tW\tc2\t2000001\t4000000\t+\n")
    return ag.read_agp(p), {"c1": 3 * MB, "c2_1": 2 * MB, "c2_2": 2 * MB}


def test_break_lift_identity_needs_the_contig_length(tmp_path, caplog):
    from dnadis.misjoin import hic as mh

    top, lens = _break_agp(tmp_path)
    contigs = {"c1": 3 * MB, "c2": 4 * MB}
    # c2 in the BAM under its own name but longer: not the same sequence
    lift, sha1s = sj.break_lift(top, {"c1": 3 * MB, "c2": 5 * MB}, lens, mh.HicInputs(), {},
                                contigs)
    assert sha1s == [top.sha1]
    obj, pos = lift.lift(np.array([0, 1]), np.array([10, 2_500_000]))
    assert list(obj) == [0, -1]
    assert "no Hi-C contacts" in caplog.text and "c2" in caplog.text
    # at its length, c2's second half lifts to c2_2
    lift, _ = sj.break_lift(top, {"c1": 3 * MB, "c2": 4 * MB}, lens, mh.HicInputs(), {},
                            contigs)
    obj, pos = lift.lift(np.array([1]), np.array([2_500_000]))
    assert list(obj) == [2] and list(pos) == [500_000]


def test_break_lift_refuses_a_contig_missing_from_the_lift_agp(tmp_path, caplog):
    from dnadis.misjoin import hic as mh

    top, lens = _break_agp(tmp_path)
    yahs = tmp_path / "yahs.agp"
    yahs.write_text("c1\t1\t3000000\t1\tW\tctg1\t1\t3000000\t+\n")
    agps = {"agp": ag.read_agp(yahs)}
    with pytest.raises(ValueError, match="no object for 1 input contigs"):
        sj.break_lift(top, {"ctg1": 3 * MB, "ctg2": 4 * MB}, lens, mh.HicInputs(), agps,
                      {"c1": 3 * MB, "c2": 4 * MB})
    # every contig mapped, one leaf not in the BAM: counted without it, with a warning
    yahs.write_text("c1\t1\t3000000\t1\tW\tctg1\t1\t3000000\t+\n"
                    "c2\t1\t4000000\t1\tW\tctgX\t1\t4000000\t+\n")
    agps = {"agp": ag.read_agp(yahs)}
    lift, sha1s = sj.break_lift(top, {"ctg1": 3 * MB, "ctg2": 4 * MB}, lens, mh.HicInputs(),
                                agps, {"c1": 3 * MB, "c2": 4 * MB})
    assert sha1s == [top.sha1, agps["agp"].sha1]
    assert "not references of the Hi-C BAM" in caplog.text and "ctgX" in caplog.text


def test_input_contig_lengths(tmp_path):
    top, _ = _break_agp(tmp_path)
    assert sj.input_contig_lengths(top, None, "x") == {"c1": 3 * MB, "c2": 4 * MB}
    d = tmp_path / "res" / "x"
    d.mkdir(parents=True)
    (d / "x.contig_summary.tsv").write_text("contig\toriginal_name\tlength\n"
                                            "chr1\tc2\t4100000\n")
    assert sj.input_contig_lengths(top, tmp_path / "res", "x") == {"c1": 3 * MB,
                                                                    "c2": 4_100_000}


def test_scorer_is_built_on_first_use_and_a_failure_leaves_the_reference(caplog):
    calls = []

    def fail():
        calls.append(1)
        raise OSError("cluster job failed")

    sh = sj.ScaffoldHic("x", {"A": 3 * MB, "B": 3 * MB}, build=fail)
    assert not calls                                   # nothing scored yet
    js = sh.join(("A", "+"), ("B", "+"))
    assert js.verdict == hj.UNINFORMATIVE and js.reason == "no_hic"
    assert sh.gap_lock("A", (10, 20)) == ""
    assert calls == [1] and "cluster job failed" in caplog.text


def test_ordered_rows_by_scaffold_keep_each_scaffolds_order():
    sh = sj.ScaffoldHic("x", {})
    sh.add_rows([["chr10A", "join", "a", "1"], ["chr10A", "join", "b", "2"]])
    sh.add_rows([["scaffold_3", "gap_fill", "c", "3"]])
    sh.add_rows([["chr2A", "join", "d", "4"], ["chr2A", "join", "e", "0"]])
    assert [r[2] for r in sh.ordered_rows()] == ["d", "e", "a", "b", "c"]


def test_write_scaffold_joins_removes_a_stale_table(tmp_path):
    path = tmp_path / "x.scaffold_joins.tsv"
    sh = sj.ScaffoldHic("x", {})
    sh.add_rows([["chr1", "join", "a:R", "b:L", "accept", "", "5", "9.00", "99.0", "", "",
                  "joined"]])
    assert sj.write_scaffold_joins(sh, path) == 1 and path.exists()
    # a --no-hic rerun, or one whose Hi-C setup failed
    assert sj.write_scaffold_joins(None, path) is None
    assert not path.exists()
    assert sj.write_scaffold_joins(None, path) is None
