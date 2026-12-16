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
JP = hj.JoinParams(accept_percentile=95.0)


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
    assert js.verdict == hj.VETO and js.reason == "hic_other_partner"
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
                        reason="hic_orientation")
    assert hj.orientation_rival(weak) == (weak.right_rival, "s26")


def test_unlinked_ends_reference_only(asm):
    js = asm[2].join(("C", "+"), ("D", "+"))
    assert js.verdict == hj.REFERENCE
    assert js.oe < 2 and not any(js.pulled)


def test_short_or_missing_sequence_uninformative(asm):
    sh = asm[2]
    js = sh.join(("C", "+"), ("tiny", "+"))
    assert js.verdict == hj.UNINFORMATIVE and js.reason == "short_end"
    assert sh.scorer.end("C", "L") == hj.Stretch("C", 0, 1 * MB, "C:L")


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
    assert gh.excluded == {"C": "hic_other_partner"}
    assert not flip and not ooo and not tel
    assert gh.rows[0][-1] == "left_out:C"


def test_choose_out_shorter_without_rival_in_layout():
    js = hj.JoinScore("a:R", "b:L", hj.VETO, pulled=(True, False),
                      left_rival=hj.Rival("z:L", 50, 9.0, 99.0))
    assert sj.choose_out(js, "a", "b", {"a", "b"}, {"a": 5, "b": 3}) == "b"
    assert sj.choose_out(js, "a", "b", {"a", "b", "z"}, {"a": 5, "b": 9}) == "b"
    js.pulled = (True, True)
    assert sj.choose_out(js, "a", "b", {"a", "b", "z"}, {"a": 5, "b": 9}) == "a"


def test_builtin_scaffold_writes_linkage_evidence(asm):
    sh = asm[2]
    seqs = {"AX": "A" * 50, "AM": "C" * 40, "C": "G" * 30}
    ranges = {("AX", "chrA"): (0, 1), ("AM", "chrA"): (2, 3), ("C", "chrA"): (4, 5)}
    gh = sh.group("chrA")
    seq, agp, ooo, tel, flip = sc._builtin_scaffold(
        ["AX", "AM", "C"], seqs, {"AX": True}, ranges, "chrA", "chrA", 10, hic=gh)
    gaps = [ln.split("\t") for ln in agp if ln.split("\t")[4] == "N"]
    assert len(gaps) == 1 and gaps[0][8] == "align_genus;proximity_ligation"
    assert gh.excluded == {"C": "hic_other_partner"}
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
    assert chain == [] and unplaced == {"AM": "hic_other_partner"}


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
    assert sorted(sh.scorer.ev.idx.names) == sorted(lens)
    assert (tmp_path / "work" / "hic" / "x.x.contacts.npz").exists()
    sh.scorer.p = JP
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
    assert len(built[0].kstart) > 0               # the lift reaches the contigs
    assert not sh.curator_breaks and not sh.curator_join_gaps
    sh.scorer.p = JP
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
    assert row.split("\t") == ["chr1", "join", "a:R", "b:L", "accept", "", "120", "14.20",
                               "99.5", "b:L:120:14.20", "", "joined"]
