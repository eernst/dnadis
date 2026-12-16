"""Rules that apply Hi-C and AGP evidence to misjoin calls (misjoin/hic.py)."""
import pytest

from dnadis.hic import agp as ag
from dnadis.hic import evidence as he
from dnadis.misjoin import hic as mh
from dnadis.misjoin import identify as idf
from dnadis.misjoin.junctions import Junction, Side


def _side(ref, qs, qe):
    return Side(ref, "A", 0, "+", qe - qs, qs, qe, 0, qe - qs)


def _jc(call="misjoin", action="break", flags=(), verdicts=("contradicts",), pos=200_000,
        kind="single"):
    j = Junction("c1", 400_000, 1, _side("chr1A", 0, 199_000), _side("chr2A", 201_000, 400_000),
                 199_000, 201_000)
    lo, hi = (pos, pos + 100) if kind == "scaffold_gap" else (pos, pos)
    jc = idf.JunctionCall("asm", j, call, action, "medium", [idf.Break(pos, lo, hi, kind)])
    jc.flags = list(flags)
    jc.hic = [None if v is None else he.PointEvidence(he.Point("c1", pos, 1, 1), [], verdict=v)
              for v in verdicts]
    return jc


def test_junction_verdict():
    E = lambda v: he.PointEvidence(he.Point("c", 0, 0, 0), [], verdict=v)
    assert mh.junction_verdict([]) == ""
    assert mh.junction_verdict([None]) == ""
    assert mh.junction_verdict([E("contradicts"), E("contradicts")]) == "contradicts"
    # a break interval with two ends: one supported end supports the join
    assert mh.junction_verdict([E("contradicts"), E("supports")]) == "supports"
    assert mh.junction_verdict([E("contradicts"), None]) == "uninformative"
    assert mh.junction_verdict([E("uninformative")]) == "uninformative"


def test_contradicting_hic_confirms_sister_break():
    jc = _jc()
    mh.apply_hic(jc)
    assert (jc.action, jc.confidence) == ("break", "high")
    assert "hic_contradicts" in jc.flags
    # apply_read_power leaves a Hi-C-confirmed break at high
    idf.apply_read_power(jc, True, idf.IdentifyParams())
    assert jc.confidence == "high"


def test_contradicting_hic_lifts_sister_precautions():
    jc = _jc(action="review", flags=("sparse_sides",))
    mh.apply_hic(jc)
    assert (jc.action, jc.confidence) == ("break", "high")
    # not when reads show the joined sequence
    jc = _jc(action="review", flags=("sparse_sides", "reads_span"))
    mh.apply_hic(jc)
    assert jc.action == "review"


def test_scaffold_gap_that_sisters_and_hic_contradict_breaks_by_default():
    jc = _jc(action="review", flags=("scaffold_gap",), kind="scaffold_gap")
    mh.apply_hic(jc)
    assert (jc.action, jc.confidence) == ("break", "high")
    # a Hi-C-confirmed gap break escapes the medium cap of apply_read_power
    idf.apply_read_power(jc, False, idf.IdentifyParams())
    assert jc.confidence == "high"
    # with --break-scaffold-gaps the sisters' break is already there
    jc = _jc(action="break", flags=("scaffold_gap",), kind="scaffold_gap")
    mh.apply_hic(jc)
    assert (jc.action, jc.confidence) == ("break", "high")


def test_keep_scaffold_gaps_keeps_hic_contradicted_gaps():
    jc = _jc(action="review", flags=("scaffold_gap",), kind="scaffold_gap")
    mh.apply_hic(jc, keep_scaffold_gaps=True)
    assert jc.action == "review" and "hic_contradicts" in jc.flags
    with pytest.raises(ValueError, match="exclude each other"):
        idf.check_params(idf.IdentifyParams(break_scaffold_gaps=True, keep_scaffold_gaps=True))


def test_scaffold_gap_without_hic_power_is_unchanged():
    # no Hi-C, or an uninformative verdict: the sisters' review stands
    for verdicts in ((), ("uninformative",)):
        jc = _jc(action="review", flags=("scaffold_gap",), kind="scaffold_gap", verdicts=verdicts)
        mh.apply_hic(jc)
        assert jc.action == "review"


def test_supporting_hic_never_breaks():
    jc = _jc(verdicts=("supports",))
    mh.apply_hic(jc)
    assert (jc.action, jc.confidence) == ("review", "low") and "hic_supports" in jc.flags
    jc = _jc(verdicts=("supports",), flags=("reads_span",))
    mh.apply_hic(jc)
    assert jc.action == "keep"


def test_uninformative_hic_changes_nothing():
    jc = _jc(action="break", verdicts=("uninformative",))
    mh.apply_hic(jc)
    assert (jc.action, jc.confidence) == ("break", "medium")
    assert jc.flags == ["hic_uninformative"]
    jc = _jc(verdicts=())
    mh.apply_hic(jc)
    assert jc.flags == []


def test_contradicted_kept_join_goes_to_review():
    jc = _jc(call="sister_supported", action="keep")
    mh.apply_hic(jc)
    assert (jc.action, jc.confidence) == ("review", "low")
    # a review call other than a misjoin is only flagged
    jc = _jc(call="ambiguous", action="review")
    mh.apply_hic(jc)
    assert jc.action == "review" and "hic_contradicts" in jc.flags


def test_curator_join_never_broken():
    ah = mh.AssemblyHic("asm", {"c1": 400_000}, curator_joins={"c1": [(199_950, 200_050)]})
    jc = _jc()
    mh.apply_hic(jc)
    mh.apply_curator(jc, ah, tol=2_000)
    assert (jc.action, jc.confidence, jc.agp_edit) == ("keep", "high", "curator_join")
    assert "curator_join_contradicted" in jc.flags
    row = idf.call_rows(jc)[0]
    assert row["agp_edit"] == "curator_join"
    # a curator join elsewhere on the contig leaves the call alone
    far = mh.AssemblyHic("asm", {"c1": 400_000}, curator_joins={"c1": [(50_000, 50_100)]})
    jc = _jc()
    mh.apply_curator(jc, far, tol=2_000)
    assert jc.action == "break" and not jc.agp_edit


def test_curator_join_at_scaffold_gap_exempt_from_default_gap_break(caplog):
    # a PretextView join (in --assembly-agp, not in the baseline) that sisters
    # and Hi-C both contradict: the default gap break gives way to the curator
    ah = mh.AssemblyHic("asm", {"c1": 400_000}, curator_joins={"c1": [(200_000, 200_100)]})
    jc = _jc(action="review", flags=("scaffold_gap",), kind="scaffold_gap")
    mh.apply_hic(jc)
    idf.apply_read_power(jc, False, idf.IdentifyParams())
    assert (jc.action, jc.confidence) == ("break", "high")
    with caplog.at_level("WARNING"):
        mh.apply_curator(jc, ah, tol=2_000)
    assert (jc.action, jc.confidence, jc.agp_edit) == ("keep", "high", "curator_join")
    assert {"hic_contradicts", "curator_join", "curator_join_contradicted"} <= set(jc.flags)
    assert "sisters contradict a curator join" in caplog.text


def test_curator_break_reported():
    edit = ag.AgpEdit("curator_break", (("c1", 200_000),), (), "baseline_join", 0, 0, "c1")
    ah = mh.AssemblyHic("asm", {"c1": 400_000}, edits=[edit])
    jc = _jc()
    mh.mark_curator_breaks(jc, ah, tol=2_000)
    assert jc.agp_edit == "curator_break" and jc.action == "break"


def test_misjoin_columns_cover_values():
    jc = _jc()
    w = he.HicParams().windows
    assert set(mh.misjoin_values(jc, 0, w)) == set(mh.misjoin_columns(w))
    assert set(mh.misjoin_columns(w)) <= set(idf.COLUMNS)


def test_repeated_name_for_a_hic_input_is_refused():
    from dnadis.misjoin import cli as mc
    assert mc._name_path_pairs(["X=a.bam", "X=a.bam"], "hic") == {"X": mc.Path("a.bam")}
    with pytest.raises(SystemExit, match="X twice"):
        mc._name_path_pairs(["X=a.bam", "X=b.bam"], "hic")


def test_curated_agp_with_yahs_names_lifts_to_contigs(tmp_path):
    # pretext-to-asm output: chr1 from scaffold_1, scaffold_2 left alone and
    # keeping its YaHS name; the BAM is aligned to the YaHS contigs
    yahs = tmp_path / "yahs.agp"
    yahs.write_text("scaffold_1\t1\t100\t1\tW\tctgA\t1\t100\t+\n"
                    "scaffold_1\t101\t200\t2\tU\t100\tscaffold\tyes\tproximity_ligation\n"
                    "scaffold_1\t201\t300\t3\tW\tctgB\t1\t100\t+\n"
                    "scaffold_2\t1\t50\t1\tW\tctgC\t1\t50\t+\n")
    cur = tmp_path / "cur.agp"
    cur.write_text("chr1\t1\t300\t1\tW\tscaffold_1\t1\t300\t+\n"
                   "scaffold_2\t1\t50\t1\tW\tscaffold_2\t1\t50\t+\n")
    inp = mh.HicInputs(agp=cur, baseline=yahs)
    agps = mh.read_agps(inp)
    assert list(agps) == ["agp", "baseline"]
    resolved, base = mh.resolved_for_edits(agps)
    assert ag.curator_edits(resolved, base, 50) == []      # nothing curated
    refs = {"ctgA": 100, "ctgB": 100, "ctgC": 50}
    lift, sha1s = mh.make_lift(refs, {"chr1": 300, "scaffold_2": 50}, inp, mh.lift_agps(agps))
    assert len(lift.kstart) == 3 and sha1s == [agps["agp"].sha1, agps["baseline"].sha1]
