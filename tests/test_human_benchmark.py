"""Human-assembly benchmark (benchmarks/human/).

Unit tests of the evaluator run everywhere. The integration test scores a
finished run of ``benchmarks/human/run_dnadis.sh`` (inputs from
``fetch_data.sh``): set ``DNADIS_HUMAN_RESULTS`` to its output directory.
No test downloads data or runs dnadis on the human assemblies.
"""
from __future__ import annotations

import importlib.util
import os
import sys
import warnings
from pathlib import Path

import pytest

_EVAL_PATH = Path(__file__).resolve().parents[1] / "benchmarks" / "human" / "evaluate.py"
_spec = importlib.util.spec_from_file_location("human_benchmark_evaluate", _EVAL_PATH)
ev = importlib.util.module_from_spec(_spec)
sys.modules[_spec.name] = ev  # dataclasses look the module up by name
_spec.loader.exec_module(ev)

INV_HEADER = ("id\tquery\tchrom\tcoord_system\tstart\tend\ttype\tsize_bp\texpected\t"
              "check\tverified\tsource\tnotes\n")
CS_HEADER = "contig\toriginal_name\tclassification\tassigned_ref_id\n"
RE_HEADER = ("contig\toriginal_name\tassigned_ref_id\trearrangement_type\tpartner_ref_id\t"
             "query_start\tquery_end\tref_start\tref_end\tspan_bp\tstrand\tconfidence\n")
CC_HEADER = "ref_id\tassembly\tn_copies\tstate\n"


def _write(path: Path, header: str, rows) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(header + "".join("\t".join(map(str, r)) + "\n" for r in rows))


def _inv(tmp_path: Path, rows) -> list:
    p = tmp_path / "inv.tsv"
    _write(p, INV_HEADER, [list(r) + ["src", ""] for r in rows])
    return ev.read_inventory(p)


@pytest.fixture
def results(tmp_path: Path) -> Path:
    res = tmp_path / "res"
    _write(res / "qa" / "qa.contig_summary.tsv", CS_HEADER, [
        ("chr8", "chr8", "chrom_assigned", "chr8"),
        ("chrM", "chrM", "organelle_complete", ""),
        ("x1", "chr1_KI270706v1_random", "debris", ""),
        ("x2", "chr1_KI270707v1_random", "chrom_fragment", "chr1"),
    ])
    _write(res / "qa" / "qa.rearrangements.tsv", RE_HEADER, [
        ("chr8", "chr8", "chr8", "inversion", "", 7_000_000, 11_000_000,
         7_200_000, 11_300_000, 4_000_000, "-", "high"),
        ("chr8", "chr8", "chr8", "translocation", "chr4", 50_000_000, 50_200_000,
         1_000_000, 1_200_000, 200_000, "+", "medium"),
    ])
    _write(res / "qb" / "qb.contig_summary.tsv", CS_HEADER, [("chr1", "chr1", "chrom_assigned", "chr1")])
    _write(res / "comparison_chromosome_completeness.tsv", CC_HEADER,
           [(f"chr{i}", "qb", 1, "T2T") for i in range(1, 23)]
           + [("chrX", "qb", 1, "T2T"), ("chrY", "qb", 0, "absent"),
              ("chr1", "qa", 2, "gapped")])
    return res


def test_inversion_matched_by_ref_and_query_coords(tmp_path, results):
    inv = _inv(tmp_path, [
        ("ref", "qa", "chr8", "ref", 7_370_000, 11_680_000, "inversion", 0, "inversion", "scored", "yes"),
        ("qry", "qa", "chr8", "query", 7_100_000, 10_900_000, "inversion", 0, "inversion", "scored", "yes"),
        ("far", "qa", "chr8", "ref", 40_000_000, 41_000_000, "inversion", 0, "inversion", "scored", "yes"),
        ("other_chr", "qa", "chr9", "ref", 7_370_000, 11_680_000, "inversion", 0, "inversion", "scored", "yes"),
    ])
    status = {o.exp.id: o.status for o in ev.evaluate(results, inv)}
    assert status == {"ref": "pass", "qry": "pass", "far": "fail", "other_chr": "fail"}


def test_overlap_is_reciprocal(tmp_path, results):
    # The 4.1 Mb call (ref chr8:7.2-11.3 Mb) lies inside a 20 Mb expected
    # interval: the overlap is all of the call but a fifth of the interval, so
    # it does not match. Nor does an interval overlapping the call by 10%.
    inv = _inv(tmp_path, [
        ("inside", "qa", "chr8", "ref", 1_000_000, 21_000_000, "inversion", 0, "inversion", "scored", "yes"),
        ("edge", "qa", "chr8", "ref", 10_900_000, 15_000_000, "inversion", 0, "inversion", "scored", "yes"),
        ("small", "qa", "chr8", "ref", 9_000_000, 9_100_000, "inversion", 0, "inversion", "scored", "yes"),
    ])
    status = {o.exp.id: o.status for o in ev.evaluate(results, inv)}
    assert status == {"inside": "fail", "edge": "fail", "small": "fail"}


def test_low_inversion_call_does_not_match(tmp_path, results):
    """Recall counts only medium/high calls, like the false-positive list."""
    rearr = results / "qa" / "qa.rearrangements.tsv"
    rearr.write_text(rearr.read_text().replace("\thigh\n", "\tlow\n"))
    inv = _inv(tmp_path, [
        ("ref", "qa", "chr8", "ref", 7_370_000, 11_680_000, "inversion", 0, "inversion", "scored", "yes"),
    ])
    [o] = ev.evaluate(results, inv)
    assert o.status == "fail"


def test_newest_completeness_table_is_read(tmp_path, results, capsys):
    """An older table from another comparison name sorts first by name but
    is not read; the choice is reported."""
    old = results / "alt_chromosome_completeness.tsv"
    _write(old, CC_HEADER, [("chr1", "qa", 1, "single")])
    os.utime(old, (1, 1))
    inv = _inv(tmp_path, [("copies", "qa", "chr1", "ref", "", "", "chromosome", 0, "copies:2", "hard", "yes")])
    [o] = ev.evaluate(results, inv)
    assert o.status == "pass"
    assert "comparison_chromosome_completeness.tsv" in capsys.readouterr().err


def test_report_keeps_zero_start_and_recall_by_kind(tmp_path, results):
    inv = _inv(tmp_path, [
        ("par", "qa", "chr8", "ref", 0, 1_000, "par", 0, "no_call", "info", "yes"),
        ("inv8", "qa", "chr8", "ref", 7_370_000, 11_680_000, "inversion", 0, "inversion", "scored", "yes"),
        ("far", "qa", "chr8", "ref", 40_000_000, 41_000_000, "inversion", 0, "inversion", "scored", "yes"),
        ("mito", "qa", "chrM", "query", "", "", "organelle", 0, "class:organelle_complete", "scored", "yes"),
    ])
    outcomes = ev.evaluate(results, inv)
    ev.write_report(outcomes, tmp_path / "r.tsv")
    par = (tmp_path / "r.tsv").read_text().splitlines()[1].split("\t")
    assert par[3:5] == ["0", "1000"]
    assert ev.recall(outcomes) == {"qa": (1, 2)}
    assert ev.recall(outcomes, "class") == {"qa": (1, 1)}
    assert "scored found: class 1/1, inversion 1/2" in ev.summarize(outcomes)


def test_translocation_coords_are_on_the_partner(tmp_path, results):
    # The chr8 contig's translocation has ref coords chr4:1.0-1.2 Mb, so it
    # touches a chr4 region and not chr8:1.0-1.2 Mb.
    inv = _inv(tmp_path, [
        ("on_assigned", "qa", "chr8", "ref", 1_000_000, 1_200_000, "par", 0, "no_call", "hard", "yes"),
        ("on_partner", "qa", "chr4", "ref", 1_000_000, 1_200_000, "par", 0, "no_call", "hard", "yes"),
    ])
    status = {o.exp.id: o.status for o in ev.evaluate(results, inv)}
    assert status == {"on_assigned": "pass", "on_partner": "fail"}


def test_no_call_region_and_whole_query(tmp_path, results):
    inv = _inv(tmp_path, [
        ("quiet", "qa", "chr8", "ref", 20_000_000, 30_000_000, "rdna_model", 0, "no_call", "hard", "yes"),
        ("noisy", "qa", "chr4", "ref", 1_100_000, 1_150_000, "par", 0, "no_call", "hard", "yes"),
        ("neg_qa", "qa", "*", "ref", "", "", "negative_control", 0, "no_call", "hard", "yes"),
        ("neg_qb", "qb", "*", "ref", "", "", "negative_control", 0, "no_call", "hard", "yes"),
    ])
    status = {o.exp.id: o.status for o in ev.evaluate(results, inv)}
    assert status == {"quiet": "pass", "noisy": "fail", "neg_qa": "fail", "neg_qb": "pass"}


def test_completeness_and_class(tmp_path, results):
    inv = _inv(tmp_path, [
        ("t2t", "qb", "autosomes,chrX", "ref", "", "", "chromosome", 0, "state:T2T", "hard", "yes"),
        ("noY", "qb", "chrY", "ref", "", "", "absent_chromosome", 0, "state:absent", "hard", "yes"),
        ("copies", "qa", "chr1", "ref", "", "", "chromosome", 0, "copies:2", "hard", "yes"),
        ("missing", "qa", "chr2", "ref", "", "", "chromosome", 0, "copies:2", "hard", "yes"),
        ("mito", "qa", "chrM", "query", "", "", "organelle", 0, "class:organelle_complete", "hard", "yes"),
        ("randoms", "qa", "chr*_random", "query", "", "", "unplaced", 0, "not_class:chrom_assigned", "hard", "yes"),
        ("frag", "qa", "chr*_random", "query", "", "", "unplaced", 0, "not_class:chrom_fragment", "info", "yes"),
        ("doc", "qa", "chr9", "ref", 1, 2, "satellite", 0, "none", "info", "no"),
    ])
    out = {o.exp.id: o for o in ev.evaluate(results, inv)}
    assert {k: o.status for k, o in out.items()} == {
        "t2t": "pass", "noY": "pass", "copies": "pass", "missing": "fail",
        "mito": "pass", "randoms": "pass", "frag": "fail", "doc": "not_scored",
    }
    assert out["missing"].observed == "chr2=missing"


def test_missing_query_fails(tmp_path, results):
    inv = _inv(tmp_path, [("gone", "qz", "*", "ref", "", "", "negative_control", 0, "no_call", "hard", "yes")])
    [o] = ev.evaluate(results, inv)
    assert (o.status, o.observed) == ("fail", "query results missing")


def test_cli_writes_report_and_unmatched(tmp_path, results):
    inv_path = tmp_path / "inv.tsv"
    _write(inv_path, INV_HEADER, [
        ("inv8", "qa", "chr8", "ref", 7_370_000, 11_680_000, "inversion", 0, "inversion", "scored", "yes", "s", ""),
        ("neg", "qb", "*", "ref", "", "", "negative_control", 0, "no_call", "hard", "yes", "s", ""),
    ])
    rc = ev.main([str(results), "--inventory", str(inv_path), "--out", str(tmp_path / "o")])
    assert rc == 0
    report = (tmp_path / "o" / "benchmark_report.tsv").read_text().splitlines()
    assert len(report) == 3
    unmatched = (tmp_path / "o" / "unmatched_calls.tsv").read_text().splitlines()
    assert len(unmatched) == 2 and "translocation" in unmatched[1]


def test_calls_in_unscored_regions_stay_unmatched(tmp_path, results):
    """A call inside a none/no_call row is still a candidate false positive."""
    inv = _inv(tmp_path, [
        ("inv8", "qa", "chr8", "ref", 7_370_000, 11_680_000, "inversion", 0, "inversion", "scored", "yes"),
        ("dup4", "qa", "chr4", "ref", 900_000, 1_300_000, "false_duplication", 0, "none", "info", "yes"),
    ])
    res = ev.read_results(results, ["qa"])
    extra = ev.unmatched_calls(inv, res)
    assert [c["rearrangement_type"] for _, c in extra] == ["translocation"]


SG_HEADER = "contig\toriginal_name\tclassification\tassigned_ref_id\tquery_subgenome\tseq_identity_vs_ref\n"


def _hybrid(tmp_path: Path, rows, calls=()) -> Path:
    res = tmp_path / "hyb"
    _write(res / "h" / "h.contig_summary.tsv", SG_HEADER, rows)
    if calls:
        _write(res / "h" / "h.rearrangements.tsv", RE_HEADER, calls)
    return res


def test_subgenome_sets_follow_name_prefix(tmp_path):
    res = _hybrid(tmp_path, [
        ("chr1_s1", "hsa_chr1_MATERNAL", "chrom_assigned", "chr1", "s1", 0.997),
        ("chr1_s2", "ptr_chr1_hap1_hsa1", "chrom_assigned", "chr1", "s2", 0.986),
        ("chr2_s2_p1", "ptr_chr12_hap1_hsa2a", "chrom_assigned", "chr2", "s2", 0.985),
        ("chr2_s1", "hsa_chr2_MATERNAL", "chrom_assigned", "chr2", "s2", 0.997),
        ("chrX", "hsa_chrX_MATERNAL", "chrom_assigned", "chrX", "", 0.998),
        ("contig_1", "hsa_chrM", "organelle_complete", "", "", ""),
    ])
    inv = _inv(tmp_path, [
        ("sg1", "h", "chr1", "ref", "", "", "subgenome", 0, "subgenome:hsa_=s1,ptr_=s2", "scored", "yes"),
        ("sg2", "h", "chr2", "ref", "", "", "subgenome", 0, "subgenome:hsa_=s1,ptr_=s2", "scored", "yes"),
        ("none_x", "h", "chrX", "ref", "", "", "subgenome", 0, "subgenome:none", "hard", "yes"),
        ("none_1", "h", "chr1", "ref", "", "", "subgenome", 0, "subgenome:none", "hard", "yes"),
        ("empty", "h", "chr3", "ref", "", "", "subgenome", 0, "subgenome:none", "hard", "yes"),
        ("all", "h", "*", "ref", "", "", "subgenome", 0, "subgenome:hsa_=s1,ptr_=s2", "scored", "yes"),
    ])
    out = {o.exp.id: o for o in ev.evaluate(res, inv)}
    assert {k: o.status for k, o in out.items()} == {
        "sg1": "pass", "sg2": "fail", "none_x": "pass", "none_1": "fail", "empty": "fail",
        "all": "fail"}
    assert "hsa_chrX_MATERNAL(chrX)=none" in out["all"].observed
    assert out["sg1"].observed == "s1:1, s2:1"
    assert out["sg2"].observed == "hsa_chr2_MATERNAL(chr2)=s2@0.997"


def test_malformed_subgenome_spec_is_an_error(tmp_path):
    res = _hybrid(tmp_path, [("c", "hsa_chr1", "chrom_assigned", "chr1", "", 0.997)])
    inv = _inv(tmp_path, [("typo", "h", "chr1", "ref", "", "", "subgenome", 0, "subgenome:hsa_s1", "hard", "yes")])
    with pytest.raises(ValueError, match="typo"):
        ev.evaluate(res, inv)


def test_typed_call_prefix_and_any_chromosome(tmp_path):
    rows = [("chr2_p1", "hsa_chr2_MATERNAL", "chrom_assigned", "chr2", "s1", 0.997)]
    human_fission = ("chr2_p1", "hsa_chr2_MATERNAL", "chr2", "fission", "", 0, 100, 0, 100, 100, "+", "high")
    res = _hybrid(tmp_path, rows, [human_fission])
    inv = _inv(tmp_path, [
        ("ptr", "h", "chr2", "ref", "", "", "fission", 0, "call:fission@ptr_", "scored", "yes"),
        ("any", "h", "*", "ref", "", "", "fission", 0, "call:fission", "scored", "yes"),
    ])
    out = {o.exp.id: o.status for o in ev.evaluate(res, inv)}
    assert out == {"ptr": "fail", "any": "pass"}
    # Only the prefixed row: the human-copy fission stays a candidate false positive.
    assert len(ev.unmatched_calls(inv[:1], ev.read_results(res, ["h"]))) == 1


def test_typed_call_matches_type_chromosome_and_confidence(tmp_path):
    rows = [("chr2_s2_p1", "ptr_chr12_hap1_hsa2a", "chrom_assigned", "chr2", "s2", 0.985)]
    fission = ("chr2_s2_p1", "ptr_chr12_hap1_hsa2a", "chr2", "fission", "", 0, 100, 0, 100, 100, "+")
    inv = _inv(tmp_path, [("fis", "h", "chr2", "ref", "", "", "fission", 0, "call:fission", "scored", "yes")])
    res = _hybrid(tmp_path, rows, [fission + ("high",)])
    [o] = ev.evaluate(res, inv)
    assert o.status == "pass"
    assert ev.unmatched_calls(inv, ev.read_results(res, ["h"])) == []
    res = _hybrid(tmp_path, rows, [fission + ("low",)])
    assert ev.evaluate(res, inv)[0].status == "fail"


def _load_make_hybrid():
    path = _EVAL_PATH.with_name("make_hybrid.py")
    spec = importlib.util.spec_from_file_location("human_benchmark_make_hybrid", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_make_hybrid_keeps_maternal_and_renames(tmp_path, monkeypatch):
    import gzip
    mh = _load_make_hybrid()
    monkeypatch.setattr(mh, "N_HUMAN_NUCLEAR", 2)
    monkeypatch.setattr(mh, "N_CHIMP", 2)
    human, chimp = tmp_path / "h.fa.gz", tmp_path / "c.fa.gz"
    with gzip.open(human, "wt") as fh:
        fh.write(">chr1_MATERNAL desc\nACGT\nAC\n>chr1_PATERNAL\nTTTT\n>chrX_MATERNAL\nGG\n>chrM\nCC\n")
    with gzip.open(chimp, "wt") as fh:
        fh.write(">chr12_hap1_hsa2a\nAAAA\n>chrX_hap1_hsaX\nCCCC\n")
    monkeypatch.setattr(mh, "source_files", lambda: {mh.HUMAN: human.name, mh.CHIMP: chimp.name})
    out = tmp_path / "hyb.fa"
    assert mh.main([str(tmp_path), out.name]) == 0
    assert out.read_text() == (">hsa_chr1_MATERNAL\nACGT\nAC\n>hsa_chrX_MATERNAL\nGG\n>hsa_chrM\nCC\n"
                               ">ptr_chr12_hap1_hsa2a\nAAAA\n>ptr_chrX_hap1_hsaX\nCCCC\n")
    assert mh.is_current(out, human, chimp)
    # A changed input (or builder) invalidates the record.
    st = chimp.stat()
    os.utime(chimp, ns=(st.st_atime_ns, st.st_mtime_ns + 1_000_000_000))
    assert not mh.is_current(out, human, chimp)
    monkeypatch.setattr(mh, "N_CHIMP", 3)
    with pytest.raises(SystemExit):
        mh.build(human, chimp, tmp_path / "bad.fa")
    assert not (tmp_path / "bad.fa").exists() and not (tmp_path / "bad.fa.part").exists()


def test_shipped_inventory_parses():
    inv = ev.read_inventory()
    assert len({e.id for e in inv}) == len(inv)
    queries = {e.query for e in inv}
    assert queries == {"chm13v1.0", "chm13v2.0_noY", "hg002v1.1", "grch38", "hsa_ptr_hybrid"}
    for e in inv:
        assert e.check in ("hard", "scored", "info"), e.id
        assert e.coord_system in ("ref", "query"), e.id
        kind = e.expected.split(":", 1)[0]
        assert kind in ("inversion", "no_call", "state", "copies", "class", "not_class",
                        "call", "subgenome", "none"), e.id
        if kind in ("inversion",) or (kind == "no_call" and e.chrom != "*"):
            assert e.start is not None and e.end is not None and e.start < e.end, e.id
        if e.check != "info":
            assert e.verified, f"{e.id}: unverified rows must be check=info"
        if kind == "subgenome":
            ev._subgenome_sets(e)  # raises on a malformed spec


@pytest.mark.integration
def test_human_benchmark_run():
    res = os.environ.get("DNADIS_HUMAN_RESULTS")
    if not res:
        pytest.skip("set DNADIS_HUMAN_RESULTS to a finished benchmarks/human/run_dnadis.sh output")
    outcomes = ev.evaluate(Path(res))
    hard_fail = [o for o in outcomes if o.exp.check == "hard" and o.status == "fail"]
    for query, (found, total) in ev.recall(outcomes, "inversion").items():
        if found / total < 0.7:
            warnings.warn(f"human benchmark: {query}: {found}/{total} scored inversions found\n"
                          + ev.summarize(outcomes))
    assert not hard_fail, ev.summarize(outcomes)
