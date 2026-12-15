"""Arabidopsis benchmark (benchmarks/arabidopsis/).

Unit tests of the evaluator run everywhere: the expectation grammar shared
with the human benchmark (benchmarks/scoring.py) is tested in
test_human_benchmark.py; here, what the Arabidopsis benchmark adds
(``telomere:`` rows, rows on the reference itself, the ``nuclear``
chromosome set) and the shipped inventory. The integration test scores a
finished run of ``benchmarks/arabidopsis/run_dnadis.sh`` (inputs from
``fetch_data.sh``): set ``DNADIS_ARABIDOPSIS_RESULTS`` to its output
directory. No test downloads data or runs dnadis.
"""
from __future__ import annotations

import importlib.util
import os
import sys
from pathlib import Path

import pytest

_EVAL_PATH = Path(__file__).resolve().parents[1] / "benchmarks" / "arabidopsis" / "evaluate.py"
_spec = importlib.util.spec_from_file_location("arabidopsis_benchmark_evaluate", _EVAL_PATH)
ev = importlib.util.module_from_spec(_spec)
sys.modules[_spec.name] = ev
_spec.loader.exec_module(ev)

INV_HEADER = ("id\tquery\tchrom\tcoord_system\tstart\tend\ttype\tsize_bp\texpected\t"
              "check\tverified\tsource\tnotes\n")
CS_HEADER = ("contig\toriginal_name\tclassification\tassigned_ref_id\treversed\t"
             "has_5p_telomere\thas_3p_telomere\n")
RL_HEADER = "ref_id\tchrom_id\tsubgenome\tref_len\tkind\thas_5p_telomere\thas_3p_telomere\n"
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
        ("chr1", "Chr1", "chrom_assigned", "Chr1", "no", "yes", "yes"),
        # Reverse-complemented to the reference: its 3' end is the
        # reference start.
        ("chr2", "Chr2", "chrom_assigned", "Chr2", "yes", "no", "yes"),
        ("chr3a", "Chr3a", "chrom_assigned", "Chr3", "no", "yes", "no"),
        ("chr3b", "Chr3b", "chrom_assigned", "Chr3", "no", "no", "yes"),
        ("chr4", "Chr4", "chrom_assigned", "Chr4", "no", "no", "no"),
        ("chr5", "Chr5", "chrom_assigned", "Chr5", "no", "no", "yes"),
    ])
    _write(res / "reference" / "reference.ref_lengths.tsv", RL_HEADER, [
        ("Chr1", "Chr1", "NA", 30427671, "nuclear", "yes", "yes"),
        ("Chr2", "Chr2", "NA", 19698289, "nuclear", "no", "yes"),
        ("ChrC", "ChrC", "NA", 154478, "organelle", "no", "no"),
    ])
    _write(res / "comparison_chromosome_completeness.tsv", CC_HEADER,
           [(f"Chr{i}", "qa", 1, "T2T") for i in (1, 2, 4, 5)] + [("Chr3", "qa", 1, "split")])
    return res


def test_telomere_ends_in_reference_orientation(tmp_path, results):
    inv = _inv(tmp_path, [
        ("c1", "qa", "Chr1", "query", "", "", "telomere", "", "telomere:both", "hard", "yes"),
        ("c2", "qa", "Chr2", "query", "", "", "telomere", "", "telomere:start", "hard", "yes"),
        ("c2_raw", "qa", "Chr2", "query", "", "", "telomere", "", "telomere:end", "hard", "yes"),
        ("c4", "qa", "Chr4", "query", "", "", "telomere", "", "telomere:neither", "hard", "yes"),
        ("c5", "qa", "Chr5", "query", "", "", "telomere", "", "telomere:start|both", "hard", "yes"),
        ("missing", "qa", "Chr9", "query", "", "", "telomere", "", "telomere:both", "hard", "yes"),
    ])
    status = {o.exp.id: o.status for o in ev.evaluate(results, inv)}
    assert status == {"c1": "pass", "c2": "pass", "c2_raw": "fail", "c4": "pass",
                      "c5": "fail", "missing": "fail"}


def test_telomere_on_reference_chromosome_joins_its_contigs(tmp_path, results):
    # Chr3 is in two contigs: one carries the start telomere, the other the end.
    inv = _inv(tmp_path, [
        ("chr3", "qa", "Chr3", "ref", "", "", "telomere", "", "telomere:both", "hard", "yes"),
    ])
    (o,) = ev.evaluate(results, inv)
    assert o.status == "pass" and o.observed.startswith("both (Chr3a,Chr3b")


def test_reference_rows_read_ref_lengths(tmp_path, results):
    inv = _inv(tmp_path, [
        ("r1", "reference", "Chr1", "query", "", "", "telomere", "", "telomere:both", "hard", "yes"),
        ("r2", "reference", "Chr2", "query", "", "", "telomere", "", "telomere:end", "hard", "yes"),
        ("rc", "reference", "ChrC", "query", "", "", "telomere", "", "telomere:both", "hard", "yes"),
    ])
    status = {o.exp.id: o.status for o in ev.evaluate(results, inv)}
    assert status == {"r1": "pass", "r2": "pass", "rc": "fail"}


def test_missing_telomere_call_fails_every_answer(tmp_path):
    # Empty: a contig without a reference assignment; NA: ref_lengths.tsv
    # with --skip-telomeres. Neither is "no telomere".
    res = tmp_path / "res"
    _write(res / "qa" / "qa.contig_summary.tsv", CS_HEADER, [
        ("u1", "Chr4", "chrom_unassigned", "", "", "", ""),
        ("c5", "Chr5", "chrom_assigned", "Chr5", "no", "no", ""),
    ])
    _write(res / "reference" / "reference.ref_lengths.tsv", RL_HEADER, [
        ("Chr4", "Chr4", "NA", 18585056, "nuclear", "NA", "NA"),
    ])
    inv = _inv(tmp_path, [
        (f"{q}_{c}_{want}", q, c, "query", "", "", "telomere", "", f"telomere:{want}", "hard", "yes")
        for q, c in (("qa", "Chr4"), ("qa", "Chr5"), ("reference", "Chr4"))
        for want in ("neither", "start", "end", "both")
    ])
    out = ev.evaluate(res, inv)
    assert {o.status for o in out} == {"fail"}
    obs = {o.exp.id: o.observed for o in out}
    assert obs["qa_Chr4_neither"] == ("no telomere call: Chr4:has_5p_telomere=empty; "
                                      "Chr4:has_3p_telomere=empty")
    assert obs["qa_Chr5_start"] == "no telomere call: Chr5:has_3p_telomere=empty"
    assert obs["reference_Chr4_neither"].startswith("no telomere call: Chr4:has_5p_telomere=NA")


def test_reference_rows_fail_without_reference_dir(tmp_path, results):
    inv = _inv(tmp_path, [
        ("r1", "reference", "Chr1", "query", "", "", "telomere", "", "telomere:both", "hard", "yes"),
    ])
    (o,) = ev.evaluate(tmp_path / "empty", inv)
    assert o.status == "fail" and o.observed == "query results missing"


def test_nuclear_set_expands_to_five_chromosomes(tmp_path, results):
    inv = _inv(tmp_path, [
        ("all", "qa", "nuclear", "ref", "", "", "chromosome", "", "copies:1", "hard", "yes"),
        ("t2t", "qa", "nuclear", "ref", "", "", "chromosome", "", "state:T2T", "hard", "yes"),
        ("some", "qa", "Chr1,Chr2", "ref", "", "", "chromosome", "", "state:T2T", "hard", "yes"),
    ])
    assert inv[0].chroms == ev.NUCLEAR
    out = {o.exp.id: o for o in ev.evaluate(results, inv)}
    assert out["all"].status == "pass"
    assert out["t2t"].status == "fail" and out["t2t"].observed == "Chr3=split"
    assert out["some"].status == "pass"


def test_cli_exit_code_follows_hard_rows(tmp_path, results):
    inv_path = tmp_path / "inv.tsv"
    _write(inv_path, INV_HEADER, [
        ("t2t", "qa", "nuclear", "ref", "", "", "chromosome", "", "state:T2T", "scored", "yes", "s", ""),
    ])
    assert ev.main([str(results), "--inventory", str(inv_path)]) == 0
    _write(inv_path, INV_HEADER, [
        ("t2t", "qa", "nuclear", "ref", "", "", "chromosome", "", "state:T2T", "hard", "yes", "s", ""),
    ])
    assert ev.main([str(results), "--inventory", str(inv_path)]) == 1
    assert (results / "benchmark_report.tsv").exists()


KINDS = ("inversion", "no_call", "state", "copies", "class", "not_class", "call",
         "subgenome", "telomere", "none")


def test_shipped_inventory_parses():
    inv = ev.read_inventory()
    assert len({e.id for e in inv}) == len(inv)
    sources = (_EVAL_PATH.parent / "sources.tsv").read_text().splitlines()
    names = {ln.split("\t")[0] for ln in sources if ln and not ln.startswith(("#", "name\t"))}
    assert {e.query for e in inv} <= names | {"reference"}
    for e in inv:
        assert e.check in ("hard", "scored", "info"), e.id
        assert e.coord_system in ("ref", "query"), e.id
        kind = e.expected.split(":", 1)[0]
        assert kind in KINDS, e.id
        if kind == "inversion" or (kind == "no_call" and e.chrom != "*"):
            assert e.start is not None and e.end is not None and e.start < e.end, e.id
        if kind == "telomere":
            assert set(e.expected.split(":", 1)[1].split("|")) <= set(ev.scoring.TELOMERE_ENDS), e.id
        if e.check != "info":
            assert e.verified, f"{e.id}: unverified rows must be check=info"
        assert e.source.strip(), f"{e.id}: every row needs a citation"


@pytest.mark.integration
def test_arabidopsis_benchmark_run():
    res = os.environ.get("DNADIS_ARABIDOPSIS_RESULTS")
    if not res:
        pytest.skip("set DNADIS_ARABIDOPSIS_RESULTS to a finished "
                    "benchmarks/arabidopsis/run_dnadis.sh output")
    outcomes = ev.evaluate(Path(res))
    hard_fail = [o for o in outcomes if o.exp.check == "hard" and o.status == "fail"]
    assert not hard_fail, ev.summarize(outcomes)
