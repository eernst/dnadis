"""Misjoin verdicts on the fusion rows of rearrangements.tsv."""
from __future__ import annotations

import random
import shutil
from pathlib import Path
from types import SimpleNamespace

import pytest

from dnadis.misjoin import fusion_check as fc
from dnadis.misjoin import identify as idf
from dnadis.misjoin import sisters as sis
from dnadis.models import RearrangementCall
from dnadis.output.tsv_output import REARRANGEMENT_MISJOIN_COLUMNS, write_rearrangements_tsv
from tests.test_misjoin import _call, _mutate, _rand, _write_assembly, blk


def _fusion(contig="c", assigned="chr1A", partner="chr2A", junction=2_005_000):
    return RearrangementCall(
        contig=f"{assigned}_f1", original_name=contig, assigned_ref_id=assigned,
        rearrangement_type="fusion", partner_ref_id=partner, query_start=0,
        query_end=5_000_000, ref_start=0, ref_end=1, span_bp=4_000_000, strand="+",
        confidence="high", evidence="", junction_pos=junction,
    )


def _translocation(contig="c"):
    return RearrangementCall(
        contig="chr1A_f1", original_name=contig, assigned_ref_id="chr1A",
        rearrangement_type="translocation", partner_ref_id="chr3A", query_start=0,
        query_end=100_000, ref_start=0, ref_end=1, span_bp=100_000, strand="+",
        confidence="low", evidence="",
    )


def test_rearrangements_tsv_has_junction_and_empty_misjoin_columns(tmp_path):
    path = tmp_path / "r.tsv"
    write_rearrangements_tsv(path, [_fusion(), _translocation()])
    header, rows = fc.read_rows(path)
    assert header[-len(REARRANGEMENT_MISJOIN_COLUMNS) - 1:] == [
        "junction_pos", *REARRANGEMENT_MISJOIN_COLUMNS]
    assert rows[0]["junction_pos"] == "2005000" and rows[1]["junction_pos"] == ""
    assert all(r[k] == "" for r in rows for k in REARRANGEMENT_MISJOIN_COLUMNS)


def test_junction_for_fusion_picks_the_pair_nearest_the_junction():
    calls = [
        _call("c", 1, "chr1A", "chr3A", (0, 500_000), (510_000, 900_000)),
        _call("c", 2, "chr3A", "chr1A", (510_000, 900_000), (910_000, 2_000_000)),
        _call("c", 3, "chr1A", "chr2A", (910_000, 2_000_000), (2_010_000, 3_000_000)),
        _call("c", 4, "chr2A", "chr1A", (2_010_000, 3_000_000), (3_010_000, 3_100_000)),
        _call("other", 1, "chr1A", "chr2A", (0, 2_000_000), (2_010_000, 5_000_000)),
    ]
    row = {"original_name": "c", "assigned_ref_id": "chr1A", "partner_ref_id": "chr2A",
           "junction_pos": "2005000"}
    assert fc.junction_for_fusion(row, calls).junction.index == 3
    row["junction_pos"] = "3005000"
    assert fc.junction_for_fusion(row, calls).junction.index == 4
    # no junction_pos (TSV from an older run): the first junction of the pair
    row["junction_pos"] = ""
    assert fc.junction_for_fusion(row, calls).junction.index == 3
    row["partner_ref_id"] = "chr5A"
    assert fc.junction_for_fusion(row, calls) is None


def test_annotate_fills_fusion_rows_only(tmp_path):
    path = tmp_path / "r.tsv"
    write_rearrangements_tsv(path, [_fusion(), _translocation(), _fusion("d")])
    jc = _call("c", 1, "chr1A", "chr2A", (0, 2_000_000), (2_010_000, 5_000_000))
    jc.units = [sis.UnitEvidence(f"u{i}", "contradicts") for i in range(3)] + [
        sis.UnitEvidence("u9", "carries")]
    jc.flags.append("homeolog_switch")
    assert fc.annotate_rearrangements_tsv(path, [jc]) == 2
    _, rows = fc.read_rows(path)
    assert (rows[0]["misjoin_call"], rows[0]["misjoin_action"]) == ("misjoin", "break")
    assert rows[0]["misjoin_break_pos"] == "2000000"
    assert (rows[0]["misjoin_sister_units"], rows[0]["misjoin_sister_carry"],
            rows[0]["misjoin_sister_contradict"]) == ("4", "1", "3")
    assert rows[0]["misjoin_flags"] == "homeolog_switch"
    assert all(rows[1][k] == "" for k in REARRANGEMENT_MISJOIN_COLUMNS)
    assert rows[2]["misjoin_call"] == "no_junction" and rows[2]["misjoin_action"] == ""


def test_annotate_adds_columns_to_an_older_tsv(tmp_path):
    path = tmp_path / "r.tsv"
    path.write_text("contig\toriginal_name\tassigned_ref_id\trearrangement_type\tpartner_ref_id\n"
                    "chr1A_f1\tc\tchr1A\tfusion\tchr2A\n")
    jc = _call("c", 1, "chr1A", "chr2A", (0, 2_000_000), (2_010_000, 5_000_000))
    assert fc.annotate_rearrangements_tsv(path, [jc]) == 1
    header, rows = fc.read_rows(path)
    assert header[5:] == ["junction_pos", *REARRANGEMENT_MISJOIN_COLUMNS]
    assert rows[0]["misjoin_call"] == "misjoin"


def test_no_fusion_calls_runs_nothing(tmp_path, monkeypatch):
    path = tmp_path / "r.tsv"
    write_rearrangements_tsv(path, [_translocation()])
    monkeypatch.setattr(idf, "identify", lambda *a, **k: pytest.fail("identify ran"))
    assert fc.run_fusion_misjoin_check({}, {"a": path}, tmp_path / "w") == {}


@pytest.mark.skipif(shutil.which("minimap2") is None, reason="minimap2 not installed")
def test_fusion_check_end_to_end(tmp_path):
    rng = random.Random(7)
    chr1, chr2, chr3 = (_rand(400_000, rng) for _ in range(3))
    fused = chr1[:200_000] + chr2[200_000:]          # no sister has this join
    other = chr1[200_000:] + chr3[:200_000]          # a junction with no fusion call
    root = tmp_path / "out"
    blocks = [
        blk("ptgX", "chr1A", "+", 0, 190_000, 0, 190_000, length=400_000),
        blk("ptgX", "chr2A", "+", 210_000, 400_000, 210_000, 400_000, length=400_000),
        blk("ptgY", "chr1A", "+", 0, 190_000, 200_000, 390_000, length=400_000),
        blk("ptgY", "chr3A", "+", 210_000, 400_000, 10_000, 200_000, length=400_000),
    ]
    _write_assembly(root, "tgt", {"chr1A_f1": fused, "chr1A_f2": other}, [
        {"contig": "chr1A_f1", "original_name": "ptgX", "classification": "chrom_assigned",
         "assigned_subgenome": "A", "length": 400_000, "reversed": "no"},
        {"contig": "chr1A_f2", "original_name": "ptgY", "classification": "chrom_assigned",
         "assigned_subgenome": "A", "length": 400_000, "reversed": "no"},
    ], blocks)
    for k, name in enumerate(["sisA", "sisB"]):
        seqs = {c: _mutate(s, 0.01 + k * 0.002, rng)
                for c, s in (("chr1A", chr1), ("chr2A", chr2), ("chr3A", chr3))}
        _write_assembly(root, name, seqs, [
            {"contig": c, "original_name": c.lower(), "classification": "chrom_assigned",
             "assigned_subgenome": "A", "length": len(s)} for c, s in seqs.items()])
    rearr = root / "tgt" / "tgt.rearrangements.tsv"
    write_rearrangements_tsv(rearr, [_fusion("ptgX", junction=200_000)])

    params = idf.IdentifyParams()
    params.sisters.min_extend = 20_000
    params.sisters.flank = 150_000
    out = fc.run_fusion_misjoin_check(
        sis.discover_assemblies(root), {"tgt": rearr}, tmp_path / "work",
        threads=2, params=params)
    (row,) = out["tgt"]
    assert (row["misjoin_call"], row["misjoin_action"]) == ("misjoin", "break")
    assert row["misjoin_sister_contradict"] == "2"
    assert abs(int(row["misjoin_break_pos"]) - 200_000) <= 1_000
    # only the fusion contig was examined
    queries = "".join(p.read_text() for p in (tmp_path / "work").rglob("*.fa"))
    assert "ptgX" in queries and "ptgY" not in queries


def test_cli_pass_uses_bam_reads_and_kept_depth_alignments(tmp_path, monkeypatch):
    import dnadis.misjoin.fusion_check as mod
    from dnadis import cli

    seen = {}
    monkeypatch.setattr(mod, "run_fusion_misjoin_check",
                        lambda outputs, rearr, work, **kw: seen.update(kw, outputs=outputs))
    results, assemblies = [], []
    for name, reads in (("a", "reads.bam"), ("b", "reads.fq.gz"), ("c", None)):
        d = tmp_path / name
        (d / f"{name}_classification" / "read_depth").mkdir(parents=True)
        (d / f"{name}_classification" / "read_depth" / "aligned_reads.sorted.bam").touch()
        results.append(SimpleNamespace(assembly_name=name, outprefix=d / name,
                                       rearrangements_tsv=d / f"{name}.rearrangements.tsv"))
        assemblies.append((tmp_path / f"{name}.fa", name, reads))
    args = SimpleNamespace(keep_depth_bam=True, threads=2)
    cli._run_fusion_misjoin_check(args, results, assemblies, tmp_path, None, None)
    assert seen["bams"] == {
        "a": Path("reads.bam"),
        "b": tmp_path / "b" / "b_classification" / "read_depth" / "aligned_reads.sorted.bam",
    }
    assert set(seen["outputs"]) == {"a", "b", "c"}
    args.keep_depth_bam = False
    cli._run_fusion_misjoin_check(args, results, assemblies, tmp_path, None, None)
    assert seen["bams"] == {"a": Path("reads.bam")}
