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


def test_same_run_groups_from_run_paths(tmp_path, monkeypatch):
    """A broken FASTA's path has no hifiasm suffix: the run comes from run_paths."""
    path = tmp_path / "r.tsv"
    write_rearrangements_tsv(path, [_fusion("ptgX")])
    seen = {}

    def fake(inputs, *a, **k):
        seen["derived"] = inputs.derived
        return {}

    monkeypatch.setattr(idf, "identify", fake)
    outs = {n: sis.AssemblyOutputs(n, tmp_path / n) for n in ("h1", "h2")}
    fastas = {"h1": tmp_path / "res/h1/h1.broken.fasta.gz", "h2": tmp_path / "in/x.hap2.fa"}
    fc.run_fusion_misjoin_check(outs, {"h1": path}, tmp_path / "w", fastas=fastas)
    assert seen["derived"] == {}
    fc.run_fusion_misjoin_check(outs, {"h1": path}, tmp_path / "w", fastas=fastas,
                                run_paths={"h1": tmp_path / "in/x.hap1.fa"})
    assert seen["derived"] == {"h1": {"h2"}, "h2": {"h1"}}
    fc.run_fusion_misjoin_check(outs, {"h1": path}, tmp_path / "w", fastas=fastas,
                                run_paths={"h1": tmp_path / "in/x.hap1.fa"},
                                same_run_sisters=True, derived_pairs=[("h1", "h3")])
    assert seen["derived"] == {"h1": {"h3"}, "h3": {"h1"}}
    seen.clear()

    def fake_sisters(inputs, *a, **k):
        seen["sisters"] = set(inputs.sisters)
        return {}

    monkeypatch.setattr(idf, "identify", fake_sisters)
    fc.run_fusion_misjoin_check(outs, {"h1": path}, tmp_path / "w", fastas=fastas,
                                exclude_sisters=["h2"])
    assert seen["sisters"] == {"h1"}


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


def test_cli_pass_uses_aligned_bams_and_current_depth_alignments(tmp_path, monkeypatch):
    import dnadis.analysis.read_depth as rdepth
    import dnadis.misjoin.fusion_check as mod
    from dnadis import cli

    seen = {}
    monkeypatch.setattr(mod, "run_fusion_misjoin_check",
                        lambda outputs, rearr, work, **kw: seen.update(kw, outputs=outputs))
    monkeypatch.setattr(rdepth, "detect_read_format", lambda p: (
        rdepth.ReadFormat.ALIGNED_BAM if p.name.startswith("aligned")
        else rdepth.ReadFormat.UNALIGNED_BAM if p.suffix == ".bam"
        else rdepth.ReadFormat.FASTQ_GZ))
    (tmp_path / "aligned.bam").touch()
    (tmp_path / "aligned.bam.bai").touch()
    (tmp_path / "aligned_noindex.bam").touch()
    results, assemblies = [], []
    # (name, reads, depth computed this run)
    for name, reads, depth in (
        ("a", tmp_path / "aligned.bam", 30.0),        # aligned, indexed: used
        ("b", tmp_path / "reads.fq.gz", 30.0),        # depth BAM of this run
        ("c", tmp_path / "hifi_reads.bam", 30.0),     # unaligned BAM: depth BAM
        ("d", tmp_path / "reads.fq.gz", None),        # --skip-depth: BAM on disk not used
        ("e", tmp_path / "aligned_noindex.bam", None),  # no index: not used
        ("f", None, None),
    ):
        d = tmp_path / name
        rd_dir = d / f"{name}_classification" / "read_depth"
        rd_dir.mkdir(parents=True)
        (rd_dir / "aligned_reads.sorted.bam").touch()
        (rd_dir / "aligned_reads.sorted.bam.bai").touch()
        results.append(SimpleNamespace(assembly_name=name, outprefix=d / name,
                                       rearrangements_tsv=d / f"{name}.rearrangements.tsv",
                                       mean_chrom_depth=depth))
        assemblies.append((tmp_path / f"{name}.fa", name, reads))
    args = SimpleNamespace(keep_depth_bam=True, threads=2)
    cli._run_fusion_misjoin_check(args, results, assemblies, tmp_path, None, None)
    depth_bam = lambda n: tmp_path / n / f"{n}_classification" / "read_depth" / "aligned_reads.sorted.bam"  # noqa: E731
    assert seen["bams"] == {"a": tmp_path / "aligned.bam", "b": depth_bam("b"),
                            "c": depth_bam("c")}
    assert set(seen["outputs"]) == {"a", "b", "c", "d", "e", "f"}
    args.keep_depth_bam = False
    cli._run_fusion_misjoin_check(args, results, assemblies, tmp_path, None, None)
    assert seen["bams"] == {"a": tmp_path / "aligned.bam"}

    # A per-haplotype alignment of this run comes first, also over aligned
    # reads; one on disk without this run's depth step is not used.
    for n in ("a", "b", "d"):
        hap = tmp_path / n / f"{n}_classification" / "read_depth" / rdepth.HAPLOTYPE_BAM
        hap.touch()
        Path(str(hap) + ".bai").touch()
    args.keep_depth_bam = True
    cli._run_fusion_misjoin_check(args, results, assemblies, tmp_path, None, None)
    hap_bam = lambda n: depth_bam(n).with_name(rdepth.HAPLOTYPE_BAM)  # noqa: E731
    assert seen["bams"] == {"a": hap_bam("a"), "b": hap_bam("b"), "c": depth_bam("c")}


def test_two_break_fields_are_semicolon_lists():
    from dnadis.misjoin import reads as rd

    jc = _call("c", 1, "chr1A", "chr2A", (0, 2_000_000), (2_010_000, 5_000_000),
               call="repeat_misjoin")
    jc.breaks = [idf.Break(2_700_414, 2_700_414, 2_700_414, "shared_left_edge"),
                 idf.Break(2_707_927, 2_707_927, 2_707_927, "shared_right_edge")]
    jc.reads = [rd.ReadEvidence(split_reads=3, spanning=12), None]
    f = fc.verdict_fields(jc)
    assert f["misjoin_break_pos"] == "2700414;2707927"
    assert (f["misjoin_reads_split"], f["misjoin_reads_spanning"]) == ("3;NA", "12;NA")


def test_failed_sister_alignment_is_left_out(tmp_path, monkeypatch):
    def align(query, target, paf, threads, copies):
        if "bad" in str(target):
            raise RuntimeError("minimap2 failed")
        return paf

    monkeypatch.setattr(sis, "align_sister", align)
    sisters = {n: SimpleNamespace(chrs_fasta=tmp_path / f"{n}.fa") for n in ("good", "bad")}
    plan = [(n, tmp_path / "q.fa", tmp_path / f"{n}.paf.gz") for n in sisters]
    assert idf._run_alignments(plan, sisters, 2, 1, copies=False) == {
        "good": tmp_path / "good.paf.gz"}


def test_contigs_filter_keeps_partner_junctions_and_unreadable_bam(tmp_path):
    rng = random.Random(3)
    root = tmp_path / "out"
    # ptgX: chr1A then chr2A; ptgY: chr2A then chr1A at nearby reference
    # positions (the other product of an exchange); ptgZ: an unrelated junction
    blocks = [
        blk("ptgX", "chr1A", "+", 0, 190_000, 0, 190_000, length=400_000),
        blk("ptgX", "chr2A", "+", 210_000, 400_000, 210_000, 400_000, length=400_000),
        blk("ptgY", "chr2A", "+", 0, 190_000, 20_000, 210_000, length=400_000),
        blk("ptgY", "chr1A", "+", 210_000, 400_000, 190_000, 380_000, length=400_000),
        blk("ptgZ", "chr3A", "+", 0, 190_000, 0, 190_000, length=400_000),
        blk("ptgZ", "chr4A", "+", 210_000, 400_000, 0, 190_000, length=400_000),
    ]
    names = {"ptgX": "chr1A_f1", "ptgY": "chr2A_f1", "ptgZ": "chr3A_f1"}
    _write_assembly(root, "tgt", {new: _rand(400_000, rng) for new in names.values()}, [
        {"contig": new, "original_name": orig, "classification": "chrom_assigned",
         "assigned_subgenome": "A", "length": 400_000, "reversed": "no"}
        for orig, new in names.items()], blocks)
    inputs = idf.IdentifyInputs(targets=sis.discover_assemblies(root), sisters={},
                                bams={"tgt": tmp_path / "missing.bam"})
    calls = idf.identify(inputs, tmp_path / "work", idf.IdentifyParams(), threads=1,
                         use_sisters=False, contigs={"tgt": {"ptgX"}})
    by_contig = {jc.junction.contig: jc for jc in calls["tgt"]}
    assert set(by_contig) == {"ptgX", "ptgY"}
    assert by_contig["ptgX"].partner == by_contig["ptgY"].junction.junction_id
    assert by_contig["ptgX"].call == "reference_only"


def test_every_failed_sister_alignment_raises(tmp_path, monkeypatch):
    # no sister at all would read as reference_only; the pass leaves the
    # columns empty instead
    def align(query, target, paf, threads, copies):
        raise RuntimeError("Neither mm2plus nor minimap2 found in PATH")

    monkeypatch.setattr(sis, "align_sister", align)
    sisters = {n: SimpleNamespace(chrs_fasta=tmp_path / f"{n}.fa") for n in ("s1", "s2")}
    plan = [(n, tmp_path / "q.fa", tmp_path / f"{n}.paf.gz") for n in sisters]
    with pytest.raises(RuntimeError, match="every sister alignment failed"):
        idf._run_alignments(plan, sisters, 2, 1, copies=False)
    assert idf._run_alignments([], sisters, 2, 1, copies=False) == {}


@pytest.mark.parametrize("bam_len, used", [(400_000, True), (399_000, False)])
def test_bam_of_another_assembly_is_not_used(tmp_path, bam_len, used):
    pysam = pytest.importorskip("pysam")
    rng = random.Random(5)
    root = tmp_path / "out"
    blocks = [
        blk("ptgX", "chr1A", "+", 0, 190_000, 0, 190_000, length=400_000),
        blk("ptgX", "chr2A", "+", 210_000, 400_000, 210_000, 400_000, length=400_000),
    ]
    _write_assembly(root, "tgt", {"chr1A_f1": _rand(400_000, rng)}, [
        {"contig": "chr1A_f1", "original_name": "ptgX", "classification": "chrom_assigned",
         "assigned_subgenome": "A", "length": 400_000, "reversed": "no"}], blocks)
    # same contig name; a different length means another assembly's contig
    bam = tmp_path / "reads.bam"
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "ptgX", "LN": bam_len}]}
    with pysam.AlignmentFile(str(bam), "wb", header=header) as out:
        a = pysam.AlignedSegment()
        a.query_name, a.query_sequence = "r1", "A" * 30_000
        a.reference_id, a.reference_start = 0, 185_000
        a.cigartuples, a.mapping_quality = [(0, 30_000)], 60
        out.write(a)
    pysam.index(str(bam))
    inputs = idf.IdentifyInputs(targets=sis.discover_assemblies(root), sisters={},
                                bams={"tgt": bam})
    calls = idf.identify(inputs, tmp_path / "work", idf.IdentifyParams(), threads=1,
                         use_sisters=False)
    (jc,) = calls["tgt"]
    assert bool(jc.reads) is used
