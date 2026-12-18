"""dnadis assess / dnadis scaffold: parsers, run record, misjoin step, breaks,
carrying the assessment's work into the scaffold folder."""
from __future__ import annotations

import argparse
import gzip
import json
import logging
import random
import shutil
from pathlib import Path
from types import SimpleNamespace

import pytest

from dnadis import cli
from dnadis.misjoin import breaker
from dnadis.misjoin import fusion_check as fc
from dnadis.misjoin import identify as idf
from dnadis.misjoin import sisters as sis
from dnadis.output.tsv_output import write_rearrangements_tsv
from dnadis.utils import run_record as rr
from tests.test_fusion_misjoin import _fusion
from tests.test_misjoin import _mutate, _rand, _write_assembly, blk


def _opts(p: argparse.ArgumentParser):
    return {s for a in p._actions for s in a.option_strings}


def _defaults(command: str) -> SimpleNamespace:
    p = cli.build_pipeline_parser(command)
    return SimpleNamespace(**{a.dest: a.default for a in p._actions
                              if a.dest != argparse.SUPPRESS})


# ---------------------------------------------------------------------------
# Parsers
# ---------------------------------------------------------------------------
def test_assess_parser_has_misjoin_options_and_no_scaffolding():
    assess = _opts(cli.build_pipeline_parser("assess"))
    bare = _opts(cli.build_pipeline_parser("dnadis"))
    assert {"--scaffold", "--scaffold-gap-size", "--scaffold-rdna-contigs"} <= bare
    assert not assess & {"--scaffold", "--scaffold-gap-size", "--scaffold-rdna-contigs"}
    assert {"--break", "--break-min-confidence", "--skip-misjoin",
            "--skip-fusion-misjoin-check", "--misjoin-min-identity",
            "--misjoin-sister-results", "--misjoin-telomere-window",
            "--no-keep-depth-bam"} <= assess
    # the telomere unit is the reference's; misjoin options never shadow pipeline ones
    assert "--misjoin-telomere-motif" not in assess
    assert {"--telomere-motif", "--telomere-min-bp", "-r", "-q", "-o", "--fofn"} <= assess
    assert _defaults("assess").keep_depth_bam is True
    assert _defaults("dnadis").keep_depth_bam is False


def test_scaffold_parser_takes_inputs_from_the_record():
    p = cli.build_pipeline_parser("scaffold")
    opts = _opts(p)
    assert not opts & {"-r", "-q", "-o", "--fofn", "--assembly-dir", "--reads",
                       "--ref-gff3", "--scaffold", "--break", "--misjoin-min-identity"}
    assert {"--scaffold-gap-size", "--fasta", "--agp", "--no-breaks", "-t", "--cluster",
            "--synteny-mode"} <= opts
    with pytest.raises(SystemExit):
        p.parse_args(["res", "-r", "ref.fa"])
    with pytest.raises(SystemExit) as e:
        cli.main(["scaffold", "-t", "4"])          # no RESULTS: usage error, not a traceback
    assert e.value.code == 2


def test_assess_refuses_bad_misjoin_settings_before_the_pipeline(tmp_path, monkeypatch):
    monkeypatch.setattr(cli, "run_pipeline", lambda *a, **k: pytest.fail("pipeline ran"))
    ref = tmp_path / "ref.fa"
    ref.write_text(">chr1\nACGT\n")
    base = ["assess", "-r", str(ref), "-q", str(ref), "-o", str(tmp_path / "o")]
    with pytest.raises(SystemExit, match="misjoin parameters"):
        cli.main(base + ["--misjoin-min-copy-repeat-bp", "100000"])
    with pytest.raises(SystemExit, match="--misjoin-derived expects NAME=OF"):
        cli.main(base + ["--misjoin-derived", "x"])


def test_misjoin_parameters_match_identify_defaults():
    args = _defaults("assess")
    params = idf.IdentifyParams()
    from dnadis.misjoin.cli import identify_params_from_args
    got = identify_params_from_args(args, params.telomere_motif, prefix="misjoin-")
    assert got == params


def test_dump_config_per_command(capsys):
    for command, present, absent in (
        ("assess", ["[misjoin]", "break_min_confidence", "min_identity"], ["scaffold_gap_size"]),
        ("scaffold", ["scaffold_gap_size"], ["break_min_confidence", "\nref =", "[misjoin]"]),
    ):
        with pytest.raises(SystemExit):
            cli.main([command, "--dump-config"])
        out = capsys.readouterr().out
        for s in present:
            assert s in out, (command, s)
        for s in absent:
            assert s not in out, (command, s)


def test_config_unknown_keys_warn(tmp_path, caplog):
    from dnadis.utils.config import load_config
    cfg = tmp_path / "c.toml"
    cfg.write_text('[common]\nthreads = 4\nthraeds = 8\n[misjoin]\nmin_identity = 0.9\n'
                   'break = true\n[nonsense]\nx = 1\n')
    with caplog.at_level(logging.WARNING):
        flat = load_config(cfg)
    assert flat["threads"] == 4
    assert flat["misjoin_min_identity"] == 0.9 and flat["break_misjoins"] is True
    assert "common.thraeds" in caplog.text and "[nonsense]" in caplog.text
    assert "threads in" not in caplog.text


def test_bare_command_warns(tmp_path, monkeypatch, caplog):
    seen = {}

    def stop(*a, **k):
        seen["ran"] = True
        raise SystemExit(0)

    monkeypatch.setattr(cli, "prepare_reference", stop)
    ref = tmp_path / "ref.fa"
    ref.write_text(">chr1\nACGT\n")
    with caplog.at_level(logging.WARNING), pytest.raises(SystemExit):
        cli.main(["-r", str(ref), "-q", str(ref), "-o", str(tmp_path / "o"), "--scaffold"])
    assert seen.get("ran")
    assert "without a subcommand is deprecated" in caplog.text
    assert "--scaffold is deprecated" in caplog.text


# ---------------------------------------------------------------------------
# Run record and scaffold settings
# ---------------------------------------------------------------------------
def test_run_record_round_trip_and_overrides(tmp_path, monkeypatch):
    from dnadis import scaffold as sc
    monkeypatch.chdir(tmp_path)
    (tmp_path / "ref.fa").write_text(">chr1\nACGT\n")
    (tmp_path / "a.fa").write_text(">c\nACGT\n")
    (tmp_path / "idx.1.cfr").touch()
    args = _defaults("assess")
    args.ref, args.query, args.output_dir = Path("ref.fa"), Path("a.fa"), "res"
    args.centrifuger_idx = "idx"
    args.rdna_ref = "arabidopsis"
    args.chr_like_minlen = 50_000
    args.scaffold = False
    rr.write_run_record(tmp_path / "res", args, [(Path("a.fa"), "a", None)], status="complete")
    record = rr.read_run_record(tmp_path / "res")
    s = record["settings"]
    assert s["ref"] == str(tmp_path / "ref.fa") and s["output_dir"] == str(tmp_path / "res")
    assert s["centrifuger_idx"] == str(tmp_path / "idx")     # an index prefix is a path
    assert s["rdna_ref"] == "arabidopsis"                      # a preset name is not
    assert rr.recorded_assemblies(record) == [(tmp_path / "a.fa", "a", None)]

    cli_args = SimpleNamespace(results_dir=tmp_path / "res", fasta=[], agp=[], no_breaks=False,
                               config=None, threads=32, chr_like_minlen=80_000, log_file=None)
    out, changed = sc.scaffold_args(cli_args, {"threads", "chr_like_minlen"}, record,
                                    tmp_path / "res")
    assert out.ref == tmp_path / "ref.fa" and isinstance(out.ref, Path)
    assert out.threads == 32 and out.chr_like_minlen == 80_000
    assert out.scaffold is True and out.output_dir == str(tmp_path / "res" / "scaffold")
    assert out.scaffold_gap_size == 100                       # filled default
    assert len(changed) == 1 and "--chr-like-minlen 80000" in changed[0]

    with pytest.raises(ValueError, match="not a 'dnadis assess' results folder"):
        rr.read_run_record(tmp_path)
    out, _ = sc.scaffold_args(cli_args, set(), {"settings": {"compleasm_path": "compleasm.py"}},
                              tmp_path / "res")
    # a record without a misjoin option a newer dnadis added: its default
    old = {k: v for k, v in s.items() if k != "misjoin_flank"}
    out, _ = sc.scaffold_args(cli_args, set(), {"settings": old}, tmp_path / "res")
    assert out.misjoin_flank == _defaults("assess").misjoin_flank
    # assess --skip-misjoin is recorded; scaffold turns the fusion check back on
    old["skip_fusion_misjoin_check"] = True
    on = SimpleNamespace(**vars(cli_args), skip_fusion_misjoin_check=False)
    out, changed = sc.scaffold_args(on, {"skip_fusion_misjoin_check"}, {"settings": old},
                                    tmp_path / "res")
    assert out.skip_fusion_misjoin_check is False and not changed
    assert rr.recorded_settings(SimpleNamespace(compleasm_path="compleasm.py"))[
        "compleasm_path"] == "compleasm.py"                     # a program on PATH
    for bad in ("../x", "a/b", "", ".."):
        with pytest.raises(ValueError, match="not a folder name"):
            rr.recorded_assemblies({"assemblies": [{"name": bad, "fasta": "a.fa"}]})


def test_choose_inputs(tmp_path):
    from dnadis import scaffold as sc
    a, b = tmp_path / "a.fa", tmp_path / "b.fa"
    a.touch()
    b.touch()
    record = {"assemblies": [{"name": "a", "fasta": str(a), "reads": None},
                             {"name": "b", "fasta": str(b), "reads": "r.fq"}]}
    res = tmp_path / "res"
    (res / "a").mkdir(parents=True)
    (res / "a" / "a.broken.fasta.gz").touch()
    (res / "a" / "a.broken.agp").touch()
    got = sc.choose_inputs(record, res, {}, {}, no_breaks=False)
    assert [(i.name, i.fasta.name, i.broken) for i in got] == [
        ("a", "a.broken.fasta.gz", True), ("b", "b.fa", False)]
    assert got[1].reads == Path("r.fq")
    got = sc.choose_inputs(record, res, {}, {}, no_breaks=True)
    assert [i.fasta for i in got] == [a, b]
    hand = tmp_path / "hand.fa"
    hand.touch()
    got = sc.choose_inputs(record, res, {"b": hand}, {}, no_breaks=False)
    assert got[1].fasta == hand and got[1].agp is None
    with pytest.raises(SystemExit):
        sc.choose_inputs(record, res, {"zz": hand}, {}, no_breaks=False)
    with pytest.raises(SystemExit):
        sc.choose_inputs(record, res, {}, {"a": hand}, no_breaks=False)


# ---------------------------------------------------------------------------
# misjoin break --results
# ---------------------------------------------------------------------------
def _misjoin_tsv(path: Path, rows):
    cols = ["assembly", "contig", "break_id", "action", "confidence", "break_pos"]
    with path.open("w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(str(r.get(c, "")) for c in cols) + "\n")


def test_misjoin_break_results_form(tmp_path):
    from dnadis.misjoin.cli import main
    fasta = tmp_path / "a.fa"
    fasta.write_text(">c1\n" + "A" * 1000 + "\n>c2\n" + "C" * 500 + "\n")
    res = tmp_path / "res"
    args = _defaults("assess")
    rr.write_run_record(res, args, [(fasta, "a", None)], status="complete")
    (res / "a").mkdir()
    _misjoin_tsv(res / "a" / "a.misjoins.tsv", [
        {"assembly": "a", "contig": "c1", "break_id": "j1", "action": "break",
         "confidence": "high", "break_pos": 400},
        {"assembly": "a", "contig": "c1", "break_id": "j2", "action": "break",
         "confidence": "medium", "break_pos": 700}])
    assert main(["break", "--results", str(res), "-a", "a"]) == 0
    agp = res / "a" / "a.broken.agp"
    assert [p.name for p in breaker.read_break_agp(agp)] == ["c1_b1", "c1_b2", "c2"]
    assert main(["break", "--results", str(res), "-a", "a", "--min-confidence", "medium"]) == 0
    assert [p.name for p in breaker.read_break_agp(agp)] == ["c1_b1", "c1_b2", "c1_b3", "c2"]
    edited = tmp_path / "edited.tsv"
    _misjoin_tsv(edited, [])
    assert main(["break", "--results", str(res), "-a", "a", "--tsv", str(edited)]) == 0
    assert not agp.exists() and not (res / "a" / "a.broken.fasta.gz").exists()
    with pytest.raises(SystemExit):
        main(["break", "--results", str(res)])                      # no -a
    with pytest.raises(SystemExit):
        main(["break", "--results", str(res), "-a", "zz"])
    with pytest.raises(SystemExit):
        main(["break", str(fasta), "--results", str(res), "-a", "a"])


# ---------------------------------------------------------------------------
# Alignments lifted through a break AGP
# ---------------------------------------------------------------------------
def test_read_break_agp_refuses_other_agps(tmp_path):
    agp = tmp_path / "x.agp"
    agp.write_text("s1\t1\t100\t1\tW\tc1\t1\t100\t+\ns1\t101\t200\t2\tN\t100\tscaffold\tyes\tna\n")
    with pytest.raises(ValueError, match="not a break AGP"):
        breaker.read_break_agp(agp)
    agp.write_text("s1\t1\t100\t1\tW\tc1\t1\t100\t-\n")
    with pytest.raises(ValueError, match="not a break AGP"):
        breaker.read_break_agp(agp)


@pytest.mark.skipif(shutil.which("samtools") is None, reason="samtools not installed")
def test_lift_alignment(tmp_path):
    pysam = pytest.importorskip("pysam")
    header = pysam.AlignmentHeader.from_dict(
        {"HD": {"VN": "1.6", "SO": "coordinate"},
         "SQ": [{"SN": "c1", "LN": 1000}, {"SN": "c2", "LN": 300}]})
    src = tmp_path / "in.bam"

    def rec(name, tid, pos, n=50, flag=0, sa=None):
        r = pysam.AlignedSegment(header)
        r.query_name, r.flag, r.reference_id, r.reference_start = name, flag, tid, pos
        r.mapping_quality = 60
        r.cigarstring = f"{n}M"
        r.query_sequence = "A" * n
        r.query_qualities = pysam.qualitystring_to_array("I" * n)
        if sa:
            r.set_tag("SA", sa)
        return r

    with pysam.AlignmentFile(str(src), "wb", header=header) as f:
        f.write(rec("r1", 0, 100, sa="c1,621,+,50M,60,0;c2,11,-,50M,60,0;c1,481,+,50M,60,0;"))
        f.write(rec("r2", 0, 480))                     # crosses the cut at 500: dropped
        f.write(rec("r3", 0, 620, flag=2048))          # supplementary of r1
        f.write(rec("r4", 1, 10))
        u = pysam.AlignedSegment(header)
        u.query_name, u.flag, u.reference_id, u.reference_start = "r5", 4, -1, -1
        u.query_sequence = "C" * 10
        f.write(u)
    pysam.index(str(src))
    agp = tmp_path / "b.agp"
    agp.write_text("##agp-version\t2.1\n"
                   "c1_b1\t1\t500\t1\tW\tc1\t1\t500\t+\n"
                   "c1_b2\t1\t500\t1\tW\tc1\t501\t1000\t+\n"
                   "c2\t1\t300\t1\tW\tc2\t1\t300\t+\n")
    out = tmp_path / "out.bam"
    counts = breaker.lift_alignment(src, breaker.read_break_agp(agp), out)
    assert counts == {"kept": 4, "dropped": 1}
    assert Path(str(out) + ".bai").exists()
    with pysam.AlignmentFile(str(out)) as f:
        assert list(f.references) == ["c1_b1", "c1_b2", "c2"]
        assert list(f.lengths) == [500, 500, 300]
        got = {(r.query_name, r.reference_name, r.reference_start) for r in f.fetch(until_eof=True)}
        r1 = next(r for r in f.fetch("c1_b1") if r.query_name == "r1")
        assert r1.get_tag("SA") == "c1_b2,121,+,50M,60,0;c2,11,-,50M,60,0;"
        assert r1.query_sequence == "A" * 50 and r1.mapping_quality == 60
    assert got == {("r1", "c1_b1", 100), ("r3", "c1_b2", 120), ("r4", "c2", 10),
                   ("r5", None, -1)}


# ---------------------------------------------------------------------------
# Cache keys
# ---------------------------------------------------------------------------
def test_depth_cache_follows_assembly_content(tmp_path):
    from dnadis.analysis import read_depth as rd
    asm, reads = tmp_path / "a.fa", tmp_path / "r.fq"
    asm.write_text(">c\nACGT\n")
    reads.write_text("@r\nA\n+\nI\n")
    meta = rd._run_settings(reads, asm, "lrhq", None, None, 1000)
    assert rd._metadata_matches(meta, rd._run_settings(reads, asm, "lrhq", None, None, 1000), True)
    legacy = {k: v for k, v in meta.items() if k != "assembly_fingerprint"}
    asm.write_text(">c\nACGTACGT\n")                   # overwritten in place
    wanted = rd._run_settings(reads, asm, "lrhq", None, None, 1000)
    assert not rd._metadata_matches(meta, wanted, True)
    assert rd._metadata_matches(legacy, wanted, True)  # older records: path only


def test_compleasm_and_centrifuger_cache_records(tmp_path):
    import os
    from dnadis.detection import cobiont, compleasm
    fa = tmp_path / "a.fa"
    fa.write_text(">c\nACGT\n")
    out = tmp_path / "cm"
    out.mkdir()
    summary = out / "summary.txt"
    summary.write_text("x")
    inputs = compleasm._compleasm_inputs(fa, "embryophyta", None)
    assert compleasm._compleasm_cache_matches(out, summary, fa, inputs)   # no record, newer
    os.utime(summary, (1, 1))
    assert not compleasm._compleasm_cache_matches(out, summary, fa, inputs)
    compleasm._write_compleasm_inputs(out, inputs)
    assert compleasm._compleasm_cache_matches(out, summary, fa, inputs)
    other = compleasm._compleasm_inputs(fa, "viridiplantae", None)
    assert not compleasm._compleasm_cache_matches(out, summary, fa, other)

    res = tmp_path / "centrifuger_results.tsv"
    res.write_text("readID\tseqID\ttaxID\n" "c1\tx\t3\n" "c2\tunclassified\t0\n")
    key = {"query_sha1": "s", "index": "/idx"}
    assert cobiont._centrifuger_cache_matches(res, key, {"c1": 1, "c2": 1})
    assert not cobiont._centrifuger_cache_matches(res, key, {"c1": 1, "c3": 1})
    cobiont._inputs_record(res).write_text(json.dumps(key))
    assert cobiont._centrifuger_cache_matches(res, key, {"zz": 1})
    assert not cobiont._centrifuger_cache_matches(res, {**key, "query_sha1": "t"}, {"zz": 1})


# ---------------------------------------------------------------------------
# Seeding the scaffold folder
# ---------------------------------------------------------------------------
def test_seed_from_assess_unbroken(tmp_path):
    from dnadis import scaffold as sc
    res = tmp_path / "res"
    rd_dir = res / "a" / "a_classification" / "read_depth"
    rd_dir.mkdir(parents=True)
    (rd_dir / "aligned_reads.sorted.bam").write_bytes(b"bam")
    (rd_dir / "alignment_metadata.json").write_text("{}")
    (res / "a" / "a_classification" / "scaffolding").mkdir()
    (res / "a" / "a_classification" / "scaffolding" / "x").write_text("x")
    (res / "a" / "a.all_vs_ref.paf.gz").write_bytes(b"paf")
    (res / "reference").mkdir()
    (res / "reference" / "reference.ref_lengths.tsv").write_text("r")
    fa = tmp_path / "a.fa"
    fa.touch()
    scaf = res / "scaffold"
    sc.seed_from_assess(res, scaf, [sc.ScaffoldInput("a", fa, None, fa)])
    dst = scaf / "a" / "a_classification" / "read_depth"
    assert (dst / "aligned_reads.sorted.bam").stat().st_ino == \
        (rd_dir / "aligned_reads.sorted.bam").stat().st_ino     # hard link
    meta = dst / "alignment_metadata.json"
    assert meta.stat().st_ino != (rd_dir / "alignment_metadata.json").stat().st_ino  # copy
    assert (scaf / "a" / "a.all_vs_ref.paf.gz").exists()
    assert (scaf / "reference" / "reference.ref_lengths.tsv").exists()
    assert not (scaf / "a" / "a_classification" / "scaffolding").exists()
    meta.write_text('{"own": 1}')                    # the scaffold run's own file is kept
    sc.seed_from_assess(res, scaf, [sc.ScaffoldInput("a", fa, None, fa)])
    assert meta.read_text() == '{"own": 1}'
    import os
    src_bam = rd_dir / "aligned_reads.sorted.bam"    # a re-assessment realigned
    src_bam.unlink()
    src_bam.write_bytes(b"new")
    (rd_dir / "alignment_metadata.json").write_text('{"new": 1}')
    for p in (src_bam, rd_dir / "alignment_metadata.json"):
        os.utime(p, ns=(1, meta.stat().st_mtime_ns + 10**9))
    sc.seed_from_assess(res, scaf, [sc.ScaffoldInput("a", fa, None, fa)])
    assert meta.read_text() == '{"new": 1}'
    assert (dst / "aligned_reads.sorted.bam").stat().st_ino == src_bam.stat().st_ino


@pytest.mark.skipif(shutil.which("samtools") is None, reason="samtools not installed")
def test_lift_read_alignments_records(tmp_path):
    pysam = pytest.importorskip("pysam")
    from dnadis import scaffold as sc
    from dnadis.analysis import read_depth as rd
    fa = tmp_path / "a.fa"
    fa.write_text(">h1tg1\n" + "A" * 1000 + "\n>h2tg1\n" + "C" * 1000 + "\n")
    reads = tmp_path / "r.fq"
    reads.write_text("@r\nA\n+\nI\n")
    src = tmp_path / "src"
    src.mkdir()
    header = pysam.AlignmentHeader.from_dict(
        {"SQ": [{"SN": "h1tg1", "LN": 1000}, {"SN": "h2tg1", "LN": 1000}]})
    for bam in (src / "aligned_reads.sorted.bam", src / rd.HAPLOTYPE_BAM):
        with pysam.AlignmentFile(str(bam), "wb", header=header) as f:
            r = pysam.AlignedSegment(header)
            r.query_name, r.reference_id, r.reference_start = "r", 0, 100
            r.cigarstring, r.query_sequence = "10M", "A" * 10
            f.write(r)
        pysam.index(str(bam))
    rd.write_alignment_metadata(src / "alignment_metadata.json", reads, fa, "lrhq", None,
                                False, window_size=1000)
    groups = {"1": ["h1tg1"], "2": ["h2tg1"]}
    hap_rec = rd._haplotype_record(reads, fa, "lrhq", None, None, False, r"^h(\d+)tg",
                                   groups, [], None)
    (src / rd.HAPLOTYPE_RECORD).write_text(json.dumps(hap_rec))
    broken = tmp_path / "a.broken.fasta"
    broken.write_text(">h1tg1_b1\n" + "A" * 500 + "\n>h1tg1_b2\n" + "A" * 500 +
                      "\n>h2tg1\n" + "C" * 1000 + "\n")
    agp = tmp_path / "a.broken.agp"
    agp.write_text("h1tg1_b1\t1\t500\t1\tW\th1tg1\t1\t500\t+\n"
                   "h1tg1_b2\t1\t500\t1\tW\th1tg1\t501\t1000\t+\n"
                   "h2tg1\t1\t1000\t1\tW\th2tg1\t1\t1000\t+\n")
    dst = tmp_path / "dst"
    si = sc.ScaffoldInput("a", fa, reads, broken, agp)
    sc.lift_read_alignments(src, dst, si)
    # the depth step accepts the lifted alignment for the broken FASTA
    assert rd.check_alignment_cache(dst / "aligned_reads.sorted.bam",
                                    dst / "alignment_metadata.json", reads, broken, "lrhq", None)
    lengths = {"h1tg1_b1": 500, "h1tg1_b2": 500, "h2tg1": 1000}
    new_groups = {"1": ["h1tg1_b1", "h1tg1_b2"], "2": ["h2tg1"]}
    wanted = rd._haplotype_record(reads, broken, "lrhq", None, None, False, r"^h(\d+)tg",
                                  new_groups, [], None)
    stored = json.loads((dst / rd.HAPLOTYPE_RECORD).read_text())
    assert rd._record_matches(stored, wanted)
    assert rd.haplotype_alignment(dst) is not None
    for bam in (dst / "aligned_reads.sorted.bam", dst / rd.HAPLOTYPE_BAM):
        with pysam.AlignmentFile(str(bam)) as f:
            assert dict(zip(f.references, f.lengths)) == lengths
    # a second call with the same inputs keeps the lift; a FASTA rewritten
    # with the same content keeps it too, with the per-haplotype stamp updated
    (dst / "depth.regions.bed.gz").write_text("x")
    broken.write_text(broken.read_text())
    import os
    os.utime(broken, ns=(1, 10**18))
    sc.lift_read_alignments(src, dst, si)
    assert (dst / "depth.regions.bed.gz").exists()
    wanted = rd._haplotype_record(reads, broken, "lrhq", None, None, False, r"^h(\d+)tg",
                                  new_groups, [], None)
    assert rd._record_matches(json.loads((dst / rd.HAPLOTYPE_RECORD).read_text()), wanted)
    # an AGP of other pieces than the FASTA's is refused, and nothing is left
    other = tmp_path / "other.agp"
    other.write_text("h1tg1_b1\t1\t400\t1\tW\th1tg1\t1\t400\t+\n"
                     "h1tg1_b2\t1\t600\t1\tW\th1tg1\t401\t1000\t+\n"
                     "h2tg1\t1\t1000\t1\tW\th2tg1\t1\t1000\t+\n")
    with pytest.raises(ValueError, match="not the sequences"):
        sc.lift_read_alignments(src, tmp_path / "d3", sc.ScaffoldInput("a", fa, reads, broken, other))
    assert not (tmp_path / "d3").exists()
    other.write_text("h1tg1_b1\t1\t500\t1\tW\tzz\t1\t500\t+\n")
    with pytest.raises(ValueError, match="outside the aligned contigs"):
        sc.lift_read_alignments(src, tmp_path / "d3", sc.ScaffoldInput("a", fa, reads, broken, other))
    # an alignment of another FASTA is not lifted
    with pytest.raises(ValueError, match="alignment"):
        sc.lift_read_alignments(src, tmp_path / "d2", sc.ScaffoldInput("a", broken, reads, fa, agp))


# ---------------------------------------------------------------------------
# The assess misjoin step against the fusion-only check
# ---------------------------------------------------------------------------
@pytest.mark.skipif(shutil.which("minimap2") is None, reason="minimap2 not installed")
def test_assess_misjoin_step_matches_fusion_check(tmp_path):
    from dnadis.assess import break_assemblies, run_misjoin_calls
    rng = random.Random(7)
    chr1, chr2, chr3 = (_rand(400_000, rng) for _ in range(3))
    fused = chr1[:200_000] + chr2[200_000:]
    other = chr1[200_000:] + chr3[:200_000]
    root = tmp_path / "out"
    inputs = tmp_path / "inputs"
    inputs.mkdir()
    blocks = [
        blk("ptgX", "chr1A", "+", 0, 190_000, 0, 190_000, length=400_000),
        blk("ptgX", "chr2A", "+", 210_000, 400_000, 210_000, 400_000, length=400_000),
        blk("ptgY", "chr1A", "+", 0, 190_000, 200_000, 390_000, length=400_000),
        blk("ptgY", "chr3A", "+", 210_000, 400_000, 10_000, 200_000, length=400_000),
    ]
    seqs = {"tgt": {"ptgX": fused, "ptgY": other}}
    _write_assembly(root, "tgt", {"chr1A_f1": fused, "chr1A_f2": other}, [
        {"contig": "chr1A_f1", "original_name": "ptgX", "classification": "chrom_assigned",
         "assigned_subgenome": "A", "length": 400_000, "reversed": "no"},
        {"contig": "chr1A_f2", "original_name": "ptgY", "classification": "chrom_assigned",
         "assigned_subgenome": "A", "length": 400_000, "reversed": "no"},
    ], blocks)
    for k, name in enumerate(["sisA", "sisB"]):
        s = {c: _mutate(q, 0.01 + k * 0.002, rng)
             for c, q in (("chr1A", chr1), ("chr2A", chr2), ("chr3A", chr3))}
        seqs[name] = {c.lower(): q for c, q in s.items()}
        _write_assembly(root, name, s, [
            {"contig": c, "original_name": c.lower(), "classification": "chrom_assigned",
             "assigned_subgenome": "A", "length": len(q)} for c, q in s.items()])
    assemblies = []
    for name, ss in seqs.items():
        fa = inputs / f"{name}.fa"
        fa.write_text("".join(f">{c}\n{q}\n" for c, q in ss.items()))
        assemblies.append((fa, name, None))
    rearr = root / "tgt" / "tgt.rearrangements.tsv"
    write_rearrangements_tsv(rearr, [_fusion("ptgX", junction=200_000)])

    params = idf.IdentifyParams()
    params.sisters.min_extend = 20_000
    params.sisters.flank = 150_000
    (fusion_row,) = fc.run_fusion_misjoin_check(
        sis.discover_assemblies(root), {"tgt": rearr}, tmp_path / "work1",
        fastas={n: p for p, n, _ in assemblies}, threads=2, params=params)["tgt"]
    write_rearrangements_tsv(rearr, [_fusion("ptgX", junction=200_000)])   # empty columns

    args = _defaults("assess")
    args.threads = 2
    args.misjoin_min_extend = 20_000
    args.misjoin_flank = 150_000
    results = [SimpleNamespace(assembly_name=n, outprefix=root / n / n,
                               rearrangements_tsv=root / n / f"{n}.rearrangements.tsv",
                               mean_chrom_depth=None) for n in seqs]
    tsvs = run_misjoin_calls(args, results, assemblies, tmp_path / "run")
    _, rows = fc.read_rows(rearr)
    keys = ("misjoin_call", "misjoin_action", "misjoin_confidence", "misjoin_break_pos",
            "misjoin_sister_contradict")
    assert {k: rows[0][k] for k in keys} == {k: fusion_row[k] for k in keys}
    _, calls = fc.read_rows(tsvs["tgt"])
    assert {r["contig"] for r in calls} == {"ptgX", "ptgY"}      # every contig called
    assert set(tsvs) == {"tgt", "sisA", "sisB"}

    # --break at "any": the sister-only ptgX break (medium) is applied
    args.break_min_confidence = "any"
    out = break_assemblies(args, results, assemblies, tsvs)
    assert set(out) == {"tgt"}
    pieces = breaker.read_break_agp(out["tgt"][1])
    assert {p.contig for p in pieces if p.name != p.contig} == {"ptgX"}
    # at "high" (no reads) nothing is broken, and the earlier files go
    args.break_min_confidence = "high"
    assert break_assemblies(args, results, assemblies, tsvs) == {}
    assert not out["tgt"][0].exists() and not out["tgt"][1].exists()
    # an assembly that failed in this run keeps no broken files of an earlier one
    args.break_min_confidence = "any"
    out = break_assemblies(args, results, assemblies, tsvs)
    assert out["tgt"][0].exists()
    assert break_assemblies(args, [r for r in results if r.assembly_name != "tgt"],
                            assemblies, tsvs, root) == {}
    assert not out["tgt"][0].exists() and not out["tgt"][1].exists()


def test_scaffold_fusion_check_uses_the_assessed_misjoin_settings(tmp_path, monkeypatch):
    seen = {}

    def fake(outputs, rearr, work, **kw):
        seen.update(kw)
        return {}

    monkeypatch.setattr(fc, "run_fusion_misjoin_check", fake)
    results = [SimpleNamespace(assembly_name="a", outprefix=tmp_path / "a" / "a",
                               rearrangements_tsv=None, mean_chrom_depth=None)]
    args = _defaults("assess")                       # the record holds the misjoin_* options
    args.misjoin_flank = 123_000
    args.misjoin_derived = ["a=b"]
    args.misjoin_exclude_sister = ["c"]
    cli._run_fusion_misjoin_check(args, results, [(tmp_path / "a.fa", "a", None)], tmp_path,
                                  None, None, telomere_motif="TTAGGG",
                                  run_paths={"a": tmp_path / "x.hap1.fa"})
    assert seen["params"].sisters.flank == 123_000
    assert seen["params"].telomere_motif == "TTAGGG"
    assert seen["run_paths"] == {"a": tmp_path / "x.hap1.fa"}
    assert seen["derived_pairs"] == [("a", "b")] and seen["same_run_sisters"] is False
    assert seen["exclude_sisters"] == ["c"]
    bare = _defaults("dnadis")                       # the bare command: defaults
    cli._run_fusion_misjoin_check(bare, results, [(tmp_path / "a.fa", "a", None)], tmp_path,
                                  None, None)
    assert seen["params"] == idf.IdentifyParams() and seen["derived_pairs"] == []
    seen.clear()
    args.misjoin_derived = ["no-equals"]             # refused: logged, the run goes on
    cli._run_fusion_misjoin_check(args, results, [(tmp_path / "a.fa", "a", None)], tmp_path,
                                  None, None)
    assert not seen


def test_assess_sister_results_without_assemblies_stops_at_start(tmp_path):
    args = _defaults("assess")
    args.misjoin_sister_results = [tmp_path / "typo"]
    with pytest.raises(SystemExit, match="no such folder"):
        cli.finish_assess_args(args)
    args = _defaults("assess")
    args.misjoin_sister_results = [tmp_path / "typo"]
    args.skip_misjoin = True                          # not checked when the step is off
    cli.finish_assess_args(args)


def test_assess_skip_misjoin_is_recorded_for_scaffold():
    args = _defaults("assess")
    args.skip_misjoin = True
    cli.finish_assess_args(args)
    assert args.skip_fusion_misjoin_check is True    # scaffold skips its fusion check too
    args = _defaults("assess")
    args.skip_fusion_misjoin_check = True
    cli.finish_assess_args(args)
    assert args.skip_misjoin is True
