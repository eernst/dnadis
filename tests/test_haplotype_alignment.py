#!/usr/bin/env python3
"""Per-haplotype read alignment for assemblies holding both haplotypes in one FASTA."""
import gzip
import json
import random
import subprocess
import sys
from collections import Counter
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from dnadis.analysis import read_depth as rd  # noqa: E402
from dnadis.utils.haplotypes import (  # noqa: E402
    compile_haplotype_pattern, haplotype_groups, unmatched_contigs,
)
from dnadis.utils.io_utils import have_exe  # noqa: E402

_needs_tools = pytest.mark.skipif(
    not ((have_exe("mm2plus") or have_exe("minimap2")) and have_exe("samtools")
         and have_exe("mosdepth")),
    reason="needs mm2plus or minimap2, samtools and mosdepth")


# ---------------------------------------------------------------------------
# Groups from contig names
# ---------------------------------------------------------------------------

def test_haplotype_groups_from_hifiasm_names():
    lengths = {"h1tg000001l": 500, "h2tg000001l": 480, "h1tg000002c": 20,
               "h10tg000001l": 400, "ctg_x": 10}
    groups = haplotype_groups(lengths)
    # numeric label order; contigs of no group left out
    assert list(groups) == ["1", "2", "10"]
    assert groups["1"] == ["h1tg000001l", "h1tg000002c"]
    assert unmatched_contigs(lengths, groups) == ["ctg_x"]


def test_haplotype_groups_need_two_large_groups():
    # a primary assembly: no haplotype names
    assert haplotype_groups({"ptg000001l": 100, "ptg000002l": 50}) is None
    # one haplotype only
    assert haplotype_groups({"h1tg000001l": 100, "h1tg000002l": 50}) is None
    # a second group under 10% of the bp is not a haplotype; its contigs are unmatched
    lengths = {"h1tg000001l": 500, "h2tg000001l": 480, "h3tg000001l": 50}
    groups = haplotype_groups(lengths)
    assert list(groups) == ["1", "2"]
    assert unmatched_contigs(lengths, groups) == ["h3tg000001l"]
    assert haplotype_groups({"h1tg000001l": 950, "h2tg000001l": 50}) is None


def test_custom_haplotype_pattern():
    lengths = {"chr1_hapA": 100, "chr1_hapB": 100, "chr2_hapA": 80}
    assert haplotype_groups(lengths) is None
    groups = haplotype_groups(lengths, r"_hap([AB])$")
    assert groups == {"A": ["chr1_hapA", "chr2_hapA"], "B": ["chr1_hapB"]}
    with pytest.raises(ValueError):
        compile_haplotype_pattern(r"_hap[AB]$")        # no capture group
    with pytest.raises(ValueError):
        compile_haplotype_pattern(r"(h)(\d+)tg")       # two
    with pytest.raises(ValueError):
        compile_haplotype_pattern(r"(h")


def test_haplotype_modes():
    split = {"h1tg000001l": 100, "h2tg000001l": 100}
    single = {"ptg000001l": 100}
    assert rd.haplotype_groups_for(split, "off") is None
    assert rd.haplotype_groups_for(single, "auto") is None
    assert list(rd.haplotype_groups_for(split, "auto")) == ["1", "2"]
    with pytest.raises(ValueError):
        rd.haplotype_groups_for(single, "on")
    with pytest.raises(ValueError):
        rd.haplotype_groups_for(split, "maybe")


def test_sample_plan_from_depth_record():
    assert rd._sample_plan(None, 20.0, 1000) is None
    assert rd._sample_plan({"mode": "bernoulli", "fraction": 0.25}, None, 1000) is None
    p = rd._sample_plan({"mode": "bernoulli", "fraction": 0.25}, 20.0, 1000)
    assert (p.mode, p.fraction, p.target_bases, p.seed) == ("bernoulli", 0.25, 20_000, 42)
    p = rd._sample_plan({"mode": "head", "fraction": None}, 20.0, 1000)
    assert (p.mode, p.target_bases) == ("head", 20_000)


def test_haplotype_record_rules(tmp_path):
    reads, asm = tmp_path / "r.fq.gz", tmp_path / "a.fa"
    groups = {"1": ["h1tg1"], "2": ["h2tg1"]}

    def record(sample=None, fast=True, groups=groups, unmatched=(), sampling="bernoulli",
               target=None):
        return rd._haplotype_record(reads, asm, "lrhq", target, sampling, fast,
                                    rd.DEFAULT_HAPLOTYPE_PATTERN, groups, list(unmatched), sample)

    base = record()
    assert rd._record_matches(base, record())
    assert not rd._record_matches(base, record(fast=False))
    assert not rd._record_matches(base, record(groups={"1": ["h1tg1", "h1tg2"], "2": ["h2tg1"]}))
    assert not rd._record_matches(base, record(unmatched=["ctg"]))
    s1 = {"mode": "bernoulli", "fraction": 0.5, "reads": 10}
    assert not rd._record_matches(record(sample=s1, target=10.0),
                                  record(sample={**s1, "fraction": 0.4}, target=10.0))
    assert rd._record_matches(record(sample=s1, target=10.0), record(sample=s1, target=10.0))


# ---------------------------------------------------------------------------
# Alignment (tool-gated)
# ---------------------------------------------------------------------------

def _mutate(seq, rng, rate):
    out = list(seq)
    for i in range(len(out)):
        if rng.random() < rate:
            out[i] = rng.choice([b for b in "ACGT" if b != out[i]])
    return "".join(out)


def _hap_synthetic(tmp_path, coverage=12, read_len=8_000, purged=False):
    """hap1/hap2 copies of one chromosome, identical over the first 80% and
    1% divergent over the rest, plus a contig of neither haplotype.  With
    *purged*, the two haplotype contigs hold different sequence (each region
    kept once), as after purging duplicates."""
    rng = random.Random(11)
    n = 300_000
    hap1 = "".join(rng.choice("ACGT") for _ in range(n))
    cut = n * 4 // 5
    hap2 = ("".join(rng.choice("ACGT") for _ in range(n)) if purged
            else hap1[:cut] + _mutate(hap1[cut:], rng, 0.01))
    other = "".join(rng.choice("ACGT") for _ in range(120_000))
    seqs = {"h1tg000001l": hap1, "h2tg000001l": hap2, "ctg_other": other}
    asm = tmp_path / "asm.fa"
    asm.write_text("".join(f">{c}\n{s}\n" for c, s in seqs.items()))
    reads = []
    for c, s in seqs.items():
        for _ in range(coverage * len(s) // read_len):
            st = rng.randrange(len(s) - read_len)
            reads.append(s[st:st + read_len])
    rng.shuffle(reads)
    fq = tmp_path / "reads.fq"
    fq.write_text("".join(f"@r{i}\n{r}\n+\n{'I' * len(r)}\n" for i, r in enumerate(reads)))
    return asm, {c: len(s) for c, s in seqs.items()}, fq


def _primaries(pysam, bam, contig, start=None, end=None):
    with pysam.AlignmentFile(str(bam)) as f:
        return [r for r in f.fetch(contig, start, end)
                if not (r.is_secondary or r.is_supplementary or r.is_unmapped)]


@_needs_tools
def test_per_haplotype_alignment(tmp_path):
    pysam = pytest.importorskip("pysam")
    asm, lengths, fq = _hap_synthetic(tmp_path)
    work = tmp_path / "depth"
    stats = rd.calculate_depth_metrics(fq, asm, lengths, work, threads=4, keep_bam=True,
                                       haplotype_alignment="auto")
    # depth from the whole-assembly alignment: each read on one haplotype
    assert 8 <= stats["h1tg000001l"].median_depth <= 16
    assert rd.reads_split_by_haplotype(work) is True
    combined = work / "aligned_reads.sorted.bam"
    hap = rd.haplotype_alignment(work)
    assert hap == work / rd.HAPLOTYPE_BAM
    assert rd.evidence_alignment(fq, work) == hap
    assert rd.alignment_assembly(hap) == str(asm.resolve())
    with pysam.AlignmentFile(str(hap)) as f:
        assert sorted(f.references) == sorted(lengths)
    # the identical half: MAPQ 0 in the combined alignment, unique per haplotype
    ident = (20_000, 130_000)
    low = [r.mapping_quality for r in _primaries(pysam, combined, "h1tg000001l", *ident)]
    assert sum(q < 20 for q in low) > 0.8 * len(low)
    for c in ("h1tg000001l", "h2tg000001l"):
        q = [r.mapping_quality for r in _primaries(pysam, hap, c, *ident)]
        assert len(q) > 2 * len(low) * 0.6          # reads of both haplotypes
        assert sum(x >= 20 for x in q) > 0.9 * len(q)
    # every read once per haplotype; once on the contig of neither
    names1 = Counter(r.query_name for r in _primaries(pysam, hap, "h1tg000001l"))
    names2 = Counter(r.query_name for r in _primaries(pysam, hap, "h2tg000001l"))
    other = Counter(r.query_name for r in _primaries(pysam, hap, "ctg_other"))
    assert max(names1.values()) == max(names2.values()) == max(other.values()) == 1
    assert not set(other) & set(names1)
    # per-group scratch removed (mapper logs kept, as alignment.err)
    assert not [p for p in work.glob("hap_*") if not p.name.endswith(".err")]
    with pysam.AlignmentFile(str(hap)) as f:      # unmapped records from one pass only
        unmapped = Counter(r.query_name for r in f.fetch(until_eof=True) if r.is_unmapped)
    assert not unmapped or max(unmapped.values()) == 1

    # cached: reused; removed with the alignment but its record kept, a rerun
    # after the read tests does not realign
    mtime = hap.stat().st_mtime_ns
    rd.calculate_depth_metrics(fq, asm, lengths, work, threads=4, keep_bam=True,
                               haplotype_alignment="auto")
    assert hap.stat().st_mtime_ns == mtime
    rd.mark_read_tests_done(work)
    rd.remove_depth_alignment(work)
    assert not hap.exists() and (work / rd.HAPLOTYPE_RECORD).exists()
    rd.calculate_depth_metrics(fq, asm, lengths, work, threads=4, keep_bam=True,
                               haplotype_alignment="auto")
    assert not hap.exists()
    # off: no per-haplotype alignment, its record removed
    rd.calculate_depth_metrics(fq, asm, lengths, work, threads=4, keep_bam=True,
                               haplotype_alignment="off")
    assert not (work / rd.HAPLOTYPE_RECORD).exists()


@_needs_tools
def test_auto_skips_haplotypes_whose_reads_place(tmp_path):
    asm, lengths, fq = _hap_synthetic(tmp_path, coverage=8, purged=True)
    work = tmp_path / "depth"
    rd.calculate_depth_metrics(fq, asm, lengths, work, threads=4, keep_bam=True,
                               haplotype_alignment="auto")
    assert rd.haplotype_alignment(work) is None
    assert not (work / rd.HAPLOTYPE_RECORD).exists()
    rec = json.loads((work / rd.SPLIT_RECORD).read_text())
    assert rec["mapq20_share"] > 0.9 and rd.reads_split_by_haplotype(work) is False
    # aligned reads as CRAM: decoded with the assembly
    bam = work / "aligned_reads.sorted.bam"
    cram = tmp_path / "aligned.cram"
    subprocess.run(["samtools", "view", "-C", "-T", str(asm), "-o", str(cram), str(bam)],
                   check=True)
    subprocess.run(["samtools", "index", str(cram)], check=True)
    groups = haplotype_groups(lengths)
    assert (rd.measure_mapq_share(cram, lengths, groups, reference=asm)
            == rd.measure_mapq_share(bam, lengths, groups))
    # the record serves after the alignment is removed; on still aligns
    rd.mark_read_tests_done(work)
    rd.remove_depth_alignment(work)
    assert rd.reads_split_by_haplotype(work) is False
    on = tmp_path / "on"
    rd.calculate_depth_metrics(fq, asm, lengths, on, threads=4, keep_bam=True,
                               haplotype_alignment="on")
    assert rd.haplotype_alignment(on) is not None


def test_mapq_share_measure_and_record(tmp_path, monkeypatch):
    pysam = pytest.importorskip("pysam")
    L = 200_000
    header = {"HD": {"VN": "1.6", "SO": "coordinate"},
              "SQ": [{"SN": "h1tg1", "LN": L}, {"SN": "h2tg1", "LN": L}]}
    work = tmp_path / "depth"
    work.mkdir()
    bam = work / "aligned_reads.sorted.bam"
    recs = []
    for tid in (0, 1):
        for start in range(0, L - 1_000, 100):
            recs.append((tid, start, 60 if start % 400 == 0 else 0, 0))   # 25% at MAPQ 60
            if start == 20_000:
                recs.append((tid, start, 0, 256))                      # secondary: not counted
    with pysam.AlignmentFile(str(bam), "wb", header=header) as out:
        for i, (tid, start, q, flag) in enumerate(recs):
            a = pysam.AlignedSegment()
            a.query_name, a.query_sequence = f"r{i}", "A" * 1_000
            a.flag, a.reference_id, a.reference_start = flag, tid, start
            a.cigartuples, a.mapping_quality = [(0, 1_000)], q
            out.write(a)
    pysam.index(str(bam))
    lengths = {"h1tg1": L, "h2tg1": L}
    groups = {"1": ["h1tg1"], "2": ["h2tg1"]}
    n, share = rd.measure_mapq_share(bam, lengths, groups)
    # reads counted once, by start, in 5 windows of 10 kb per contig
    assert n == 2 * rd.SPLIT_WINDOWS * rd.SPLIT_WINDOW_BP // 100
    assert share == pytest.approx(0.25)
    fq = tmp_path / "reads.fq"
    monkeypatch.setattr(rd, "depth_alignment", lambda reads, wd: bam)
    assert rd.haplotype_split_share(fq, work, lengths, groups) == pytest.approx(0.25)
    assert rd.reads_split_by_haplotype(work) is True
    calls = []
    monkeypatch.setattr(rd, "measure_mapq_share", lambda *a: calls.append(a) or (0, None))
    assert rd.haplotype_split_share(fq, work, lengths, groups) == pytest.approx(0.25)
    assert not calls                                        # reused: same BAM stamp
    monkeypatch.setattr(rd, "depth_alignment", lambda reads, wd: None)
    assert rd.haplotype_split_share(fq, work, lengths, groups) == pytest.approx(0.25)
    # other groups (another pattern): the record does not serve them
    assert rd.haplotype_split_share(fq, work, lengths, {"1": ["h1tg1"]}) is None
    (work / rd.SPLIT_RECORD).unlink()
    assert rd.haplotype_split_share(fq, work, lengths, groups) is None
    assert rd.reads_split_by_haplotype(work) is None
    # an aligned-reads input without an index: read from its start
    monkeypatch.undo()
    unindexed = tmp_path / "unindexed.bam"
    unindexed.write_bytes(bam.read_bytes())
    n2, share2 = rd.measure_mapq_share(unindexed, lengths, groups)
    assert n2 == len(recs) - 2 and share2 == pytest.approx(0.25, abs=0.01)
    # short contigs: the windows do not overlap, so no read counts twice
    n3, _ = rd.measure_mapq_share(bam, {"h1tg1": 30_000, "h2tg1": 30_000}, groups)
    assert n3 <= 2 * 30_000 // 100


def test_no_haplotype_alignment_reason():
    from dnadis import cli
    assert cli.no_haplotype_alignment_reason("off", True) == "--haplotype-alignment off"
    assert "place uniquely" in cli.no_haplotype_alignment_reason("auto", False)
    assert "not measured" in cli.no_haplotype_alignment_reason("auto", None)
    assert "failed" in cli.no_haplotype_alignment_reason("auto", True)
    assert "failed" in cli.no_haplotype_alignment_reason("on", False)


@_needs_tools
def test_per_haplotype_alignment_from_aligned_bam(tmp_path):
    pysam = pytest.importorskip("pysam")
    asm, lengths, fq = _hap_synthetic(tmp_path, coverage=6)
    first = tmp_path / "first"
    rd.calculate_depth_metrics(fq, asm, lengths, first, threads=4, keep_bam=True)
    aligned = first / "aligned_reads.sorted.bam"
    work = tmp_path / "from_bam"
    rd.calculate_depth_metrics(aligned, asm, lengths, work, threads=4, keep_bam=True,
                               haplotype_alignment="on")
    hap = rd.haplotype_alignment(work)
    assert hap is not None
    with pysam.AlignmentFile(str(aligned)) as f:
        n_reads = len({r.query_name for r in f.fetch(until_eof=True)})
    names = Counter(r.query_name for r in _primaries(pysam, hap, "h1tg000001l"))
    names.update(r.query_name for r in _primaries(pysam, hap, "ctg_other"))
    assert len(names) == n_reads and max(names.values()) == 1


# ---------------------------------------------------------------------------
# Heterozygosity on one haplotype
# ---------------------------------------------------------------------------

def _write_bam(pysam, path, contig_len, reads):
    header = {"HD": {"VN": "1.6", "SO": "coordinate"},
              "SQ": [{"SN": "chr1", "LN": contig_len}]}
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        for i, (seq, flag) in enumerate(reads):
            a = pysam.AlignedSegment()
            a.query_name = f"r{i}"
            a.query_sequence = seq
            a.flag = flag
            a.reference_id = 0
            a.reference_start = 0
            a.cigartuples = [(0, len(seq))]
            a.mapping_quality = 60
            a.query_qualities = pysam.qualitystring_to_array("I" * len(seq))
            out.write(a)
    pysam.index(str(path))


def test_heterozygosity_depth_scale(tmp_path):
    pysam = pytest.importorskip("pysam")
    from dnadis.analysis import heterozygosity as H
    rng = random.Random(5)
    ref = "".join(rng.choice("ACGT") for _ in range(1_000))
    alt = ref[:300] + ("A" if ref[300] != "A" else "C") + ref[301:]
    # 9 reads: callable at a single-copy depth of 10, not at twice that
    reads = [(sq, f) for sq in (ref, alt) for f in (0, 0x10) for _ in range(2)] + [(ref, 0)]
    bam = tmp_path / "r.bam"
    _write_bam(pysam, bam, len(ref), reads)
    bed = tmp_path / "depth.regions.bed.gz"
    with gzip.open(bed, "wt") as fh:
        fh.write("chr1\t0\t1000\t10\n")
    est = H.estimate_heterozygosity(bam, bed, ["chr1"], 10.0)
    assert (est.het_sites, est.callable_bp) == (1, 1_000)
    est = H.estimate_heterozygosity(bam, bed, ["chr1"], 10.0, depth_scale=2.0)
    assert est.callable_bp == 0
    # the per-haplotype record is kept apart
    rec = tmp_path / "heterozygosity.json"
    H.estimate_heterozygosity_cached(bam, bed, ["chr1"], 10.0, rec)
    assert H.cached_heterozygosity(rec) is not None
    assert H.cached_heterozygosity(rec, haplotypes=True) is None
    bed5 = tmp_path / "depth5.regions.bed.gz"
    with gzip.open(bed5, "wt") as fh:
        fh.write("chr1\t0\t1000\t5\n")
    H.estimate_heterozygosity_cached(bam, bed5, ["chr1"], 5.0, rec, depth_scale=2.0,
                                     haplotypes=True)
    assert json.loads(rec.read_text())["haplotypes"] is True
    assert H.cached_heterozygosity(rec, haplotypes=True).callable_bp == 1_000
    assert H.cached_heterozygosity(rec) is None


# ---------------------------------------------------------------------------
# misjoin identify: alignments found in the results folder
# ---------------------------------------------------------------------------

def _results(tmp_path, name, asm, which):
    from dnadis.misjoin import sisters as sis
    d = tmp_path / name
    work = d / f"{name}_classification" / "read_depth"
    work.mkdir(parents=True)
    for bam_name, record in which:
        bam = work / bam_name
        bam.write_bytes(b"x")
        Path(str(bam) + ".bai").write_bytes(b"x")
        if record == "depth":
            (work / "alignment_metadata.json").write_text(
                json.dumps({"assembly": str(asm.resolve())}))
        elif record == "hap":
            (work / rd.HAPLOTYPE_RECORD).write_text(
                json.dumps({"settings": {"assembly": str(asm.resolve())}}))
    return sis.AssemblyOutputs(name, d)


def test_misjoin_finds_kept_alignments(tmp_path):
    from dnadis.misjoin.identify import discover_read_alignments
    asm = tmp_path / "a.fa"
    asm.write_text(">x\nA\n")
    other = tmp_path / "b.fa"
    other.write_text(">x\nA\n")
    both = _results(tmp_path, "both", asm, [("aligned_reads.sorted.bam", "depth"),
                                             (rd.HAPLOTYPE_BAM, "hap")])
    depth_only = _results(tmp_path, "depth_only", asm, [("aligned_reads.sorted.bam", "depth")])
    none = _results(tmp_path, "none", asm, [])
    targets = {"both": both, "depth_only": depth_only, "none": none}
    got = discover_read_alignments(targets, {}, {})
    assert got["both"].name == rd.HAPLOTYPE_BAM
    assert got["depth_only"].name == "aligned_reads.sorted.bam"
    assert "none" not in got
    # an alignment recorded for another FASTA is not used; --bam wins
    got = discover_read_alignments(targets, {"both": other, "depth_only": asm},
                                   {"none": tmp_path / "given.bam"})
    assert "both" not in got and "none" not in got
    assert got["depth_only"].name == "aligned_reads.sorted.bam"


def test_low_mapq_hint_names_haplotype_alignment(tmp_path, caplog):
    pysam = pytest.importorskip("pysam")
    from dnadis.misjoin.identify import _haplotypes_in_one_alignment
    header = {"HD": {"VN": "1.6"}, "SQ": [{"SN": "h1tg000001l", "LN": 1000},
                                          {"SN": "h2tg000001l", "LN": 1000}]}
    combined = tmp_path / "aligned_reads.sorted.bam"
    hap = tmp_path / rd.HAPLOTYPE_BAM
    for p in (combined, hap):
        with pysam.AlignmentFile(str(p), "wb", header=header):
            pass
    with pysam.AlignmentFile(str(combined)) as f:
        assert _haplotypes_in_one_alignment(f)
    with pysam.AlignmentFile(str(hap)) as f:
        assert not _haplotypes_in_one_alignment(f)


def test_haplotype_for_heterozygosity():
    from dnadis.analysis.heterozygosity import haplotype_for_heterozygosity
    groups = {"1": ["h1a", "h1b"], "2": ["h2a"]}
    lengths = {"h1a": 100, "h1b": 50, "h2a": 200, "u": 999}
    assert haplotype_for_heterozygosity(["h1a", "h1b", "h2a", "u"], groups, lengths) == ("2", ["h2a"])
    assert haplotype_for_heterozygosity(["h1b", "h1a"], groups, lengths) == ("1", ["h1b", "h1a"])
    # a tie, or no chromosome contigs: the first group
    assert haplotype_for_heterozygosity([], groups, lengths) == ("1", [])
    assert haplotype_for_heterozygosity(["x"], {}, lengths) == (None, [])


def test_haplotype_record_follows_assembly_file(tmp_path):
    reads, asm = tmp_path / "r.fq.gz", tmp_path / "a.fa"
    asm.write_text(">h1tg1\nACGT\n")
    groups = {"1": ["h1tg1"], "2": ["h2tg1"]}

    def record():
        return rd._haplotype_record(reads, asm, "lrhq", None, "bernoulli", True,
                                    rd.DEFAULT_HAPLOTYPE_PATTERN, groups, [], None)

    first = record()
    assert rd._record_matches(first, record())
    asm.write_text(">h1tg1\nACGTACGT\n")      # rewritten in place, same names
    assert not rd._record_matches(first, record())
