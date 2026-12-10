#!/usr/bin/env python3
"""Unit tests for read depth analysis module."""
import gzip
import textwrap
from pathlib import Path
import sys

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from dnadis.analysis.read_depth import (
    ReadFormat,
    detect_read_format,
    get_minimap2_preset,
    parse_mosdepth_regions,
)
from dnadis.models import DepthStats


def test_detect_read_format_fastq(tmp_path):
    """Test detection of FASTQ format."""
    # Plain FASTQ
    fq = tmp_path / "reads.fq"
    fq.write_text("@read1\nACGT\n+\nIIII\n")
    assert detect_read_format(fq) == ReadFormat.FASTQ

    fq2 = tmp_path / "reads.fastq"
    fq2.write_text("@read1\nACGT\n+\nIIII\n")
    assert detect_read_format(fq2) == ReadFormat.FASTQ


def test_detect_read_format_fastq_gz(tmp_path):
    """Test detection of gzipped FASTQ format."""
    # Gzipped FASTQ
    fq_gz = tmp_path / "reads.fq.gz"
    with gzip.open(fq_gz, "wt") as fh:
        fh.write("@read1\nACGT\n+\nIIII\n")
    assert detect_read_format(fq_gz) == ReadFormat.FASTQ_GZ

    fq_gz2 = tmp_path / "reads.fastq.gz"
    with gzip.open(fq_gz2, "wt") as fh:
        fh.write("@read1\nACGT\n+\nIIII\n")
    assert detect_read_format(fq_gz2) == ReadFormat.FASTQ_GZ


def test_get_minimap2_preset():
    """Test minimap2 preset mapping for different read types."""
    assert get_minimap2_preset("lrhq") == "lr:hqae"
    assert get_minimap2_preset("r9") == "map-ont"
    assert get_minimap2_preset("sr") == "sr"
    # Unknown type should raise ValueError
    with pytest.raises(ValueError, match="Invalid reads_type"):
        get_minimap2_preset("unknown")


def test_parse_mosdepth_regions(tmp_path):
    """Test parsing of mosdepth regions.bed.gz output."""
    regions_file = tmp_path / "depth.regions.bed.gz"

    # Create mock mosdepth output
    # Format: chrom, start, end, depth
    regions_data = textwrap.dedent("""
        contigA\t0\t1000\t50.0
        contigA\t1000\t2000\t55.0
        contigA\t2000\t3000\t45.0
        contigB\t0\t1000\t5.0
        contigB\t1000\t2000\t0.5
    """).strip()

    with gzip.open(regions_file, "wt") as fh:
        fh.write(regions_data + "\n")

    contig_lengths = {"contigA": 3000, "contigB": 2000}

    result = parse_mosdepth_regions(regions_file, contig_lengths)

    assert "contigA" in result
    assert "contigB" in result

    # Check contigA stats
    stats_a = result["contigA"]
    assert isinstance(stats_a, DepthStats)
    assert stats_a.mean_depth == 50.0  # (50*1000 + 55*1000 + 45*1000) / 3000 = 50
    assert stats_a.median_depth == 50.0
    assert stats_a.min_depth == 45.0
    assert stats_a.max_depth == 55.0
    assert stats_a.breadth_1x == 1.0  # All windows >= 1x
    assert stats_a.breadth_10x == 1.0  # All windows >= 10x

    # Check contigB stats (partial coverage)
    stats_b = result["contigB"]
    assert stats_b.min_depth == 0.5
    assert stats_b.max_depth == 5.0
    assert stats_b.breadth_1x == 0.5  # Only first window >= 1x
    assert stats_b.breadth_10x == 0.0  # No windows >= 10x


def test_parse_mosdepth_regions_empty_contig(tmp_path):
    """Test handling of contigs with no coverage data."""
    regions_file = tmp_path / "depth.regions.bed.gz"

    # Only contigA has data
    regions_data = "contigA\t0\t1000\t30.0\n"
    with gzip.open(regions_file, "wt") as fh:
        fh.write(regions_data)

    contig_lengths = {"contigA": 1000, "contigB": 500}

    result = parse_mosdepth_regions(regions_file, contig_lengths)

    # contigB should have zero stats
    stats_b = result["contigB"]
    assert stats_b.mean_depth == 0.0
    assert stats_b.median_depth == 0.0
    assert stats_b.breadth_1x == 0.0
    assert stats_b.breadth_10x == 0.0


def test_depth_stats_dataclass():
    """Test DepthStats dataclass creation and attributes."""
    stats = DepthStats(
        mean_depth=45.5,
        median_depth=42.0,
        std_depth=5.2,
        min_depth=10.0,
        max_depth=80.0,
        breadth_1x=0.95,
        breadth_10x=0.85,
    )

    assert stats.mean_depth == 45.5
    assert stats.median_depth == 42.0
    assert stats.std_depth == 5.2
    assert stats.min_depth == 10.0
    assert stats.max_depth == 80.0
    assert stats.breadth_1x == 0.95
    assert stats.breadth_10x == 0.85


def test_parse_mosdepth_varying_window_sizes(tmp_path):
    """Test parsing with varying window sizes (e.g., at contig ends)."""
    regions_file = tmp_path / "depth.regions.bed.gz"

    # Last window is smaller (contig doesn't divide evenly)
    regions_data = textwrap.dedent("""
        contigA\t0\t1000\t20.0
        contigA\t1000\t2000\t30.0
        contigA\t2000\t2500\t40.0
    """).strip()

    with gzip.open(regions_file, "wt") as fh:
        fh.write(regions_data + "\n")

    contig_lengths = {"contigA": 2500}

    result = parse_mosdepth_regions(regions_file, contig_lengths)

    stats = result["contigA"]
    # Weighted mean: (20*1000 + 30*1000 + 40*500) / 2500 = 28.0
    assert abs(stats.mean_depth - 28.0) < 0.01
    assert stats.min_depth == 20.0
    assert stats.max_depth == 40.0


# ---------------------------------------------------------------------------
# Streaming pipeline (synthetic genome; needs a mapper, samtools, mosdepth)
# ---------------------------------------------------------------------------

import json  # noqa: E402
import random  # noqa: E402
import subprocess  # noqa: E402

from dnadis.analysis.read_depth import (  # noqa: E402
    mark_read_tests_done,
    _metadata_matches,
    _run_settings,
    calculate_depth_metrics,
)
from dnadis.utils.io_utils import have_exe  # noqa: E402

_needs_tools = pytest.mark.skipif(
    not ((have_exe("mm2plus") or have_exe("minimap2")) and have_exe("samtools")
         and have_exe("mosdepth") and have_exe("bgzip")),
    reason="needs mm2plus or minimap2, samtools, mosdepth and bgzip")


def _synthetic(tmp_path, coverage=30, read_len=20_000, ordered=False):
    rng = random.Random(3)
    contigs = {"ctgA": 2_000_000, "ctgB": 1_200_000}
    seqs = {c: "".join(rng.choice("ACGT") for _ in range(n)) for c, n in contigs.items()}
    asm = tmp_path / "asm.fa"
    with open(asm, "w") as fh:
        for c, s in seqs.items():
            fh.write(f">{c}\n{s}\n")
    reads = []
    for c, s in seqs.items():
        for _ in range(coverage * len(s) // read_len):
            st = rng.randrange(len(s) - read_len)
            reads.append((c, st, s[st:st + read_len]))
    if ordered:
        reads.sort(key=lambda r: (r[0], r[1]))
    else:
        rng.shuffle(reads)
    fq = tmp_path / "reads.fq"
    with open(fq, "w") as fh:
        for i, (_, _, r) in enumerate(reads):
            fh.write(f"@r{i}\n{r}\n+\n{'I' * len(r)}\n")
    gz = tmp_path / "reads.fq.gz"
    with open(gz, "wb") as out:
        subprocess.run(["bgzip", "-c", str(fq)], stdout=out, check=True)
    return asm, contigs, fq, gz


@_needs_tools
def test_depth_and_sampling(tmp_path):
    asm, lengths, fq, gz = _synthetic(tmp_path)
    full = calculate_depth_metrics(gz, asm, lengths, tmp_path / "bam", threads=4)
    for c in lengths:
        assert 27 <= full[c].median_depth <= 33
    meta = json.loads((tmp_path / "bam" / "alignment_metadata.json").read_text())
    assert meta["sampling"] is None
    assert meta["map_args"] == ["-x", "lr:hqae", "--rmq=no", "-U50,200"]
    assert not (tmp_path / "bam" / "aligned_reads.sorted.bam").exists()

    for mode, reads in (("head", gz), ("bernoulli", gz), ("head", fq)):
        work = tmp_path / f"s_{mode}_{reads.suffix}"
        got = calculate_depth_metrics(reads, asm, lengths, work, threads=4,
                                      target_coverage=10, sampling=mode)
        meta = json.loads((work / "alignment_metadata.json").read_text())
        assert meta["sampling"] == mode
        assert 8.5 <= meta["sample"]["bases"] / sum(lengths.values()) <= 11.5
        for c in lengths:
            assert 7 <= got[c].median_depth <= 13, (mode, c)

    # Cached: the same settings reuse the output; other mapper settings redo it.
    # (Its BAM is gone, so a run must have recorded the copy read test, as
    # run_assembly() does, for the cache to be reused.)
    out = tmp_path / "bam" / "depth.regions.bed.gz"
    mark_read_tests_done(tmp_path / "bam")
    mtime = out.stat().st_mtime_ns
    calculate_depth_metrics(gz, asm, lengths, tmp_path / "bam", threads=4)
    assert out.stat().st_mtime_ns == mtime
    calculate_depth_metrics(gz, asm, lengths, tmp_path / "bam", threads=4, fast_chaining=False)
    assert out.stat().st_mtime_ns != mtime


@_needs_tools
def test_unaligned_bam_input(tmp_path):
    asm, lengths, fq, _ = _synthetic(tmp_path, coverage=12)
    ubam = tmp_path / "reads.bam"
    subprocess.run(["samtools", "import", "-0", str(fq), "-o", str(ubam)], check=True)
    got = calculate_depth_metrics(ubam, asm, lengths, tmp_path / "ubam", threads=4,
                                  target_coverage=6, sampling="bernoulli")
    for c in lengths:
        assert 4 <= got[c].median_depth <= 8


@_needs_tools
def test_position_ordered_head_sample_is_redone(tmp_path):
    asm, lengths, _, gz = _synthetic(tmp_path, ordered=True)
    work = tmp_path / "ordered"
    got = calculate_depth_metrics(gz, asm, lengths, work, threads=4, target_coverage=10,
                                  sampling="head")
    meta = json.loads((work / "alignment_metadata.json").read_text())
    assert meta["sampling"] == "bernoulli"
    for c in lengths:
        assert got[c].breadth_1x > 0.95
    # The bernoulli redo serves the next head request (no remapping).
    regions = work / "depth.regions.bed.gz"
    mark_read_tests_done(work)
    mtime = regions.stat().st_mtime_ns
    calculate_depth_metrics(gz, asm, lengths, work, threads=4, target_coverage=10,
                            sampling="head")
    assert regions.stat().st_mtime_ns == mtime


@_needs_tools
def test_malformed_reads_fail_without_hanging(tmp_path):
    import threading
    asm, lengths, fq, _ = _synthetic(tmp_path)
    lines = fq.read_text().splitlines(keepends=True)
    lines[6] = "not-a-plus-line\n"  # second record's separator
    bad = tmp_path / "bad.fq"
    bad.write_text("".join(lines))
    bad_gz = tmp_path / "bad.fq.gz"
    with open(bad_gz, "wb") as out:
        subprocess.run(["bgzip", "-c", str(bad)], stdout=out, check=True)
    box = {}
    t = threading.Thread(target=lambda: box.update(r=calculate_depth_metrics(
        bad_gz, asm, lengths, tmp_path / "bad", threads=4, target_coverage=10)), daemon=True)
    t.start()
    t.join(180)
    assert not t.is_alive(), "depth analysis hung on a sampler error"
    assert box["r"] == {}


def test_metadata_cache_rules(tmp_path):
    reads, asm = tmp_path / "r.fq.gz", tmp_path / "a.fa"

    def settings(target=None, sampling="bernoulli", fast=True):
        return _run_settings(reads, asm, "lrhq", target, sampling, 1000, fast)

    # Metadata from before map_args was recorded (lr:hqae) serves any settings.
    legacy = {k: v for k, v in settings().items() if k not in ("sampling", "map_args")}
    assert _metadata_matches(legacy, settings(), check_window=True)
    assert _metadata_matches(settings(), settings(), check_window=True)
    # rasusa-downsampled legacy output is not reproduced: redo it
    legacy_ds = {**legacy, "target_coverage": 20.0}
    assert not _metadata_matches(legacy_ds, settings(20.0), check_window=True)
    assert not _metadata_matches(settings(20.0, "head"), settings(20.0, "bernoulli"),
                                 check_window=True)
    assert not _metadata_matches(settings(fast=False), settings(), check_window=True)
    assert not _metadata_matches(settings(), settings(fast=False), check_window=True)


def test_fast_chaining_map_args():
    from dnadis.analysis.read_depth import get_map_args
    assert get_map_args("lrhq") == ["-x", "lr:hqae"]
    assert get_map_args("lrhq", fast_chaining=True) == ["-x", "lr:hqae", "--rmq=no", "-U50,200"]
    # Only lrhq has fast settings.
    assert get_map_args("r9", fast_chaining=True) == ["-x", "map-ont"]


@_needs_tools
def test_fast_chaining_depth(tmp_path):
    asm, lengths, _, gz = _synthetic(tmp_path)
    work = tmp_path / "fast"
    got = calculate_depth_metrics(gz, asm, lengths, work, threads=4, keep_bam=True)  # fast chaining is the default
    meta = json.loads((work / "alignment_metadata.json").read_text())
    assert meta["map_args"][-2:] == ["--rmq=no", "-U50,200"]
    assert (work / "aligned_reads.sorted.bam").exists()
    for c in lengths:
        assert 27 <= got[c].median_depth <= 33
