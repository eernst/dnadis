#!/usr/bin/env python3
"""Tests for streaming read sampling."""
import gzip
import io
import subprocess
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from dnadis.analysis.read_stream import (  # noqa: E402
    decompress_command,
    estimate_fastq_bases,
    is_bgzf,
    sample_fastq,
)
from dnadis.utils.io_utils import have_exe  # noqa: E402


def _fastq(n, length=lambda i: i + 1):
    return b"".join(
        b"@r%d\n%s\n+\n%s\n" % (i, b"A" * length(i), b"I" * length(i)) for i in range(n))


def test_sample_head_stops_at_target():
    out = io.BytesIO()
    st = sample_fastq(io.BytesIO(_fastq(100)), out, "head", target_bases=50)
    # reads of 1..10 bp: the 10th read crosses 50 bases and is kept
    assert (st.reads_out, st.bases_out, st.stopped_early) == (10, 55, True)
    assert out.getvalue() == _fastq(10)


def test_sample_bernoulli_is_seeded_and_near_fraction():
    data = _fastq(4000, length=lambda i: 10)
    a, b = io.BytesIO(), io.BytesIO()
    st = sample_fastq(io.BytesIO(data), a, "bernoulli", fraction=0.25, seed=7)
    sample_fastq(io.BytesIO(data), b, "bernoulli", fraction=0.25, seed=7)
    assert a.getvalue() == b.getvalue()
    assert st.reads_in == 4000 and not st.stopped_early
    assert 0.22 < st.reads_out / 4000 < 0.28


def test_sample_rejects_multiline_fastq():
    with pytest.raises(ValueError, match="Malformed FASTQ"):
        sample_fastq(io.BytesIO(b"@r\nAC\nGT\n+\nII\nII\n"), io.BytesIO(), "head",
                     target_bases=100)


def test_estimate_fastq_bases(tmp_path):
    data = _fastq(3000, length=lambda i: 100 + i % 50)
    total = sum(100 + i % 50 for i in range(3000))
    plain = tmp_path / "r.fq"
    plain.write_bytes(data)
    gz = tmp_path / "r.fq.gz"
    gz.write_bytes(gzip.compress(data))
    small = estimate_fastq_bases(plain, probe_reads=10_000)
    assert small.exact and small.total_bases == total
    est = estimate_fastq_bases(plain, probe_reads=500)
    assert not est.exact and abs(est.total_bases / total - 1) < 0.05
    assert estimate_fastq_bases(gz, probe_reads=10_000).total_bases == total


def test_decompress_command_picks_bgzip_for_bgzf(tmp_path):
    plain = tmp_path / "r.fq"
    plain.write_bytes(_fastq(10))
    gz = tmp_path / "r.fq.gz"
    gz.write_bytes(gzip.compress(_fastq(10)))
    assert decompress_command(plain) is None
    assert not is_bgzf(gz)
    assert decompress_command(gz)[0] != "bgzip"
    if have_exe("bgzip"):
        bg = tmp_path / "r.bgz.fq.gz"
        with open(bg, "wb") as fh:
            subprocess.run(["bgzip", "-c", str(plain)], stdout=fh, check=True)
        assert is_bgzf(bg)
        assert decompress_command(bg)[0] == "bgzip"
