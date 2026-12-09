#!/usr/bin/env python3
"""
Streaming read sampling for the read depth phase.

``sample_fastq()`` copies FASTQ records from one stream to another, keeping
either each read with a fixed probability (``bernoulli``) or the first reads
up to a base budget (``head``). It sits between the decompressor and the
mapper's stdin, so the reads are read once and never written to disk.
``estimate_fastq_bases()`` estimates a gzipped FASTQ's total bases from its
first reads, for the Bernoulli probability.

Run as ``python -m dnadis.analysis.read_stream`` for the same steps as shell
filters (used by ``benchmarks/read_depth``).
"""
from __future__ import annotations

import argparse
import gzip
import io
import json
import os
import random
import sys
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import BinaryIO, List, Optional

from dnadis.utils.io_utils import have_exe

SAMPLE_MODES = ("head", "bernoulli")


# ---------------------------------------------------------------------------
# Decompression
# ---------------------------------------------------------------------------

def is_gzip(path: Path) -> bool:
    with open(path, "rb") as fh:
        return fh.read(2) == b"\x1f\x8b"


def is_bgzf(path: Path) -> bool:
    """True for a BGZF file (gzip member with the ``BC`` extra subfield)."""
    with open(path, "rb") as fh:
        head = fh.read(18)
    return (len(head) >= 16 and head[:4] == b"\x1f\x8b\x08\x04"
            and head[12:14] == b"BC")


def decompress_command(path: Path, threads: int = 4) -> Optional[List[str]]:
    """Command that writes the decompressed file to stdout, or None if plain.

    BGZF files decompress in parallel with ``bgzip -@``; other gzip files use
    ISA-L ``igzip`` (several times zlib's speed on one core), then ``pigz``,
    then ``gzip``.
    """
    if not is_gzip(path):
        return None
    if is_bgzf(path) and have_exe("bgzip"):
        return ["bgzip", "-@", str(max(1, threads)), "-dc", str(path)]
    if have_exe("igzip"):
        return ["igzip", "-dc", str(path)]
    if have_exe("pigz"):
        return ["pigz", "-dc", str(path)]
    return ["gzip", "-dc", str(path)]


# ---------------------------------------------------------------------------
# Read base estimate
# ---------------------------------------------------------------------------

@dataclass
class BaseEstimate:
    total_bases: int          # estimated bases in the whole file
    probe_reads: int
    probe_bases: int
    probe_bytes: int          # file bytes (compressed if gzip) the probe read
    file_bytes: int
    exact: bool               # the probe reached the end of the file


def estimate_fastq_bases(path: Path, probe_reads: int = 5000) -> BaseEstimate:
    """Estimate a FASTQ's total bases from the first ``probe_reads`` reads.

    Bases per file byte over the probe (compressed bytes for gzip input),
    times the file size. Reads of one run are interleaved through
    basecaller-ordered files, so the ratio from the first reads holds to a
    few percent; a file of one long-read run then another of short reads
    would be off by more.
    """
    file_bytes = path.stat().st_size
    bases = reads = 0
    with open(path, "rb") as raw:
        fh: BinaryIO = gzip.GzipFile(fileobj=raw) if is_gzip(path) else raw
        exact = True
        while reads < probe_reads:
            header = fh.readline()
            if not header:
                break
            seq = fh.readline()
            fh.readline()
            fh.readline()
            bases += len(seq.rstrip(b"\r\n"))
            reads += 1
        else:
            exact = not fh.readline()
        probe_bytes = raw.tell()
    if exact or probe_bytes <= 0:
        total = bases
    else:
        total = int(bases * file_bytes / probe_bytes)
    return BaseEstimate(total, reads, bases, probe_bytes, file_bytes, exact)


# ---------------------------------------------------------------------------
# Sampling
# ---------------------------------------------------------------------------

@dataclass
class SampleStats:
    mode: str
    reads_in: int = 0
    bases_in: int = 0
    reads_out: int = 0
    bases_out: int = 0
    stopped_early: bool = False
    fraction: Optional[float] = None
    target_bases: Optional[int] = None


def sample_fastq(
    src: BinaryIO,
    dst: BinaryIO,
    mode: str,
    target_bases: Optional[int] = None,
    fraction: Optional[float] = None,
    seed: int = 42,
) -> SampleStats:
    """Copy a sample of 4-line FASTQ records from ``src`` to ``dst``.

    ``head`` keeps reads from the start until ``target_bases`` is reached
    (the read that crosses it is kept) and then stops reading. ``bernoulli``
    keeps each read with probability ``fraction`` and reads to the end.
    ``head`` is a random sample only when file order is unrelated to genome
    position (basecaller output); reads from a coordinate-sorted BAM would
    cover the first contigs only.
    """
    if mode not in SAMPLE_MODES:
        raise ValueError(f"Unknown sample mode {mode!r}; use one of {SAMPLE_MODES}")
    if mode == "head" and (target_bases is None or target_bases <= 0):
        raise ValueError("head sampling needs target_bases > 0")
    if mode == "bernoulli" and (fraction is None or not 0 < fraction <= 1):
        raise ValueError("bernoulli sampling needs 0 < fraction <= 1")
    stats = SampleStats(mode=mode, fraction=fraction, target_bases=target_bases)
    rng = random.Random(seed)
    readline = src.readline
    write = dst.write
    while True:
        header = readline()
        if not header:
            break
        seq = readline()
        plus = readline()
        qual = readline()
        if not qual or header[:1] != b"@" or plus[:1] != b"+":
            raise ValueError(
                f"Malformed FASTQ record {stats.reads_in + 1} (4-line records "
                "required)")
        n = len(seq) - 1 if seq.endswith(b"\n") else len(seq)
        stats.reads_in += 1
        stats.bases_in += n
        if mode == "bernoulli" and rng.random() >= fraction:
            continue
        write(header)
        write(seq)
        write(plus)
        write(qual)
        stats.reads_out += 1
        stats.bases_out += n
        if mode == "head" and stats.bases_out >= target_bases:
            stats.stopped_early = bool(readline())
            break
    return stats


# ---------------------------------------------------------------------------
# Command line (shell filters for benchmarks and debugging)
# ---------------------------------------------------------------------------

def _main(argv: Optional[List[str]] = None) -> int:
    p = argparse.ArgumentParser(prog="python -m dnadis.analysis.read_stream")
    sub = p.add_subparsers(dest="cmd", required=True)

    est = sub.add_parser("estimate", help="Estimate total bases of a FASTQ(.gz)")
    est.add_argument("fastq", type=Path)
    est.add_argument("--probe-reads", type=int, default=5000)

    smp = sub.add_parser("sample", help="FASTQ stdin -> sampled FASTQ stdout")
    smp.add_argument("--mode", choices=SAMPLE_MODES, required=True)
    smp.add_argument("--target-bases", type=int)
    smp.add_argument("--fraction", type=float)
    smp.add_argument("--seed", type=int, default=42)
    smp.add_argument("--stats", type=Path)

    a = p.parse_args(argv)
    if a.cmd == "estimate":
        print(json.dumps(asdict(estimate_fastq_bases(a.fastq, a.probe_reads))))
    elif a.cmd == "sample":
        src = io.BufferedReader(io.FileIO(sys.stdin.fileno(), closefd=False), 1 << 20)
        dst = io.BufferedWriter(io.FileIO(sys.stdout.fileno(), "w", closefd=False), 1 << 20)
        stats = sample_fastq(src, dst, a.mode, a.target_bases, a.fraction, a.seed)
        dst.flush()
        if a.stats:
            a.stats.write_text(json.dumps(asdict(stats), indent=2) + "\n")
        # head mode stops early; exiting closes the pipe and the decompressor
        # upstream ends on SIGPIPE.
        os.close(sys.stdout.fileno())
    return 0


if __name__ == "__main__":
    sys.exit(_main())
