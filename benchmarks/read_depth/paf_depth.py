#!/usr/bin/env python3
"""Window depth from minimap2 PAF (benchmark only; not part of dnadis).

Usage: mm2plus ... --secondary=no ASM READS | paf_depth.py --fai ASM.fai -o depth.regions.bed.gz

Accumulates primary mapping intervals into mean depth per window, written in
mosdepth's regions format. Benchmarked as a replacement for alignment + sort +
mosdepth and rejected: on maize it matched on chromosomes but was off by tens
of percent on repeat-rich scaffolds (README.md).
"""
from __future__ import annotations

import argparse
import gzip
import json
import sys
from pathlib import Path
from typing import Dict, Iterable, List

import numpy as np



class PafDepth:
    """Window mean depth from minimap2 PAF mapping intervals.

    Counts primary records (``tp:A:P``, which includes minimap2's
    supplementary pieces, as mosdepth's default flag filter does) over the
    target interval, at any MAPQ. Chaining-only PAF intervals include the
    small indels inside a chain; mosdepth skips deletions, so depths differ
    by about the reads' deletion rate.
    """

    def __init__(self, contig_lengths: Dict[str, int], window: int = 1000):
        if window <= 0:
            raise ValueError("window must be > 0")
        self.lengths = dict(contig_lengths)
        self.window = window
        self._starts: Dict[str, List[int]] = {c: [] for c in self.lengths}
        self._ends: Dict[str, List[int]] = {c: [] for c in self.lengths}
        self.records = 0
        self.primary = 0
        self.unknown_targets = 0

    def add_line(self, line: str) -> None:
        f = line.split("\t", 13)
        if len(f) < 12:
            return
        self.records += 1
        if "tp:A:S" in line or "tp:A:i" in line:
            return
        starts = self._starts.get(f[5])
        if starts is None:
            self.unknown_targets += 1
            return
        self.primary += 1
        starts.append(int(f[7]))
        self._ends[f[5]].append(int(f[8]))

    def add_lines(self, lines: Iterable[str]) -> None:
        for line in lines:
            self.add_line(line)

    def window_depths(self) -> Dict[str, np.ndarray]:
        """Mean depth per window for each contig (last window truncated)."""
        out: Dict[str, np.ndarray] = {}
        w = self.window
        for contig, length in self.lengths.items():
            bounds = np.minimum(np.arange(0, length + w, w, dtype=np.int64), length)
            bounds = np.unique(bounds)
            if len(bounds) < 2:
                out[contig] = np.zeros(0)
                continue
            s = np.sort(np.asarray(self._starts[contig], dtype=np.int64))
            e = np.sort(np.asarray(self._ends[contig], dtype=np.int64))
            # Coverage integral F(x) = sum(max(0, x - s)) - sum(max(0, x - e)).
            F = (_ramp_sum(s, bounds) - _ramp_sum(e, bounds)).astype(np.float64)
            out[contig] = np.diff(F) / np.diff(bounds)
        return out

    def write_regions(self, path: Path) -> None:
        """Write a mosdepth-style ``regions.bed.gz`` (contigs in input order)."""
        w = self.window
        with gzip.open(path, "wt", compresslevel=3) as fh:
            for contig, depths in self.window_depths().items():
                length = self.lengths[contig]
                for i, d in enumerate(depths):
                    start = i * w
                    end = min(start + w, length)
                    fh.write(f"{contig}\t{start}\t{end}\t{d:.2f}\n")


def _ramp_sum(points: np.ndarray, xs: np.ndarray) -> np.ndarray:
    """sum(max(0, x - p) for p in points) for each x (points sorted)."""
    if len(points) == 0:
        return np.zeros(len(xs), dtype=np.int64)
    csum = np.concatenate(([0], np.cumsum(points)))
    k = np.searchsorted(points, xs, side="left")
    return k * xs - csum[k]


def read_fai(path: Path) -> Dict[str, int]:
    lengths: Dict[str, int] = {}
    with open(path) as fh:
        for line in fh:
            f = line.split("\t")
            lengths[f[0]] = int(f[1])
    return lengths


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--fai", type=Path, required=True)
    ap.add_argument("--window", type=int, default=1000)
    ap.add_argument("-o", "--output", type=Path, required=True)
    a = ap.parse_args()
    depth = PafDepth(read_fai(a.fai), a.window)
    depth.add_lines(sys.stdin)
    depth.write_regions(a.output)
    print(json.dumps({"records": depth.records, "primary": depth.primary,
                      "unknown_targets": depth.unknown_targets}), file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
