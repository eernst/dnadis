#!/usr/bin/env python3
"""Sample heterozygosity from the reads aligned to the assembly.

Counts heterozygous sites (two bases each carried by a fair share of the reads)
in windows of the chromosome contigs at single-copy depth.  Where an assembly
holds both haplotypes of a region, the reads split by haplotype between the two
copies and neither copy shows heterozygous sites, so the estimate covers the
single-copy part of the assembly: collapsed haplotypes, or every region of a
haplotype-resolved assembly aligned with one haplotype's contigs only.  In an
allopolyploid with subgenomes assembled apart, it is heterozygosity within
subgenomes.  Substitutions only: indels (mostly homopolymer length errors in
long reads) are not counted.
"""
from __future__ import annotations

import gzip
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Tuple

from dnadis.utils.logging_config import get_logger

logger = get_logger("heterozygosity")

# Windows whose median depth lies within this fraction of single-copy depth
# count as single-copy.
SINGLE_COPY_DEPTH = (0.75, 1.25)
# Bases sampled from those windows, in contiguous stretches of up to
# BLOCK_BP evenly spaced along the chromosomes.  count_coverage walks every
# read overlapping a stretch along its whole length, so scattered 1 kb windows
# cost ~20x their bases with long reads (3 h for 10 Mb at 180x).  Above
# TARGET_DEPTH, fewer bases are sampled (the same read bases).
TARGET_BP = 10_000_000
TARGET_DEPTH = 30.0
BLOCK_BP = 100_000
# A position is callable at >= half single-copy depth (and >= MIN_DEPTH
# reads); heterozygous when its second base is carried by >= MIN_MINOR_READS
# reads and >= MIN_MINOR_FRAC of them.
MIN_DEPTH = 8
MIN_MINOR_READS = 3
MIN_MINOR_FRAC = 0.25


@dataclass
class HeterozygosityEstimate:
    het_sites: int
    callable_bp: int
    windows: int

    @property
    def rate(self) -> Optional[float]:
        """Heterozygous sites per callable base."""
        return self.het_sites / self.callable_bp if self.callable_bp else None


def single_copy_windows(
    regions_bed_gz: Path,
    contigs: Iterable[str],
    baseline: float,
) -> List[Tuple[str, int, int]]:
    """mosdepth windows on *contigs* within ``SINGLE_COPY_DEPTH`` of *baseline*."""
    wanted = set(contigs)
    lo, hi = SINGLE_COPY_DEPTH[0] * baseline, SINGLE_COPY_DEPTH[1] * baseline
    out: List[Tuple[str, int, int]] = []
    with gzip.open(regions_bed_gz, "rt") as fh:
        for line in fh:
            f = line.split("\t")
            if f[0] not in wanted:
                continue
            if lo <= float(f[3]) <= hi:
                out.append((f[0], int(f[1]), int(f[2])))
    return out


def sample_blocks(
    windows: List[Tuple[str, int, int]],
    target_bp: int,
    block_bp: int = BLOCK_BP,
) -> List[Tuple[str, int, int]]:
    """Contiguous stretches of *windows* (adjacent windows joined, cut at
    *block_bp*), every n-th one so that they hold about *target_bp*."""
    runs: List[List] = []
    for contig, s, e in windows:
        if runs and runs[-1][0] == contig and runs[-1][2] == s:
            runs[-1][2] = e
        else:
            runs.append([contig, s, e])
    blocks: List[Tuple[str, int, int]] = []
    for contig, s, e in runs:
        while s < e:
            blocks.append((contig, s, min(e, s + block_bp)))
            s += block_bp
    total = sum(e - s for _, s, e in blocks)
    step = max(1, round(total / max(1, target_bp)))
    return blocks[::step]


def estimate_heterozygosity(
    bam_path: Path,
    regions_bed_gz: Path,
    contigs: Iterable[str],
    baseline: float,
    target_bp: int = TARGET_BP,
    reference: Optional[Path] = None,
) -> Optional[HeterozygosityEstimate]:
    """Heterozygous sites per callable base in single-copy chromosome windows.

    *contigs* are the chromosome contigs (input names), *baseline* their
    single-copy depth.  ``windows`` in the result counts the stretches
    sampled.  Returns None when pysam is missing, the alignment cannot be
    read, or no window qualifies.
    """
    try:
        import pysam
    except ImportError:
        logger.warning("pysam not installed; no heterozygosity estimate")
        return None
    if not baseline or baseline <= 0:
        return None
    windows = single_copy_windows(regions_bed_gz, contigs, baseline)
    if not windows:
        return None
    chosen = sample_blocks(windows, int(target_bp * min(1.0, TARGET_DEPTH / baseline)))
    min_depth = max(MIN_DEPTH, 0.5 * baseline)
    het = callable_bp = 0
    kwargs = {"reference_filename": str(reference)} if reference else {}
    try:
        with pysam.AlignmentFile(str(bam_path), **kwargs) as bam:
            for contig, s, e in chosen:
                a, c, g, t = bam.count_coverage(contig, s, e, quality_threshold=0)
                for i in range(e - s):
                    counts = sorted((a[i], c[i], g[i], t[i]))
                    depth = counts[0] + counts[1] + counts[2] + counts[3]
                    if depth < min_depth:
                        continue
                    callable_bp += 1
                    minor = counts[2]
                    if minor >= MIN_MINOR_READS and minor >= MIN_MINOR_FRAC * depth:
                        het += 1
    except (OSError, ValueError, KeyError) as e:
        logger.warning(f"No heterozygosity estimate: cannot read {bam_path}: {e}")
        return None
    return HeterozygosityEstimate(het, callable_bp, len(chosen))


def _cache_key(bam_path: Path, contigs: List[str], baseline: float) -> str:
    st = bam_path.stat()
    return (f"{bam_path.resolve()}:{st.st_size}:{int(st.st_mtime)}|"
            f"{','.join(sorted(contigs))}|{baseline:.3f}|{TARGET_BP},{TARGET_DEPTH},{BLOCK_BP}|"
            f"{MIN_DEPTH},{MIN_MINOR_READS},{MIN_MINOR_FRAC}|{SINGLE_COPY_DEPTH}")


def cached_heterozygosity(cache_path: Path) -> Optional[HeterozygosityEstimate]:
    """The estimate recorded by an earlier run (its alignment since removed)."""
    import json
    try:
        d = json.loads(cache_path.read_text())
        return HeterozygosityEstimate(d["het_sites"], d["callable_bp"], d["windows"])
    except (OSError, ValueError, KeyError, TypeError):
        return None


def estimate_heterozygosity_cached(
    bam_path: Path,
    regions_bed_gz: Path,
    contigs: List[str],
    baseline: float,
    cache_path: Path,
    reference: Optional[Path] = None,
) -> Optional[HeterozygosityEstimate]:
    """:func:`estimate_heterozygosity`, reused while alignment, contigs and
    baseline are unchanged; the record outlives the alignment."""
    import json
    key = _cache_key(bam_path, contigs, baseline)
    try:
        d = json.loads(cache_path.read_text())
        if d.get("key") == key:
            return HeterozygosityEstimate(d["het_sites"], d["callable_bp"], d["windows"])
    except (OSError, ValueError, KeyError, TypeError):
        pass
    est = estimate_heterozygosity(bam_path, regions_bed_gz, contigs, baseline,
                                  reference=reference)
    if est is not None:
        tmp = cache_path.with_name(cache_path.name + ".tmp")
        tmp.write_text(json.dumps({"key": key, "het_sites": est.het_sites,
                                   "callable_bp": est.callable_bp, "windows": est.windows}))
        tmp.replace(cache_path)
    return est
