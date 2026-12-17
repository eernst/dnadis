#!/usr/bin/env python3
"""Sample heterozygosity from the reads aligned to the assembly.

Counts heterozygous sites (two bases each carried by a fair share of the reads)
in windows of the chromosome contigs at single-copy depth.  Where an assembly
holds both haplotypes of a region, the reads split by haplotype between the two
copies and neither copy shows heterozygous sites, so the estimate covers the
single-copy part of the assembly: collapsed haplotypes, or every region of a
haplotype-resolved assembly aligned with one haplotype's contigs only.  For an
assembly holding both haplotypes in one FASTA, the sites are counted on one
haplotype's contigs in the per-haplotype alignment
(``read_depth.ensure_haplotype_alignment``), where that haplotype gets the
reads of both (``depth_scale`` 2), in windows at single-copy depth in the
alignment to the whole assembly (both haplotypes assembled there).  In an
allopolyploid with subgenomes assembled apart, it is heterozygosity within
subgenomes.  Substitutions only: indels (mostly homopolymer length errors in
long reads) are not counted.

Long-read basecalling errors can recur at one position in many reads of one
strand: at single positions (often G>A or C>T at CpGs), and along
microsatellites and homopolymers, where reads of one strand miscall a
stretch that reads of the other strand call correctly.  So only primary
alignments at MAPQ >= ``MIN_MAPQ`` are counted, and a site counts only when
reads of both strands carry both bases, in about the same proportion.  Real
sites fail that too when an allele's few reads all fall on one strand: about
1% of them at 30x single-copy depth, more at lower depth, so the estimate
reads somewhat low at low depth.
"""
from __future__ import annotations

import gzip
import math
from concurrent.futures.process import BrokenProcessPool
from dataclasses import dataclass, field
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
# TARGET_DEPTH, fewer bases are sampled (the same read bases).  ~20 min
# on one core at 30x; the stretches are counted in up to MAX_WORKERS
# processes (estimate_heterozygosity(threads=)).
TARGET_BP = 50_000_000
TARGET_DEPTH = 30.0
BLOCK_BP = 100_000
MAX_WORKERS = 16
CHUNKS_PER_WORKER = 4
# A position is callable at >= half single-copy depth (and >= MIN_DEPTH
# reads); heterozygous when its second base is carried by >= MIN_MINOR_READS
# reads and >= MIN_MINOR_FRAC of them.
MIN_DEPTH = 8
MIN_MINOR_READS = 3
MIN_MINOR_FRAC = 0.25
# Reads counted: primary alignments at MAPQ >= MIN_MAPQ.  Supplementary
# pieces are left out: mostly a few kb of a read whose primary alignment is
# on another contig or far away, placed on another copy of a repeat or
# duplicated segment, they carried the second base at most of the two-base
# sites they added in a heterozygous sample (differences between copies).
MIN_MAPQ = 20
READ_FLAG_FILTER = 0xF04   # unmapped, secondary, QC fail, duplicate, supplementary
# Both bases also need reads of both strands, and a strand x base table no
# more lopsided than a Fisher exact test p of STRAND_MIN_P.
STRAND_MIN_P = 0.001
# Recorded with the estimate; a record made under other rules is not reused.
RULES_VERSION = 2


@dataclass
class HeterozygosityEstimate:
    het_sites: int
    callable_bp: int
    windows: int
    strand_biased: int = 0   # two-base sites left out by strand_balanced()
    # Contig -> (heterozygous sites, callable bp) of the stretches sampled on it
    per_contig: Dict[str, Tuple[int, int]] = field(default_factory=dict)

    @property
    def rate(self) -> Optional[float]:
        """Heterozygous sites per callable base."""
        return self.het_sites / self.callable_bp if self.callable_bp else None


def haplotype_for_heterozygosity(
    contigs: Iterable[str],
    groups: Dict[str, List[str]],
    lengths: Dict[str, int],
) -> Tuple[Optional[str], List[str]]:
    """The haplotype group holding the most bp of *contigs* (the
    ``chrom_assigned`` contigs), and its contigs among them, in order; the
    first group on a tie, (None, []) without groups."""
    wanted = list(contigs)
    best: Tuple[Optional[str], List[str]] = (None, [])
    best_bp = -1
    for g, names in groups.items():
        members = set(names)
        mine = [c for c in wanted if c in members]
        bp = sum(lengths.get(c, 0) for c in mine)
        if bp > best_bp:
            best, best_bp = (g, mine), bp
    return best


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


def fisher_exact(a: int, b: int, c: int, d: int) -> float:
    """Two-sided Fisher exact test p of the 2 x 2 table [[a, b], [c, d]]."""
    r1, r2, c1 = a + b, c + d, a + c
    n = r1 + r2
    if not r1 or not r2 or not c1 or c1 == n:
        return 1.0
    base = (math.lgamma(r1 + 1) + math.lgamma(r2 + 1) + math.lgamma(c1 + 1)
            + math.lgamma(n - c1 + 1) - math.lgamma(n + 1))

    def logp(x: int) -> float:
        return base - (math.lgamma(x + 1) + math.lgamma(r1 - x + 1)
                       + math.lgamma(c1 - x + 1) + math.lgamma(r2 - c1 + x + 1))

    cut = logp(a) + 1e-7
    p = sum(math.exp(lp) for lp in (logp(x) for x in range(max(0, c1 - r2), min(r1, c1) + 1))
            if lp <= cut)
    return min(1.0, p)


def strand_balanced(major: Tuple[int, int], minor: Tuple[int, int]) -> bool:
    """Whether the two bases of a site (forward, reverse read counts each)
    are each carried by reads of both strands, in about the same proportion.

    A basecalling error of one strand is not: at a single position the
    second base is on that strand only; along a microsatellite or homopolymer
    reads of one strand can miscall a stretch the others call correctly, and
    the reads of a strand then mostly or all carry one base each."""
    if not (major[0] and major[1] and minor[0] and minor[1]):
        return False
    return fisher_exact(major[0], major[1], minor[0], minor[1]) >= STRAND_MIN_P


def _strand_coverage(bam, contig: str, s: int, e: int, reverse: bool):
    """A, C, G, T read counts per position of [s, e) on one strand, from the
    reads ``READ_FLAG_FILTER`` and ``MIN_MAPQ`` keep."""
    def keep(r) -> bool:
        return (not r.flag & READ_FLAG_FILTER and r.mapping_quality >= MIN_MAPQ
                and r.is_reverse == reverse)
    return bam.count_coverage(contig, s, e, quality_threshold=0, read_callback=keep)


def estimate_heterozygosity(
    bam_path: Path,
    regions_bed_gz: Path,
    contigs: Iterable[str],
    baseline: float,
    target_bp: int = TARGET_BP,
    reference: Optional[Path] = None,
    depth_scale: float = 1.0,
    threads: int = 1,
) -> Optional[HeterozygosityEstimate]:
    """Heterozygous sites per callable base in single-copy chromosome windows.

    *contigs* are the chromosome contigs (input names), *baseline* their
    single-copy depth in *regions_bed_gz* (which picks the windows),
    *depth_scale* the depth in *bam_path* relative to it (2 for one
    haplotype in a per-haplotype alignment), *reference* the FASTA for a
    CRAM, *threads* the processes counting the stretches (the result does
    not depend on it).  ``windows`` in the result counts the stretches
    sampled.  Returns None when pysam is missing, the alignment cannot be
    read, or no window qualifies.
    """
    try:
        import pysam  # noqa: F401  (used by _count_blocks)
    except ImportError:
        logger.warning("pysam not installed; no heterozygosity estimate")
        return None
    if not baseline or baseline <= 0:
        return None
    windows = single_copy_windows(regions_bed_gz, contigs, baseline)
    if not windows:
        return None
    depth = baseline * depth_scale
    chosen = sample_blocks(windows, int(target_bp * min(1.0, TARGET_DEPTH / depth)))
    min_depth = max(MIN_DEPTH, 0.5 * depth)
    counts = None
    if threads > 1 and len(chosen) > 1:
        try:
            counts = _count_in_processes(bam_path, reference, chosen, min_depth, threads)
        except BrokenProcessPool as e:
            # A worker could not start (e.g. a main script without an
            # ``if __name__ == "__main__"`` guard, which spawning re-runs)
            logger.warning(f"Heterozygosity: worker processes failed ({e}); "
                           f"counting in one process")
        except (OSError, ValueError, KeyError) as e:
            logger.warning(f"No heterozygosity estimate: cannot read {bam_path}: {e}")
            return None
    try:
        if counts is None:
            counts = _count_blocks(bam_path, reference, chosen, min_depth)
    except (OSError, ValueError, KeyError) as e:
        logger.warning(f"No heterozygosity estimate: cannot read {bam_path}: {e}")
        return None
    het, callable_bp, strand_biased, per_contig = counts
    if not callable_bp:
        logger.warning(f"No heterozygosity estimate: no position of the {len(chosen)} "
                       f"single-copy stretches has {min_depth:.0f} reads at MAPQ >= "
                       f"{MIN_MAPQ} (two copies of the sequence in the assembly, such as "
                       f"both haplotypes in one FASTA, put reads at MAPQ 0)")
    return HeterozygosityEstimate(het, callable_bp, len(chosen), strand_biased,
                                  {c: (h, n) for c, (h, n) in per_contig.items()})


def _count_blocks(
    bam_path: Path,
    reference: Optional[Path],
    blocks: List[Tuple[str, int, int]],
    min_depth: float,
) -> Tuple[int, int, int, Dict[str, List[int]]]:
    """Heterozygous sites, callable bp, strand-biased two-base sites and
    per-contig (sites, callable bp) over *blocks* (a worker process's share,
    or all of them)."""
    import pysam
    het = callable_bp = strand_biased = 0
    per_contig: Dict[str, List[int]] = {}
    kwargs = {"reference_filename": str(reference)} if reference else {}
    with pysam.AlignmentFile(str(bam_path), **kwargs) as bam:
        for contig, s, e in blocks:
            fwd = _strand_coverage(bam, contig, s, e, reverse=False)
            rev = _strand_coverage(bam, contig, s, e, reverse=True)
            het0, callable0 = het, callable_bp
            for i in range(e - s):
                f = (fwd[0][i], fwd[1][i], fwd[2][i], fwd[3][i])
                r = (rev[0][i], rev[1][i], rev[2][i], rev[3][i])
                tot = [f[k] + r[k] for k in range(4)]
                depth = sum(tot)
                if depth < min_depth:
                    continue
                callable_bp += 1
                order = sorted(range(4), key=tot.__getitem__)
                mj = order[3]
                minor = tot[order[2]]
                if minor >= MIN_MINOR_READS and minor >= MIN_MINOR_FRAC * depth:
                    # a base tied with the second counts as well
                    if any(strand_balanced((f[mj], r[mj]), (f[k], r[k]))
                           for k in order[:3] if tot[k] == minor):
                        het += 1
                    else:
                        strand_biased += 1
            counts = per_contig.setdefault(contig, [0, 0])
            counts[0] += het - het0
            counts[1] += callable_bp - callable0
    return het, callable_bp, strand_biased, per_contig


def _count_in_processes(
    bam_path: Path,
    reference: Optional[Path],
    blocks: List[Tuple[str, int, int]],
    min_depth: float,
    threads: int,
) -> Tuple[int, int, int, Dict[str, List[int]]]:
    """:func:`_count_blocks` over *blocks* in up to *threads* processes
    (at most ``MAX_WORKERS``), each opening the alignment itself.  The
    stretches, in genome order, go out as ``CHUNKS_PER_WORKER`` contiguous
    runs per process, so a process reads one or two contigs at a time (a
    CRAM's reference is loaded per contig) and an error cancels the runs not
    yet started.  Spawned, not forked: the caller may run threads
    (multi-assembly runs)."""
    import multiprocessing
    from concurrent.futures import ProcessPoolExecutor, as_completed
    workers = max(1, min(threads, MAX_WORKERS, len(blocks)))
    n_chunks = min(len(blocks), workers * CHUNKS_PER_WORKER)
    size, extra = divmod(len(blocks), n_chunks)
    chunks, start = [], 0
    for i in range(n_chunks):
        end = start + size + (1 if i < extra else 0)
        chunks.append(blocks[start:end])
        start = end
    het = callable_bp = strand_biased = 0
    per_contig: Dict[str, List[int]] = {}
    pool = ProcessPoolExecutor(max_workers=workers,
                               mp_context=multiprocessing.get_context("spawn"))
    try:
        futures = [pool.submit(_count_blocks, bam_path, reference, chunk, min_depth)
                   for chunk in chunks]
        for fut in as_completed(futures):
            h, n, sb, pc = fut.result()
            het, callable_bp, strand_biased = het + h, callable_bp + n, strand_biased + sb
            for c, (ch, cn) in pc.items():
                counts = per_contig.setdefault(c, [0, 0])
                counts[0] += ch
                counts[1] += cn
    except BaseException:
        pool.shutdown(wait=False, cancel_futures=True)
        raise
    pool.shutdown(wait=True)
    return het, callable_bp, strand_biased, per_contig


def _cache_key(bam_path: Path, contigs: List[str], baseline: float,
               depth_scale: float = 1.0) -> str:
    st = bam_path.stat()
    scale = "" if depth_scale == 1.0 else f"x{depth_scale:g}"
    return (f"{bam_path.resolve()}:{st.st_size}:{int(st.st_mtime)}|"
            f"{','.join(sorted(contigs))}|{baseline:.3f}{scale}|{TARGET_BP},{TARGET_DEPTH},{BLOCK_BP}|"
            f"{MIN_DEPTH},{MIN_MINOR_READS},{MIN_MINOR_FRAC}|{SINGLE_COPY_DEPTH}|"
            f"{MIN_MAPQ},{READ_FLAG_FILTER},{STRAND_MIN_P}|"
            f"v{RULES_VERSION}")


def _from_record(d: dict) -> HeterozygosityEstimate:
    # Records from before per-contig counts were kept have none
    per_contig = {c: (int(v[0]), int(v[1])) for c, v in d.get("contigs", {}).items()}
    return HeterozygosityEstimate(d["het_sites"], d["callable_bp"], d["windows"],
                                  d.get("strand_biased", 0), per_contig)


def cached_heterozygosity(cache_path: Path,
                          haplotypes: bool = False) -> Optional[HeterozygosityEstimate]:
    """The estimate recorded by an earlier run (its alignment since removed),
    if it was made under the current rules, from the per-haplotype alignment
    when *haplotypes* (both haplotypes in one FASTA) and from the whole
    assembly's otherwise.  A record of another sample size (``target_bp``)
    is used, with a note in the log."""
    import json
    try:
        d = json.loads(cache_path.read_text())
        if bool(d.get("haplotypes", False)) != haplotypes:
            if haplotypes:
                logger.warning(
                    f"No heterozygosity estimate: {cache_path} was made from reads aligned "
                    f"to both haplotypes at once, and the read alignment is gone; to "
                    f"recompute it from reads aligned to each haplotype, remove "
                    f"{cache_path.with_name('read_tests.done')} so the next run aligns them")
            return None
        if d.get("rules") != RULES_VERSION:
            logger.warning(
                f"No heterozygosity estimate: {cache_path} was made under older site "
                f"rules and the read alignment is gone; to recompute it, remove "
                f"{cache_path.with_name('read_tests.done')} so the next run realigns "
                f"the reads")
            return None
        est = _from_record(d)
    except (OSError, ValueError, KeyError, TypeError):
        return None
    # Records without the field were made with a 10 Mb sample
    target = d.get("target_bp", 10_000_000)
    if target != TARGET_BP:
        logger.info(f"Heterozygosity from {cache_path}: an earlier run's estimate from a "
                    f"sample of {target / 1e6:g} Mb (now {TARGET_BP / 1e6:g} Mb), kept "
                    f"since the read alignment is gone; per-chromosome values rest on "
                    f"fewer callable bases")
    return est


def estimate_heterozygosity_cached(
    bam_path: Path,
    regions_bed_gz: Path,
    contigs: List[str],
    baseline: float,
    cache_path: Path,
    reference: Optional[Path] = None,
    depth_scale: float = 1.0,
    haplotypes: bool = False,
    threads: int = 1,
) -> Optional[HeterozygosityEstimate]:
    """:func:`estimate_heterozygosity`, reused while alignment, contigs and
    baseline are unchanged (and the record has per-contig counts, which
    records of earlier versions lack); the record outlives the alignment.
    *haplotypes*:
    *bam_path* is the per-haplotype alignment (recorded for
    :func:`cached_heterozygosity`)."""
    import json
    key = _cache_key(bam_path, contigs, baseline, depth_scale)
    try:
        d = json.loads(cache_path.read_text())
        if d.get("key") == key and "contigs" in d:
            return _from_record(d)
    except (OSError, ValueError, KeyError, TypeError):
        pass
    est = estimate_heterozygosity(bam_path, regions_bed_gz, contigs, baseline,
                                  reference=reference, depth_scale=depth_scale,
                                  threads=threads)
    if est is not None:
        tmp = cache_path.with_name(cache_path.name + ".tmp")
        tmp.write_text(json.dumps({"key": key, "rules": RULES_VERSION, "haplotypes": haplotypes,
                                   "target_bp": TARGET_BP,
                                   "het_sites": est.het_sites, "callable_bp": est.callable_bp,
                                   "windows": est.windows,
                                   "strand_biased": est.strand_biased,
                                   "contigs": {c: list(v) for c, v in est.per_contig.items()}}))
        tmp.replace(cache_path)
    return est
