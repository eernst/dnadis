#!/usr/bin/env python3
"""
Read depth analysis for dnadis.

Provides functions for:
- Detecting read format (FASTQ, unaligned BAM, aligned BAM/CRAM)
- Sampling reads to a target coverage while streaming them to the mapper
- Mapping reads to the assembly with mm2plus/minimap2
- Window depth from a sorted BAM with mosdepth
- Parsing window depth into per-contig depth statistics

The depth analysis pipeline:
1. Auto-detect read format (FASTQ/BAM/CRAM, aligned vs unaligned)
2. If not pre-aligned, stream the reads once: decompress (bgzip -@ for BGZF,
   else igzip/pigz/gzip) or ``samtools fastq``, sample in-process when a
   target coverage is set (``read_stream.sample_fastq``), and feed the
   mapper's stdin. No temporary read file is written.
3. Base-level alignment (lr:hqae with plain chaining for lrhq reads, see
   BAM_FAST_CHAIN_ARGS), ``samtools sort``, and mosdepth window depth
   (``depth.regions.bed.gz``). The BAM can be kept (``--keep-depth-bam``) as
   read evidence for the misjoin check.
4. Parse results into DepthStats per contig (mean, median, std, breadth)

On a 2.4 Gb maize assembly (82 GB ONT ultra-long FASTQ, 46x), mapping all reads
with lr:hqae took 3 h 18 min with sort and mosdepth;
``benchmarks/read_depth/README.md`` has the timings and agreement of the
alternatives, including chaining-only PAF depth (rejected: off by tens of
percent on repeat-rich contigs).

Caching and cleanup:
- Depth results are cached with metadata validation (reads, assembly, read
  type, target coverage, sampling, mapper arguments, window size)
- By default, intermediate BAM files are deleted after depth calculation
  to save disk space (use --keep-depth-bam to retain)
"""
from __future__ import annotations

import gzip
import hashlib
import json
import os
import statistics
import subprocess
import threading
from enum import Enum
from pathlib import Path
from typing import Callable, Dict, List, Optional, Tuple

from dnadis.analysis.read_stream import (
    SAMPLE_MODES,
    SampleStats,
    decompress_command,
    estimate_fastq_bases,
    sample_fastq,
)
from dnadis.models import DepthStats
from dnadis.utils.haplotypes import (
    DEFAULT_HAPLOTYPE_PATTERN, haplotype_groups, unmatched_contigs,
)
from dnadis.utils.io_utils import file_exists_and_valid, have_exe
from dnadis.utils.logging_config import get_logger

logger = get_logger("read_depth")

DEFAULT_SAMPLING = "bernoulli"

class ReadFormat(Enum):
    """Detected format of input reads."""
    FASTQ = "fastq"
    FASTQ_GZ = "fastq_gz"
    UNALIGNED_BAM = "unaligned_bam"
    UNALIGNED_CRAM = "unaligned_cram"
    ALIGNED_BAM = "aligned_bam"
    ALIGNED_CRAM = "aligned_cram"


def detect_read_format(reads_path: Path) -> ReadFormat:
    """Detect the format of input reads.

    Args:
        reads_path: Path to reads file

    Returns:
        ReadFormat enum indicating detected format

    Raises:
        ValueError: If format cannot be determined
    """
    suffix = reads_path.suffix.lower()
    suffixes = [s.lower() for s in reads_path.suffixes]

    # FASTQ detection
    if suffix in (".fq", ".fastq"):
        return ReadFormat.FASTQ
    if ".fq.gz" in "".join(suffixes) or ".fastq.gz" in "".join(suffixes):
        return ReadFormat.FASTQ_GZ
    if suffix == ".gz" and len(suffixes) >= 2:
        pre_suffix = suffixes[-2]
        if pre_suffix in (".fq", ".fastq"):
            return ReadFormat.FASTQ_GZ

    # BAM/CRAM detection
    if suffix == ".bam":
        if is_aligned_bam(reads_path):
            return ReadFormat.ALIGNED_BAM
        return ReadFormat.UNALIGNED_BAM

    if suffix == ".cram":
        if is_aligned_bam(reads_path):
            return ReadFormat.ALIGNED_CRAM
        return ReadFormat.UNALIGNED_CRAM

    raise ValueError(f"Cannot determine format of reads file: {reads_path}")


def is_aligned_bam(bam_path: Path) -> bool:
    """Check if a BAM/CRAM file contains aligned reads.

    Uses samtools view -H to check for @SQ header lines (reference sequences).
    Aligned BAM/CRAM files have @SQ headers; unaligned (uBAM) files do not.

    Args:
        bam_path: Path to BAM or CRAM file

    Returns:
        True if file contains aligned reads, False if unaligned
    """
    if not have_exe("samtools"):
        logger.warning("samtools not found; assuming BAM is unaligned")
        return False

    try:
        result = subprocess.run(
            ["samtools", "view", "-H", str(bam_path)],
            capture_output=True,
            text=True,
            timeout=30,
        )
        if result.returncode != 0:
            logger.warning(f"samtools view -H failed for {bam_path}; assuming unaligned")
            return False

        # Check for @SQ lines (reference sequences) - indicates aligned BAM
        for line in result.stdout.split("\n"):
            if line.startswith("@SQ"):
                return True
        return False

    except subprocess.TimeoutExpired:
        logger.warning(f"samtools timeout checking {bam_path}; assuming unaligned")
        return False
    except Exception as e:
        logger.warning(f"Error checking BAM alignment status: {e}; assuming unaligned")
        return False


VALID_READ_TYPES = ("lrhq", "r9", "sr")


def get_minimap2_preset(reads_type: str) -> str:
    """Get minimap2 preset for read type.

    Args:
        reads_type: One of "lrhq", "r9", "sr"

    Returns:
        Minimap2 -x preset string

    Raises:
        ValueError: If reads_type is not a valid option

    Notes:
        - "lrhq" uses lr:hqae (long reads, high quality, all-vs-all, end-to-end)
          Suitable for PacBio HiFi, Duplex, and ONT Q20+ with error rate < 1%
        - "r9" uses map-ont for standard-accuracy ONT reads (R9 chemistry)
        - "sr" uses sr for Illumina short reads
    """
    presets = {
        "lrhq": "lr:hqae",   # Long reads, high quality, error rate < 1% (HiFi, Duplex, ONT Q20+)
        "r9": "map-ont",     # ONT reads, standard accuracy (R9 chemistry)
        "sr": "sr",          # Short reads (Illumina)
    }
    if reads_type not in presets:
        raise ValueError(
            f"Invalid reads_type: '{reads_type}'. Must be one of: {', '.join(VALID_READ_TYPES)}"
        )
    return presets[reads_type]


def calculate_subsample_fraction(
    total_read_bases: int,
    assembly_size: int,
    target_coverage: float,
) -> float:
    """Calculate fraction to subsample reads to target coverage.

    Args:
        total_read_bases: Total bases in input reads
        assembly_size: Total assembly size in bp
        target_coverage: Target coverage (e.g., 20.0 for 20X)

    Returns:
        Fraction to subsample (0.0-1.0), or 1.0 if no subsampling needed
    """
    if total_read_bases <= 0 or assembly_size <= 0:
        return 1.0

    target_bases = target_coverage * assembly_size
    fraction = target_bases / total_read_bases

    return min(1.0, fraction)


def run_mosdepth(
    bam_path: Path,
    output_prefix: Path,
    threads: int,
    window_size: int = 1000,
    err_path: Optional[Path] = None,
) -> bool:
    """Run mosdepth to calculate depth statistics.

    Args:
        bam_path: Path to sorted, indexed BAM file
        output_prefix: Output prefix for mosdepth files
        threads: Number of threads
        window_size: Window size for depth calculation (default 1000)
        err_path: Path for error log (optional)

    Returns:
        True if mosdepth succeeded, False otherwise
    """
    regions_file = Path(str(output_prefix) + ".regions.bed.gz")
    if file_exists_and_valid(regions_file, min_size=50):
        logger.info(f"mosdepth output exists, reusing: {regions_file}")
        return True

    if not have_exe("mosdepth"):
        logger.error("mosdepth not found in PATH")
        return False

    # mosdepth command: window-based depth
    cmd = [
        "mosdepth",
        "--by", str(window_size),
        "-t", str(threads),
        "--no-per-base",  # Don't output per-base depth (saves space/time)
        str(output_prefix),
        str(bam_path),
    ]

    logger.info(f"Running mosdepth with {window_size}bp windows")

    try:
        err_file = err_path or Path(str(output_prefix) + ".mosdepth.err")
        err_file.parent.mkdir(parents=True, exist_ok=True)

        with err_file.open("wb") as err_fh:
            result = subprocess.run(cmd, stderr=err_fh, check=False)

        if result.returncode != 0:
            logger.error(f"mosdepth failed (see {err_file})")
            return False

        logger.done(f"mosdepth complete: {regions_file}")
        return True

    except Exception as e:
        logger.error(f"mosdepth failed: {e}")
        return False


def parse_mosdepth_regions(
    regions_bed_gz: Path,
    contig_lengths: Dict[str, int],
) -> Dict[str, DepthStats]:
    """Parse mosdepth regions.bed.gz output and compute per-contig depth stats.

    Args:
        regions_bed_gz: Path to mosdepth *.regions.bed.gz file
        contig_lengths: Dictionary mapping contig names to lengths

    Returns:
        Dictionary mapping contig names to DepthStats objects
    """
    # Collect depths per contig (list of window depths)
    contig_depths: Dict[str, list] = {name: [] for name in contig_lengths.keys()}
    contig_windows: Dict[str, list] = {name: [] for name in contig_lengths.keys()}
    parse_errors = 0
    max_parse_errors = 100  # Limit error reporting

    try:
        with gzip.open(regions_bed_gz, "rt") as fh:
            for line_num, line in enumerate(fh, 1):
                parts = line.strip().split("\t")
                if len(parts) < 4:
                    continue

                try:
                    chrom = parts[0]
                    start = int(parts[1])
                    end = int(parts[2])
                    depth = float(parts[3])

                    # Validate interval
                    if start < 0 or end <= start:
                        if parse_errors < max_parse_errors:
                            logger.warning(f"Invalid BED interval at line {line_num}: start={start}, end={end}")
                        parse_errors += 1
                        continue

                    # Validate depth (can be 0, but not negative)
                    if depth < 0:
                        if parse_errors < max_parse_errors:
                            logger.warning(f"Negative depth at line {line_num}: {depth}")
                        parse_errors += 1
                        continue

                    window_size = end - start

                    if chrom in contig_depths:
                        contig_depths[chrom].append(depth)
                        contig_windows[chrom].append((start, end, depth, window_size))

                except (ValueError, IndexError) as e:
                    if parse_errors < max_parse_errors:
                        logger.warning(f"Malformed BED line {line_num}: {e}")
                    parse_errors += 1
                    continue

        if parse_errors > 0:
            logger.warning(f"Total BED parsing errors: {parse_errors}")

    except Exception as e:
        logger.warning(f"Error parsing mosdepth output {regions_bed_gz}: {e}")
        return {}

    # Compute stats per contig
    result: Dict[str, DepthStats] = {}

    for contig, depths in contig_depths.items():
        if not depths:
            # No coverage data - use zeros
            result[contig] = DepthStats(
                mean_depth=0.0,
                median_depth=0.0,
                std_depth=0.0,
                min_depth=0.0,
                max_depth=0.0,
                breadth_1x=0.0,
                breadth_10x=0.0,
            )
            continue

        windows = contig_windows[contig]
        total_bp = sum(ws for _, _, _, ws in windows)
        contig_len = contig_lengths.get(contig, total_bp)

        # Weighted mean by window size
        weighted_sum = sum(d * ws for _, _, d, ws in windows)
        mean_depth = weighted_sum / total_bp if total_bp > 0 else 0.0

        # Median (simple approach - use raw depths, which is approximately weighted)
        median_depth = statistics.median(depths) if depths else 0.0

        # Standard deviation
        std_depth = statistics.stdev(depths) if len(depths) > 1 else 0.0

        # Min/Max
        min_depth = min(depths)
        max_depth = max(depths)

        # Breadth calculations: fraction of bases with >= threshold coverage
        bp_1x = sum(ws for _, _, d, ws in windows if d >= 1.0)
        bp_10x = sum(ws for _, _, d, ws in windows if d >= 10.0)

        breadth_1x = bp_1x / contig_len if contig_len > 0 else 0.0
        breadth_10x = bp_10x / contig_len if contig_len > 0 else 0.0

        result[contig] = DepthStats(
            mean_depth=mean_depth,
            median_depth=median_depth,
            std_depth=std_depth,
            min_depth=min_depth,
            max_depth=max_depth,
            breadth_1x=min(1.0, breadth_1x),  # Cap at 1.0
            breadth_10x=min(1.0, breadth_10x),
        )

    return result



# Faster chaining for base-level alignment (default; --no-depth-fast-chaining
# turns it off): plain DP chaining instead of RMQ and a lower cap on minimizer
# occurrences. In repeat-rich genomes lr:hqae spends most of its mapping time
# chaining through high-copy minimizers. On maize ONT reads this cut mapping
# CPU 2-2.75x with the same depth and 93-98% of the clipped-read sites the
# misjoin check uses (benchmarks/read_depth/README.md).
BAM_FAST_CHAIN_ARGS = {
    "lrhq": ["--rmq=no", "-U50,200"],
}


def get_map_args(reads_type: str, fast_chaining: bool = False) -> List[str]:
    """Mapper preset arguments for a read type.

    ``fast_chaining`` applies only to read types in BAM_FAST_CHAIN_ARGS.
    """
    preset = get_minimap2_preset(reads_type)  # validates reads_type
    extra = BAM_FAST_CHAIN_ARGS.get(reads_type, []) if fast_chaining else []
    return ["-x", preset, *extra]


def find_mapper() -> Optional[str]:
    for exe in ("mm2plus", "minimap2"):
        if have_exe(exe):
            return exe
    return None


# ---------------------------------------------------------------------------
# Read source and base estimates
# ---------------------------------------------------------------------------

def read_source_command(reads: Path, read_format: ReadFormat, threads: int,
                        reference: Optional[Path] = None) -> Optional[List[str]]:
    """Command writing the reads as FASTQ to stdout; None for plain FASTQ.

    Aligned BAM/CRAM gives each read once (primary records; secondary and
    supplementary ones left out), in its sequenced orientation; *reference*
    is the FASTA an aligned CRAM was written against.
    """
    if read_format == ReadFormat.FASTQ_GZ:
        return decompress_command(reads, threads=max(1, min(threads // 4, 8)))
    if read_format in (ReadFormat.UNALIGNED_BAM, ReadFormat.UNALIGNED_CRAM):
        return ["samtools", "fastq", "-@", "2", str(reads)]
    if read_format in (ReadFormat.ALIGNED_BAM, ReadFormat.ALIGNED_CRAM):
        cmd = ["samtools", "fastq", "-@", "2", "-F", "0x900"]
        if read_format == ReadFormat.ALIGNED_CRAM and reference is not None:
            cmd += ["--reference", str(reference)]
        return cmd + [str(reads)]
    return None


def is_coordinate_sorted(bam_path: Path) -> bool:
    """True when the BAM/CRAM header declares ``SO:coordinate``."""
    try:
        header = subprocess.run(["samtools", "view", "-H", str(bam_path)],
                                capture_output=True, text=True, timeout=60).stdout
    except Exception:
        return False
    for line in header.splitlines():
        if line.startswith("@HD"):
            return "SO:coordinate" in line.split("\t")
    return False


def estimate_read_bases_bam(bam_path: Path, probe_reads: int = 5000) -> int:
    """Estimate total bases of an unaligned BAM from its first reads.

    Bases per compressed byte over the first ``probe_reads`` records (BGZF
    virtual offsets via pysam), times the file size; for CRAM, or without
    pysam, a full ``samtools stats`` pass.
    """
    if bam_path.suffix.lower() == ".bam":
        try:
            import pysam
            size = bam_path.stat().st_size
            bases = n = 0
            with pysam.AlignmentFile(str(bam_path), "rb", check_sq=False) as bam:
                start = bam.tell() >> 16
                for rec in bam.fetch(until_eof=True):
                    bases += rec.query_length or 0
                    n += 1
                    if n >= probe_reads:
                        break
                else:
                    return bases
                used = (bam.tell() >> 16) - start
            if used > 0:
                return int(bases * (size - start) / used)
        except Exception as e:
            logger.warning(f"Could not probe {bam_path.name} with pysam ({e}); using samtools stats")
    if not have_exe("samtools"):
        return 0
    try:
        out = subprocess.run(["samtools", "stats", str(bam_path)],
                             capture_output=True, text=True, timeout=7200).stdout
        for line in out.splitlines():
            if line.startswith("SN\ttotal length:"):
                return int(line.split("\t")[2])
    except Exception as e:
        logger.warning(f"Could not estimate BAM bases: {e}")
    return 0


def estimate_read_bases(reads_path: Path, read_format: ReadFormat) -> int:
    """Estimate total bases in an unaligned reads file (0 if unknown)."""
    if read_format in (ReadFormat.FASTQ, ReadFormat.FASTQ_GZ):
        return estimate_fastq_bases(reads_path).total_bases
    if read_format in (ReadFormat.UNALIGNED_BAM, ReadFormat.UNALIGNED_CRAM):
        return estimate_read_bases_bam(reads_path)
    return 0


# ---------------------------------------------------------------------------
# Sampling plan
# ---------------------------------------------------------------------------

class SamplePlan:
    """How to sample reads to a target coverage (``None`` plan: all reads)."""

    def __init__(self, mode: str, target_bases: int, fraction: Optional[float] = None,
                 seed: int = 42):
        self.mode = mode
        self.target_bases = target_bases
        self.fraction = fraction
        self.seed = seed

    def describe(self) -> str:
        if self.mode == "head":
            return f"first reads up to {self.target_bases / 1e9:.2f} Gb"
        return f"each read with p={self.fraction:.4f}"


def plan_sampling(
    reads: Path,
    read_format: ReadFormat,
    assembly_size: int,
    target_coverage: Optional[float],
    sampling: str,
) -> Optional[SamplePlan]:
    """Sampling plan for ``target_coverage``, or None to map every read."""
    if not target_coverage or target_coverage <= 0 or assembly_size <= 0:
        return None
    if sampling not in SAMPLE_MODES:
        raise ValueError(f"Invalid sampling mode '{sampling}'; use one of {SAMPLE_MODES}")
    target_bases = int(target_coverage * assembly_size)
    if (sampling == "head"
            and read_format in (ReadFormat.UNALIGNED_BAM, ReadFormat.UNALIGNED_CRAM)
            and is_coordinate_sorted(reads)):
        logger.warning(f"{reads.name} is coordinate-sorted (SO:coordinate): the first "
                       "reads cover the first contigs only; sampling each read instead")
        sampling = "bernoulli"
    total = estimate_read_bases(reads, read_format)
    if total > 0:
        logger.info(f"Estimated read bases: {total / 1e9:.1f} Gb "
                    f"(~{total / assembly_size:.1f}X of {assembly_size:,} bp)")
        if total <= target_bases:
            logger.info(f"Read coverage below target ({target_coverage:g}X); using all reads")
            return None
    if sampling == "head":
        return SamplePlan("head", target_bases)
    if total <= 0:
        logger.warning("Could not estimate read bases; using all reads")
        return None
    fraction = calculate_subsample_fraction(total, assembly_size, target_coverage)
    return SamplePlan("bernoulli", target_bases, fraction=fraction)


# ---------------------------------------------------------------------------
# Streaming mapper pipeline
# ---------------------------------------------------------------------------

def _stop(proc: Optional[subprocess.Popen]) -> None:
    if proc is None or proc.poll() is not None:
        return
    try:
        proc.terminate()
        proc.wait(timeout=10)
    except subprocess.TimeoutExpired:
        proc.kill()
        proc.wait()
    except Exception:
        try:
            proc.kill()
            proc.wait()
        except Exception:
            pass


def stream_map(
    reads: Path,
    read_format: ReadFormat,
    mapper_cmd: List[str],
    plan: Optional[SamplePlan],
    threads: int,
    err_fh,
    consume: Callable[[subprocess.Popen], None],
    source_reference: Optional[Path] = None,
) -> Tuple[bool, Optional[SampleStats]]:
    """Run reads -> [sampler] -> mapper (reading stdin) -> ``consume``.

    ``mapper_cmd`` ends with the assembly; ``-`` (stdin) is appended, or the
    reads path for plain FASTQ without sampling. ``consume`` reads the
    mapper's stdout to its end (a ``samtools sort`` process it waits
    on). With ``head`` sampling the source is stopped once the
    target is reached; its exit status is then not an error.
    *source_reference*: the FASTA of an aligned CRAM *reads*.
    """
    src_cmd = read_source_command(reads, read_format, threads, source_reference)
    p_src = p_map = None
    src_fh = None
    stats_box: Dict[str, object] = {}
    copier = None
    try:
        if src_cmd:
            p_src = subprocess.Popen(src_cmd, stdout=subprocess.PIPE, stderr=err_fh)
        if plan is None and p_src is None:
            p_map = subprocess.Popen(mapper_cmd + [str(reads)], stdout=subprocess.PIPE, stderr=err_fh)
        elif plan is None:
            p_map = subprocess.Popen(mapper_cmd + ["-"], stdin=p_src.stdout,
                                     stdout=subprocess.PIPE, stderr=err_fh)
            p_src.stdout.close()
        else:
            src_fh = p_src.stdout if p_src else open(reads, "rb")
            p_map = subprocess.Popen(mapper_cmd + ["-"], stdin=subprocess.PIPE,
                                     stdout=subprocess.PIPE, stderr=err_fh)

            def _copy() -> None:
                try:
                    stats_box["stats"] = sample_fastq(
                        src_fh, p_map.stdin, plan.mode, target_bases=plan.target_bases,
                        fraction=plan.fraction, seed=plan.seed)
                except BaseException as e:  # reported by the caller
                    stats_box["error"] = e
                finally:
                    try:
                        p_map.stdin.close()
                    except Exception:
                        pass
                    # Stop the source when the sampler did not read it to the
                    # end (head target reached, or an error): otherwise it
                    # blocks on a full pipe and p_src.wait() never returns.
                    if "error" in stats_box or (
                            stats_box.get("stats") and stats_box["stats"].stopped_early):
                        _stop(p_src)

            copier = threading.Thread(target=_copy, name="read-sampler", daemon=True)
            copier.start()

        consume(p_map)
        p_map.wait()
        if copier is not None:
            copier.join()
        if p_src is not None:
            p_src.wait()
        stats = stats_box.get("stats")
        if "error" in stats_box:
            logger.error(f"Read sampling failed: {stats_box['error']}")
            return False, None
        if p_map.returncode != 0:
            logger.error(f"{mapper_cmd[0]} failed (code {p_map.returncode})")
            return False, None
        if p_src is not None and p_src.returncode != 0 and not (stats and stats.stopped_early):
            logger.error(f"{src_cmd[0]} failed (code {p_src.returncode})")
            return False, None
        return True, stats
    finally:
        if src_fh is not None and p_src is None:
            src_fh.close()
        _stop(p_map)
        _stop(p_src)


def index_bam(bam: Path, threads: int = 1) -> None:
    """Index *bam* (.bai), removing any index file first.

    samtools writes the index in place, and in a ``dnadis scaffold`` folder an
    index may be a hard link to the assessment's (``scaffold.py``), which
    rewriting in place would change too.
    """
    for ext in (".bai", ".csi"):
        Path(str(bam) + ext).unlink(missing_ok=True)
    subprocess.run(["samtools", "index", "-@", str(threads), str(bam)], check=True,
                   stderr=subprocess.DEVNULL)


def align_reads_to_assembly(
    reads: Path,
    assembly: Path,
    output_bam: Path,
    threads: int,
    reads_type: str,
    work_dir: Path,
    err_path: Optional[Path] = None,
    plan: Optional[SamplePlan] = None,
    fast_chaining: bool = False,
    source_reference: Optional[Path] = None,
) -> Tuple[bool, Optional[SampleStats]]:
    """Align reads with base-level alignment, sort and index the BAM.

    *reads* may also be an aligned BAM/CRAM (its reads are realigned;
    *source_reference* is the FASTA of an aligned CRAM).
    Returns (success, sampling stats or None).
    """
    if file_exists_and_valid(output_bam, min_size=100):
        logger.info(f"Aligned BAM exists, reusing: {output_bam}")
        return True, None

    work_dir.mkdir(parents=True, exist_ok=True)
    mapper = find_mapper()
    if not mapper:
        logger.error("Neither mm2plus nor minimap2 found in PATH")
        return False, None
    if not have_exe("samtools"):
        logger.error("samtools not found in PATH")
        return False, None

    map_args = get_map_args(reads_type, fast_chaining)
    err_file = err_path or (work_dir / "alignment.err")
    read_format = detect_read_format(reads)
    mm2_cmd = [mapper, "-a", *map_args, "-t", str(threads), str(assembly)]

    # Temp directory for samtools sort: SLURM node-local storage when
    # available, else a subdirectory next to the output BAM.
    _slurm_tmpdir = os.environ.get("SLURM_TMPDIR", "")
    if _slurm_tmpdir and os.path.isdir(_slurm_tmpdir) and os.access(_slurm_tmpdir, os.W_OK):
        sort_tmp_dir = Path(_slurm_tmpdir)
    else:
        sort_tmp_dir = work_dir / "sort_tmp"
        sort_tmp_dir.mkdir(parents=True, exist_ok=True)
    sort_tmp_prefix = sort_tmp_dir / "srt"

    # samtools sort: -m is per thread; 8 threads x 2 GB leaves room for the
    # mapper's index in a 32 GB allocation.
    sort_threads = max(1, min(threads // 2, 8))
    sort_cmd = [
        "samtools", "sort",
        "-@", str(sort_threads),
        "-m", "2G",
        "-T", str(sort_tmp_prefix),
        "-o", str(output_bam),
        "-",
    ]
    logger.info(f"Aligning reads with {mapper} {' '.join(map_args)}")

    try:
        err_file.parent.mkdir(parents=True, exist_ok=True)
        with err_file.open("wb") as err_fh:
            sort_rc: Dict[str, int] = {}

            def consume(p_map: subprocess.Popen) -> None:
                p_sort = subprocess.Popen(sort_cmd, stdin=p_map.stdout, stderr=err_fh)
                p_map.stdout.close()
                sort_rc["rc"] = p_sort.wait()

            ok, stats = stream_map(reads, read_format, mm2_cmd, plan, threads, err_fh, consume,
                                   source_reference=source_reference)
            if not ok:
                logger.error(f"Read alignment failed (see {err_file})")
                return False, None
            if sort_rc.get("rc") != 0:
                logger.error(f"samtools sort failed (code {sort_rc.get('rc')}, see {err_file})")
                return False, None

        index_bam(output_bam, threads)
        logger.done(f"Alignment complete: {output_bam}")
        return True, stats

    except Exception as e:
        logger.error(f"Alignment failed: {e}")
        return False, None

    finally:
        _local_sort_tmp = work_dir / "sort_tmp"
        if _local_sort_tmp.is_dir():
            import shutil
            shutil.rmtree(_local_sort_tmp, ignore_errors=True)


# ---------------------------------------------------------------------------
# Cache metadata
# ---------------------------------------------------------------------------

def assembly_fingerprint(path: Path, chunk: int = 1 << 20) -> Optional[str]:
    """File size and a digest of the first and last *chunk* bytes of *path*
    (None when it cannot be read).

    Tells an assembly file overwritten in place from the one a cache was made
    from, without reading it whole; a copy or a touched file keeps it.
    """
    h = hashlib.sha1()
    try:
        size = path.stat().st_size
        with open(path, "rb") as fh:
            h.update(fh.read(chunk))
            if size > chunk:
                fh.seek(max(chunk, size - chunk))
                h.update(fh.read(chunk))
    except OSError:
        return None
    return f"{size}:{h.hexdigest()[:16]}"


def _run_settings(
    original_reads: Path,
    assembly: Path,
    reads_type: str,
    target_coverage: Optional[float],
    sampling: Optional[str],
    window_size: int,
    fast_chaining: bool = False,
) -> Dict[str, object]:
    return {
        "original_reads": str(original_reads.resolve()),
        "original_reads_name": original_reads.name,
        "assembly": str(assembly.resolve()),
        "assembly_name": assembly.name,
        "assembly_fingerprint": assembly_fingerprint(assembly),
        "reads_type": reads_type,
        "target_coverage": target_coverage,
        "sampling": sampling if target_coverage else None,
        "map_args": get_map_args(reads_type, fast_chaining),
        "window_size": window_size,
    }


def write_alignment_metadata(
    metadata_path: Path,
    original_reads: Path,
    assembly: Path,
    reads_type: str,
    target_coverage: Optional[float],
    downsampled: bool,
    window_size: int = 1000,
    sampling: Optional[str] = None,
    sample_stats: Optional[SampleStats] = None,
    fast_chaining: bool = False,
    requested_sampling: Optional[str] = None,
    cached_sample: Optional[Dict[str, object]] = None,
) -> None:
    """Write run metadata for cache validation (and sampling provenance).

    ``requested_sampling``: the mode asked for when a head sample was redone
    with bernoulli, so a later head request reuses the result.
    ``cached_sample``: the ``sample`` record of a reused cached alignment.
    """
    metadata = _run_settings(original_reads, assembly, reads_type, target_coverage,
                             sampling, window_size, fast_chaining)
    if target_coverage and requested_sampling and requested_sampling != sampling:
        metadata["requested_sampling"] = requested_sampling
    metadata["downsampled"] = downsampled or cached_sample is not None
    if cached_sample is not None and sample_stats is None:
        metadata["sample"] = cached_sample
    if sample_stats is not None:
        metadata["sample"] = {
            "mode": sample_stats.mode,
            "reads": sample_stats.reads_out,
            "bases": sample_stats.bases_out,
            "reads_read": sample_stats.reads_in,
            "bases_read": sample_stats.bases_in,
            "fraction": sample_stats.fraction,
        }
    try:
        with open(metadata_path, "w") as f:
            json.dump(metadata, f, indent=2)
    except Exception as e:
        logger.warning(f"Could not write alignment metadata: {e}")


def _metadata_matches(
    metadata: Dict[str, object],
    wanted: Dict[str, object],
    check_window: bool,
) -> bool:
    """Whether cached ``metadata`` serves a run with settings ``wanted``.

    Metadata from before ``map_args`` existed is an lr:hqae run and serves
    any mapper settings; before ``sampling`` existed, downsampling used rasusa
    (no longer reproduced), so a cached downsampled run is redone.
    """
    for key in ("original_reads", "assembly", "reads_type", "target_coverage"):
        if metadata.get(key) != wanted[key]:
            if key != "original_reads" and key != "assembly":
                logger.info(f"{key} changed: cached={metadata.get(key)}, current={wanted[key]}")
            return False
    if wanted["target_coverage"] and wanted["sampling"] not in (
            metadata.get("sampling"), metadata.get("requested_sampling")):
        return False
    if "map_args" in metadata and metadata["map_args"] != wanted["map_args"]:
        return False
    # Records from before the fingerprint serve the assembly path alone.
    if ("assembly_fingerprint" in metadata
            and metadata["assembly_fingerprint"] != wanted["assembly_fingerprint"]):
        logger.info("The assembly file changed since the cached alignment was made")
        return False
    if check_window and metadata.get("window_size") != wanted["window_size"]:
        logger.info(f"Window size changed: cached={metadata.get('window_size')}, "
                    f"current={wanted['window_size']}")
        return False
    return True


def check_alignment_cache(
    bam_path: Path,
    metadata_path: Path,
    original_reads: Path,
    assembly: Path,
    reads_type: str,
    target_coverage: Optional[float],
    sampling: Optional[str] = DEFAULT_SAMPLING,
    fast_chaining: bool = False,
) -> bool:
    """Check if a cached BAM alignment is valid for current parameters."""
    if not file_exists_and_valid(bam_path, min_size=100):
        return False
    if not metadata_path.exists():
        logger.info("No alignment metadata found, will realign")
        return False
    try:
        with open(metadata_path) as f:
            metadata = json.load(f)
    except (json.JSONDecodeError, OSError) as e:
        logger.warning(f"Invalid alignment metadata: {e}")
        return False
    wanted = _run_settings(original_reads, assembly, reads_type, target_coverage,
                           sampling, 0, fast_chaining)
    if not _metadata_matches(metadata, wanted, check_window=False):
        return False

    bai_path = Path(str(bam_path) + ".bai")
    csi_path = Path(str(bam_path) + ".csi")
    if not bai_path.exists() and not csi_path.exists():
        logger.info("BAM index missing, will create")
        if not have_exe("samtools"):
            return False
        try:
            subprocess.run(["samtools", "index", str(bam_path)], check=True,
                           stderr=subprocess.DEVNULL)
            logger.info("Created BAM index")
        except subprocess.CalledProcessError:
            logger.warning("Could not create BAM index, will realign")
            return False
    return True


def check_depth_cache(
    regions_bed_gz: Path,
    metadata_path: Path,
    original_reads: Path,
    assembly: Path,
    reads_type: str,
    target_coverage: Optional[float],
    window_size: int,
    sampling: Optional[str] = DEFAULT_SAMPLING,
    fast_chaining: bool = False,
) -> bool:
    """Check if cached window depth is valid for current parameters.

    Returns True if ``depth.regions.bed.gz`` exists and its metadata matches,
    so both mapping and depth calculation can be skipped.
    """
    if not file_exists_and_valid(regions_bed_gz, min_size=50):
        return False
    if not metadata_path.exists():
        return False
    try:
        with open(metadata_path) as f:
            metadata = json.load(f)
    except Exception:
        return False
    wanted = _run_settings(original_reads, assembly, reads_type, target_coverage,
                           sampling, window_size, fast_chaining)
    return _metadata_matches(metadata, wanted, check_window=True)


def _looks_position_ordered(stats: Dict[str, DepthStats], lengths: Dict[str, int]) -> bool:
    """A head sample covering under half of the contigs >= 1 Mb (bp-weighted).

    A random sample at any useful coverage covers nearly all of them; reads
    in coordinate order cover the first contigs only.
    """
    big = [c for c, n in lengths.items() if n >= 1_000_000 and c in stats]
    total = sum(lengths[c] for c in big)
    if not total:
        return False
    covered = sum(stats[c].breadth_1x * lengths[c] for c in big)
    return covered / total < 0.5


def calculate_depth_metrics(
    reads: Path,
    assembly: Path,
    contig_lengths: Dict[str, int],
    work_dir: Path,
    threads: int,
    reads_type: str = "lrhq",
    window_size: int = 1000,
    target_coverage: Optional[float] = None,
    keep_bam: bool = False,
    sampling: str = DEFAULT_SAMPLING,
    fast_chaining: bool = True,
    haplotype_alignment: str = "off",
    haplotype_pattern: str = DEFAULT_HAPLOTYPE_PATTERN,
) -> Dict[str, DepthStats]:
    """Calculate read depth metrics for an assembly.

    Main entry point for depth analysis:
    1. Format detection for input reads
    2. Cache validation (reuses earlier depth output and alignments)
    3. Sampling plan for ``target_coverage`` (streamed; no temporary reads)
    4. Alignment, sort and mosdepth window depth
    5. Parsing results into per-contig DepthStats
    6. Cleanup of the intermediate BAM (unless keep_bam=True)

    Args:
        reads: Path to reads file (FASTQ, BAM, CRAM)
        assembly: Path to assembly FASTA
        contig_lengths: Dictionary of contig names to lengths
        work_dir: Working directory for intermediate files
        threads: Number of threads to use
        reads_type: Read type for mapper settings ("lrhq", "r9", "sr")
        window_size: Window size for depth (default 1000bp)
        target_coverage: Sample reads to this coverage of the assembly before
            mapping. None or 0 maps every read. Pre-aligned BAM/CRAM files
            are used as they are.
        keep_bam: Keep the aligned BAMs made by this call (a cached
            depth output returns before any removal).
        sampling: "bernoulli" (each read with a fixed probability; any file
            order) or "head" (first reads up to the target; only for a single
            run's basecaller output).
        fast_chaining: For lrhq reads (default), align with plain
            DP chaining and a lower minimizer occurrence cap (2-2.75x less
            mapping CPU in maize; see BAM_FAST_CHAIN_ARGS). False: lr:hqae as is.
        haplotype_alignment: "auto" also aligns the reads to each haplotype
            group of contigs (:func:`ensure_haplotype_alignment`) when the
            contig names give two or more groups; "on" requires groups
            (ValueError otherwise); "off" does not (and removes an earlier
            one). Depth always comes from the alignment to the whole assembly.
        haplotype_pattern: regex whose one capture group is a contig's
            haplotype label (hifiasm ``h1tg``/``h2tg`` by default).

    Returns:
        Dictionary mapping contig names to DepthStats objects
    """
    work_dir.mkdir(parents=True, exist_ok=True)
    if target_coverage is not None and target_coverage <= 0:
        target_coverage = None
    groups = haplotype_groups_for(contig_lengths, haplotype_alignment, haplotype_pattern)
    name_groups = groups if groups else haplotype_groups(contig_lengths, haplotype_pattern)

    regions_file = work_dir / "depth.regions.bed.gz"
    metadata_path = work_dir / "alignment_metadata.json"

    def _haplotypes() -> None:
        # Reads split between the haplotypes only where both copies are
        # assembled and nearly identical; an assembly that kept one copy of
        # such regions (purged) carries the names but places its reads.
        share = (haplotype_split_share(reads, work_dir, contig_lengths, name_groups,
                                       reference=assembly)
                 if name_groups else None)
        hap_groups = groups
        if groups and haplotype_alignment == "auto":
            if share is None:
                logger.info(
                    f"Per-haplotype alignment not made: read MAPQ not measured (no read "
                    f"alignment, or under {SPLIT_MIN_READS} reads in the sampled windows; "
                    f"--haplotype-alignment on aligns them)")
                hap_groups = None
            elif share >= HAPLOTYPE_SPLIT_MAX_MAPQ20:
                logger.info(
                    f"Contig names give haplotypes, but {share:.0%} of the reads place at "
                    f"MAPQ >= {SPLIT_MIN_MAPQ}: no per-haplotype alignment")
                hap_groups = None
            else:
                logger.info(f"{share:.0%} of the reads place at MAPQ >= {SPLIT_MIN_MAPQ} "
                            f"(reads split between the haplotypes)")
        ensure_haplotype_alignment(
            reads, assembly, contig_lengths, hap_groups, work_dir, threads, reads_type,
            target_coverage, sampling, fast_chaining, haplotype_pattern)

    if check_depth_cache(regions_file, metadata_path, reads, assembly, reads_type,
                         target_coverage, window_size, sampling=sampling,
                         fast_chaining=fast_chaining):
        if read_tests_available(reads, work_dir):
            logger.info(f"Reusing cached depth output: {regions_file}")
            _haplotypes()
            return parse_mosdepth_regions(regions_file, contig_lengths)
        logger.info(
            "Cached depth output has no read alignment, and the copy read test "
            "has not run on it (an earlier run removed the alignment): "
            "realigning the reads"
        )
    # Depth is recomputed: copy read tests on the earlier output no longer apply.
    clear_read_tests_marker(work_dir)
    (work_dir / SPLIT_RECORD).unlink(missing_ok=True)

    try:
        read_format = detect_read_format(reads)
        logger.info(f"Detected read format: {read_format.value}")
    except ValueError as e:
        logger.error(f"{e}")
        return {}

    pre_aligned = read_format in (ReadFormat.ALIGNED_BAM, ReadFormat.ALIGNED_CRAM)

    # Remove output of an earlier run with other settings before writing.
    for stale in (regions_file, Path(str(regions_file) + ".csi")):
        if stale.exists():
            stale.unlink()

    assembly_size = sum(contig_lengths.values())
    bam_path = work_dir / "aligned_reads.sorted.bam"
    err_path = work_dir / "alignment.err"

    def _plan(mode: str) -> Optional[SamplePlan]:
        if pre_aligned:
            return None
        p = plan_sampling(reads, read_format, assembly_size, target_coverage, mode)
        if p is not None:
            logger.info(f"Sampling to ~{target_coverage:g}X: {p.describe()}")
        return p

    requested_sampling = sampling
    used_sampling: Dict[str, Optional[str]] = {}
    cached_sample: Dict[str, Dict[str, object]] = {}

    def _compute(plan: Optional[SamplePlan]):
        """Align and compute window depth; None on failure."""
        nonlocal bam_path
        st = None
        if pre_aligned:
            bam_path = reads
            logger.info("Using pre-aligned BAM/CRAM")
            bai_path = Path(str(reads) + ".bai")
            csi_path = Path(str(reads) + ".csi")
            if not bai_path.exists() and not csi_path.exists() and have_exe("samtools"):
                logger.info("Indexing BAM file")
                subprocess.run(["samtools", "index", "-@", str(threads), str(reads)],
                               check=True, stderr=subprocess.DEVNULL)
        elif check_alignment_cache(bam_path, metadata_path, reads, assembly,
                                   reads_type, target_coverage, sampling, fast_chaining):
            logger.info(f"Reusing cached alignment: {bam_path}")
            try:
                cached = json.loads(metadata_path.read_text())
                if cached.get("requested_sampling"):
                    used_sampling["mode"] = cached.get("sampling")
                if cached.get("sample"):
                    cached_sample["record"] = cached["sample"]
            except (OSError, json.JSONDecodeError):
                pass
        else:
            if bam_path.exists():
                bam_path.unlink()
            ok, st = align_reads_to_assembly(
                reads=reads, assembly=assembly, output_bam=bam_path, threads=threads,
                reads_type=reads_type, work_dir=work_dir, err_path=err_path, plan=plan,
                fast_chaining=fast_chaining)
            if not ok:
                logger.error("Read alignment failed")
                return None
        if not run_mosdepth(bam_path=bam_path, output_prefix=work_dir / "depth",
                            threads=threads, window_size=window_size,
                            err_path=work_dir / "mosdepth.err"):
            logger.error("mosdepth failed")
            return None
        if not regions_file.exists():
            logger.error(f"Depth output not found: {regions_file}")
            return None
        return st, parse_mosdepth_regions(regions_file, contig_lengths)

    plan = _plan(sampling)
    result = _compute(plan)
    if result is None:
        return {}
    stats, depth_stats = result

    # A head sample of reads in coordinate order covers the first contigs
    # only: redo it with per-read sampling.
    if plan is not None and plan.mode == "head" and _looks_position_ordered(depth_stats, contig_lengths):
        logger.warning("The first reads cover under half of the large contigs: the "
                       "reads look ordered by position. Sampling each read instead "
                       "(--depth-sampling bernoulli)")
        sampling = "bernoulli"
        regions_file.unlink()
        if not pre_aligned and bam_path.exists():
            bam_path.unlink()
        result = _compute(_plan(sampling))
        if result is None:
            return {}
        stats, depth_stats = result
    sampling = used_sampling.get("mode") or sampling

    if stats is not None:
        logger.info(f"Sampled {stats.reads_out:,} reads, {stats.bases_out / 1e9:.2f} Gb "
                    f"(~{stats.bases_out / assembly_size:.1f}X)")
    if not pre_aligned:
        write_alignment_metadata(
            metadata_path=metadata_path, original_reads=reads, assembly=assembly,
            reads_type=reads_type, target_coverage=target_coverage,
            downsampled=stats is not None, window_size=window_size,
            sampling=sampling, sample_stats=stats,
            fast_chaining=fast_chaining, requested_sampling=requested_sampling,
            cached_sample=cached_sample.get("record"))
    logger.info(f"Computed depth stats for {len(depth_stats)} contigs")
    _haplotypes()

    if not keep_bam:
        remove_haplotype_alignment(work_dir, keep_record=True)
    if not keep_bam and not pre_aligned and bam_path.exists():
        try:
            bam_path.unlink()
            bai_path = Path(str(bam_path) + ".bai")
            if bai_path.exists():
                bai_path.unlink()
            logger.info(f"Cleaned up intermediate BAM: {bam_path.name}")
        except Exception as e:
            logger.warning(f"Could not cleanup BAM: {e}")

    return depth_stats


def depth_alignment(reads: Path, work_dir: Path) -> Optional[Path]:
    """The read alignment behind the depth step, when it still exists.

    Pre-aligned BAM/CRAM input is used as given; otherwise the depth step's
    own ``aligned_reads.sorted.bam`` in *work_dir*, if present and indexed.
    """
    try:
        fmt = detect_read_format(reads)
    except ValueError:
        return None
    if fmt in (ReadFormat.ALIGNED_BAM, ReadFormat.ALIGNED_CRAM):
        return reads
    bam = work_dir / "aligned_reads.sorted.bam"
    if bam.exists() and (Path(str(bam) + ".bai").exists() or Path(str(bam) + ".csi").exists()):
        return bam
    return None


READ_TESTS_MARKER = "read_tests.done"


def read_tests_available(reads: Path, work_dir: Path) -> bool:
    """Whether the copy read test can run on, or has run on, this depth output.

    True when the read alignment is still there (:func:`depth_alignment`) or a
    run already tested its copy pairs with it and recorded so
    (:func:`mark_read_tests_done`); the test results are cached beside the
    depth output.  A depth cache from before the test existed has neither.
    """
    return (work_dir / READ_TESTS_MARKER).exists() or depth_alignment(reads, work_dir) is not None


def mark_read_tests_done(work_dir: Path) -> None:
    """Record that the copy read test and heterozygosity ran on this depth output."""
    (work_dir / READ_TESTS_MARKER).write_text("")


def clear_read_tests_marker(work_dir: Path) -> None:
    try:
        (work_dir / READ_TESTS_MARKER).unlink()
    except FileNotFoundError:
        pass


def remove_depth_alignment(work_dir: Path) -> None:
    """Remove the depth step's own BAMs and indexes (never a pre-aligned
    input): the alignment to the whole assembly and the per-haplotype one
    (whose record stays, so a rerun does not realign it)."""
    remove_haplotype_alignment(work_dir, keep_record=True)
    bam = work_dir / "aligned_reads.sorted.bam"
    existed = bam.exists()
    for p in (bam, Path(str(bam) + ".bai"), Path(str(bam) + ".csi")):
        try:
            if p.exists():
                p.unlink()
        except OSError as e:
            logger.warning(f"Could not remove {p}: {e}")
    if existed and not bam.exists():
        logger.info(f"Removed the read alignment: {bam.name}")


# ---------------------------------------------------------------------------
# Per-haplotype alignment (both haplotypes in one FASTA)
# ---------------------------------------------------------------------------
# Reads aligned to an assembly holding both haplotypes split between them and
# align with MAPQ 0 wherever the haplotypes are nearly identical, so read
# evidence (split and spanning reads at misjoins, heterozygous sites) comes
# from reads aligned to each haplotype's contigs separately, merged into one
# BAM: each read appears once per haplotype.  Depth stays from the alignment
# to the whole assembly, where each read lands on one haplotype.

HAPLOTYPE_BAM = "aligned_reads.haplotypes.sorted.bam"
HAPLOTYPE_RECORD = "haplotype_alignment.json"
HAPLOTYPE_MODES = ("auto", "on", "off")


def haplotype_groups_for(
    contig_lengths: Dict[str, int],
    mode: str,
    pattern: str = DEFAULT_HAPLOTYPE_PATTERN,
) -> Optional[Dict[str, List[str]]]:
    """Haplotype groups to align to under *mode* (None: no per-haplotype
    alignment).  ValueError for an unknown mode, a bad pattern, or ``on``
    without two groups."""
    if mode not in HAPLOTYPE_MODES:
        raise ValueError(f"haplotype alignment mode {mode!r}: use one of {HAPLOTYPE_MODES}")
    if mode == "off":
        return None
    groups = haplotype_groups(contig_lengths, pattern)
    if groups is None and mode == "on":
        raise ValueError(
            f"--haplotype-alignment on: the contig names give fewer than two haplotype "
            f"groups each holding 10% of the assembly (pattern {pattern!r})")
    return groups


def haplotype_alignment(work_dir: Path) -> Optional[Path]:
    """The per-haplotype BAM in *work_dir*, if present and indexed."""
    bam = work_dir / HAPLOTYPE_BAM
    if bam.exists() and (Path(str(bam) + ".bai").exists() or Path(str(bam) + ".csi").exists()):
        return bam
    return None


SPLIT_RECORD = "haplotype_split.json"
SPLIT_MIN_MAPQ = 20
# auto: per-haplotype alignment below this share of reads at MAPQ >= 20
HAPLOTYPE_SPLIT_MAX_MAPQ20 = 0.5
SPLIT_CONTIGS = 40
SPLIT_WINDOWS = 5
SPLIT_WINDOW_BP = 10_000
SPLIT_MIN_READS = 50


SPLIT_UNINDEXED_RECORDS = 200_000


def measure_mapq_share(
    bam: Path,
    contig_lengths: Dict[str, int],
    groups: Dict[str, List[str]],
    reference: Optional[Path] = None,
) -> Tuple[int, Optional[float]]:
    """Primary alignments starting in windows spread over the largest contigs
    of the haplotype groups, and the share of them at MAPQ >= 20 (None with
    fewer than ``SPLIT_MIN_READS``).  Counting by start position counts a
    long read once; windows on a contig never overlap.  An alignment without
    an index (aligned reads given as input) is read from its start instead:
    the primary alignments on group contigs among its first
    ``SPLIT_UNINDEXED_RECORDS`` records.  *reference* decodes CRAM."""
    import pysam
    names = sorted((c for g in groups.values() for c in g),
                   key=lambda c: -contig_lengths.get(c, 0))[:SPLIT_CONTIGS]
    kwargs = ({"reference_filename": str(reference)}
              if reference is not None and str(bam).endswith(".cram") else {})
    n = good = 0
    with pysam.AlignmentFile(str(bam), **kwargs) as fh:
        if not fh.has_index():
            wanted = {c for g in groups.values() for c in g}
            for i, r in enumerate(fh.fetch(until_eof=True)):
                if i >= SPLIT_UNINDEXED_RECORDS:
                    break
                if (r.is_unmapped or r.is_secondary or r.is_supplementary
                        or r.reference_name not in wanted):
                    continue
                n += 1
                good += r.mapping_quality >= SPLIT_MIN_MAPQ
            return n, (good / n if n >= SPLIT_MIN_READS else None)
        present = set(fh.references)
        for c in names:
            length = contig_lengths.get(c, 0)
            if c not in present or length <= 0:
                continue
            starts = [int((i + 0.5) * length / SPLIT_WINDOWS) for i in range(SPLIT_WINDOWS)]
            for lo, nxt in zip(starts, starts[1:] + [length]):
                hi = min(nxt, lo + SPLIT_WINDOW_BP)
                if hi <= lo:
                    continue
                for r in fh.fetch(c, lo, hi):
                    if r.is_unmapped or r.is_secondary or r.is_supplementary:
                        continue
                    if lo <= r.reference_start < hi:
                        n += 1
                        good += r.mapping_quality >= SPLIT_MIN_MAPQ
    return n, (good / n if n >= SPLIT_MIN_READS else None)


def _bam_stamp(bam: Path) -> List[int]:
    st = bam.stat()
    return [st.st_size, st.st_mtime_ns]


def haplotype_split_share(
    reads: Path,
    work_dir: Path,
    contig_lengths: Dict[str, int],
    groups: Dict[str, List[str]],
    reference: Optional[Path] = None,
) -> Optional[float]:
    """The MAPQ >= 20 share of :func:`measure_mapq_share` on the depth
    alignment, recorded in ``haplotype_split.json`` with the groups' contig
    digest (reused while the alignment and the groups are unchanged, or for
    the same groups after the alignment was removed).  None without an
    alignment or record, or with too few reads."""
    record_path = work_dir / SPLIT_RECORD
    try:
        stored = json.loads(record_path.read_text())
    except (OSError, ValueError):
        stored = {}
    digest = _groups_digest(groups, [])
    same_groups = stored.get("contigs_digest") == digest
    bam = depth_alignment(reads, work_dir)
    if bam is None:
        return stored.get("mapq20_share") if same_groups else None
    if (same_groups and stored.get("bam") == str(bam)
            and stored.get("bam_stamp") == _bam_stamp(bam)):
        return stored.get("mapq20_share")
    try:
        n, share = measure_mapq_share(bam, contig_lengths, groups, reference=reference)
    except (OSError, ValueError) as e:
        logger.warning(f"Could not read {bam} to measure read MAPQ: {e}")
        return None
    record_path.write_text(json.dumps(
        {"bam": str(bam), "bam_stamp": _bam_stamp(bam), "contigs_digest": digest,
         "reads_counted": n, "mapq20_share": share}, indent=2) + "\n")
    return share


def reads_split_by_haplotype(work_dir: Path) -> Optional[bool]:
    """Whether reads split between the haplotypes (MAPQ >= 20 share below
    ``HAPLOTYPE_SPLIT_MAX_MAPQ20``), from ``haplotype_split.json``; None when
    not measured."""
    try:
        share = json.loads((work_dir / SPLIT_RECORD).read_text()).get("mapq20_share")
    except (OSError, ValueError):
        return None
    return None if share is None else share < HAPLOTYPE_SPLIT_MAX_MAPQ20


def evidence_alignment(reads: Path, work_dir: Path) -> Optional[Path]:
    """The alignment to take read evidence from: the per-haplotype BAM when
    there is one, else the alignment behind the depth step."""
    return haplotype_alignment(work_dir) or depth_alignment(reads, work_dir)


def alignment_assembly(bam: Path) -> Optional[str]:
    """The assembly FASTA (resolved path) the depth step aligned *bam* to,
    from its record beside it; None when unknown."""
    record = bam.parent / (HAPLOTYPE_RECORD if bam.name == HAPLOTYPE_BAM
                           else "alignment_metadata.json")
    try:
        d = json.loads(record.read_text())
    except (OSError, ValueError):
        return None
    settings = d.get("settings", d)
    value = settings.get("assembly") if isinstance(settings, dict) else None
    return str(value) if value else None


def remove_haplotype_alignment(work_dir: Path, keep_record: bool = False) -> None:
    """Remove the per-haplotype BAM (and its record unless *keep_record*)."""
    bam = work_dir / HAPLOTYPE_BAM
    existed = bam.exists()
    paths = [bam, Path(str(bam) + ".bai"), Path(str(bam) + ".csi")]
    if not keep_record:
        paths.append(work_dir / HAPLOTYPE_RECORD)
    for p in paths:
        try:
            if p.exists():
                p.unlink()
        except OSError as e:
            logger.warning(f"Could not remove {p}: {e}")
    if existed and not bam.exists():
        logger.info(f"Removed the per-haplotype read alignment: {bam.name}")


def _groups_digest(groups: Dict[str, List[str]], unmatched: List[str]) -> str:
    import hashlib
    h = hashlib.sha256()
    for g, names in groups.items():
        h.update(f"{g}:{','.join(names)}\n".encode())
    h.update(f"unmatched:{','.join(unmatched)}\n".encode())
    return h.hexdigest()


def _haplotype_record(
    reads: Path,
    assembly: Path,
    reads_type: str,
    target_coverage: Optional[float],
    sampling: Optional[str],
    fast_chaining: bool,
    pattern: str,
    groups: Dict[str, List[str]],
    unmatched: List[str],
    depth_sample: Optional[Dict[str, object]],
) -> Dict[str, object]:
    try:
        st = assembly.stat()
        stamp = [st.st_size, st.st_mtime_ns]
    except OSError:
        stamp = None
    return {
        "settings": _run_settings(reads, assembly, reads_type, target_coverage,
                                  sampling, 0, fast_chaining),
        "assembly_stamp": stamp,
        "pattern": pattern,
        "groups": {g: len(names) for g, names in groups.items()},
        "unmatched": len(unmatched),
        "contigs_digest": _groups_digest(groups, unmatched),
        "depth_sample": depth_sample,
    }


def _depth_record(work_dir: Path) -> Dict[str, object]:
    try:
        return json.loads((work_dir / "alignment_metadata.json").read_text())
    except (OSError, ValueError):
        return {}


def _record_matches(stored: Dict[str, object], wanted: Dict[str, object]) -> bool:
    """Whether the stored per-haplotype record serves *wanted*: the same
    groups, sample and mapper settings (sampling as :func:`_metadata_matches`)."""
    for key in ("assembly_stamp", "pattern", "contigs_digest", "depth_sample"):
        if stored.get(key) != wanted[key]:
            return False
    s, w = stored.get("settings"), wanted["settings"]
    return isinstance(s, dict) and _metadata_matches(s, w, check_window=False)


def _sample_plan(depth_sample: Optional[Dict[str, object]], target_coverage: Optional[float],
                 assembly_size: int) -> Optional[SamplePlan]:
    """The sampling plan that drew the depth step's reads, from its record
    (the sampler is seeded, so the same plan draws the same reads)."""
    if not depth_sample or not target_coverage:
        return None
    target_bases = int(target_coverage * assembly_size)
    if depth_sample.get("mode") == "head":
        return SamplePlan("head", target_bases)
    fraction = depth_sample.get("fraction")
    if depth_sample.get("mode") == "bernoulli" and fraction:
        return SamplePlan("bernoulli", target_bases, fraction=float(fraction))
    return None


def ensure_haplotype_alignment(
    reads: Path,
    assembly: Path,
    contig_lengths: Dict[str, int],
    groups: Optional[Dict[str, List[str]]],
    work_dir: Path,
    threads: int,
    reads_type: str,
    target_coverage: Optional[float],
    sampling: Optional[str],
    fast_chaining: bool,
    pattern: str = DEFAULT_HAPLOTYPE_PATTERN,
) -> Optional[Path]:
    """The per-haplotype BAM for *groups*, aligned unless a current one exists.

    The reads drawn for the depth step (the same sampling record) are aligned
    to each group's contigs plus the contigs of no group, with the depth
    step's mapper settings, and the sorted BAMs merged; records on contigs of
    no group are kept from the first group only, so every read appears once
    per haplotype.  Without *groups*, an earlier per-haplotype alignment is
    removed.  Not realigned when the record matches and the BAM was removed
    after the read tests ran on it (``read_tests.done``).  Returns the BAM,
    or None (no groups, tests done, or alignment failed: logged, the run
    goes on without per-haplotype evidence).
    """
    if not groups:
        remove_haplotype_alignment(work_dir)
        return None
    unmatched = unmatched_contigs(contig_lengths, groups)
    depth_rec = _depth_record(work_dir)
    depth_sample = depth_rec.get("sample")
    if target_coverage and depth_rec.get("requested_sampling") == sampling:
        sampling = depth_rec.get("sampling")   # a head sample redone per read
    wanted = _haplotype_record(reads, assembly, reads_type, target_coverage, sampling,
                               fast_chaining, pattern, groups, unmatched, depth_sample)
    record_path = work_dir / HAPLOTYPE_RECORD
    try:
        stored = json.loads(record_path.read_text())
    except (OSError, ValueError):
        stored = {}
    current = bool(stored) and _record_matches(stored, wanted)
    bam = work_dir / HAPLOTYPE_BAM
    if current and haplotype_alignment(work_dir) is not None:
        logger.info(f"Reusing cached per-haplotype alignment: {bam}")
        return bam
    if current and (work_dir / READ_TESTS_MARKER).exists() and not bam.exists():
        logger.info(f"Per-haplotype alignment removed after the read tests ran on it; not "
                    f"realigned (remove {work_dir / READ_TESTS_MARKER} to realign the reads)")
        return None
    remove_haplotype_alignment(work_dir)

    labels = ", ".join(f"{g} ({len(names)} contigs)" for g, names in groups.items())
    logger.info(f"Aligning reads to each haplotype separately: {labels}"
                + (f"; {len(unmatched)} contigs of no group aligned with each" if unmatched else ""))
    try:
        read_format = detect_read_format(reads)
    except ValueError as e:
        logger.error(f"Per-haplotype alignment skipped: {e}")
        return None
    plan = None
    if read_format not in (ReadFormat.ALIGNED_BAM, ReadFormat.ALIGNED_CRAM):
        plan = _sample_plan(depth_sample, target_coverage, sum(contig_lengths.values()))
    if not have_exe("samtools"):
        logger.error("Per-haplotype alignment skipped: samtools not found in PATH")
        return None

    from dnadis.utils.sequence_utils import write_filtered_fasta

    parts: List[Path] = []
    scratch: List[Path] = []
    ok = False
    try:
        for i, (g, names) in enumerate(groups.items()):
            # files by group number: a label from --haplotype-pattern can hold
            # characters a file name cannot
            fasta = work_dir / f"hap_{i + 1}.fa"
            part = work_dir / f"hap_{i + 1}.sorted.bam"
            scratch += [fasta, part, Path(str(part) + ".bai")]
            for p in (part, Path(str(part) + ".bai")):
                if p.exists():
                    p.unlink()
            write_filtered_fasta(assembly, fasta, set(names) | set(unmatched))
            logger.info(f"Haplotype {g}: aligning reads")
            done, _ = align_reads_to_assembly(
                reads=reads, assembly=fasta, output_bam=part, threads=threads,
                reads_type=reads_type, work_dir=work_dir,
                err_path=work_dir / f"hap_{i + 1}.alignment.err", plan=plan,
                fast_chaining=fast_chaining,
                source_reference=assembly if read_format == ReadFormat.ALIGNED_CRAM else None)
            if not done:
                logger.error(f"Per-haplotype alignment failed for haplotype {g}; "
                             f"read evidence comes from the whole-assembly alignment")
                return None
            if i > 0:
                # unmapped records (minimap2 -a writes them) and records on
                # contigs of no group come from the first group only
                kept = work_dir / f"hap_{i + 1}.kept.bam"
                scratch.append(kept)
                view = ["samtools", "view", "-b", "-@", str(threads), "-F", "4"]
                if unmatched:
                    bed = work_dir / f"hap_{i + 1}.contigs.bed"
                    scratch.append(bed)
                    bed.write_text("".join(f"{n}\t0\t{contig_lengths[n]}\n" for n in names))
                    view += ["-L", str(bed)]
                subprocess.run(view + ["-o", str(kept), str(part)], check=True,
                               stderr=subprocess.DEVNULL)
                part = kept
            parts.append(part)
        tmp = work_dir / (HAPLOTYPE_BAM + ".tmp")
        scratch.append(tmp)
        subprocess.run(["samtools", "merge", "-f", "-@", str(threads), "-o", str(tmp),
                        *map(str, parts)], check=True, stderr=subprocess.DEVNULL)
        tmp.replace(bam)
        index_bam(bam, threads)
        record_path.write_text(json.dumps(wanted, indent=2))
        ok = True
        logger.done(f"Per-haplotype alignment complete: {bam}")
        return bam
    except (OSError, subprocess.CalledProcessError) as e:
        logger.error(f"Per-haplotype alignment failed: {e}; read evidence comes from "
                     f"the whole-assembly alignment")
        return None
    finally:
        for p in scratch:
            try:
                if p.exists():
                    p.unlink()
            except OSError:
                pass
        if not ok:
            remove_haplotype_alignment(work_dir)
