"""Resource estimation for distributed job submission.

Each ``estimate_*`` function returns a :class:`ResourceSpec` with cores,
memory, and wall-time sized for the given input files.  All estimates are
deliberately generous — under-requesting causes SLURM OOM kills which are
far more expensive than over-requesting.

Estimates are capped by :func:`~dnadis.utils.distributed.clamp_resources`
before submission.
"""
from __future__ import annotations

import gzip
import math
import os
from pathlib import Path, PurePosixPath
from typing import Optional

from dnadis.utils.distributed import ClusterConfig, ResourceSpec, clamp_resources


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------
def _file_size_bytes(path: Path) -> int:
    """Return file size in bytes, or 0 if the file doesn't exist."""
    try:
        return path.stat().st_size
    except OSError:
        return 0


def estimate_fasta_bp(path: Path) -> int:
    """Estimate genome size in base pairs from a FASTA file size.

    gzip compresses nucleotide FASTA about 4-fold (one compressed byte per
    ~4 bp); plain FASTA is ~98% sequence once headers and newlines are
    excluded.
    """
    size = _file_size_bytes(path)
    if size == 0:
        return 0

    name = path.name.lower()
    if name.endswith(".gz") or name.endswith(".bgz"):
        return int(size * 4.0)
    return int(size * 0.98)


# minimap2 whole-assembly alignment memory (synteny, pairwise): the target
# index (~8 bytes per target base, with -f1 and the asm presets) plus the
# query mini-batch (-K) in flight: sequence, per-thread chaining buffers and
# the alignments (with CIGARs) of every sequence in the batch until it is
# written.  Measured with the whole query in one batch, 32 threads, asm20
# against a 3.1 Gb target: peak RSS 68 GB for a 3.1 Gb query (26 GB with
# -K 500M) and 91 GB for a 6 Gb query, i.e. 12-16 bytes per query base.
_MM2_INDEX_BYTES_PER_BP = 8
_MM2_FIXED_GB = 2.0
_MM2_BATCH_BYTES_PER_BP = 15
_MM2_DEFAULT_BATCH_BP = 500_000_000  # minimap2's own -K
# FASTA sizes are estimates; -K gets a margin so that the whole query fits
# (an estimate short by more only leaves a small second batch).
_MM2_BATCH_MARGIN = 1.1
_MM2_MEMORY_HEADROOM = 0.9  # share of the available memory a batch may plan to use


def _cgroup_mounts(proc: Path) -> dict[str, tuple[str, Path]]:
    """cgroup hierarchies holding the memory controller, from mountinfo.

    Keys are "" (v2) and "memory" (v1, whatever the controller is co-mounted
    with); values are the hierarchy path mounted and the mount point.
    """
    mounts: dict[str, tuple[str, Path]] = {}
    try:
        lines = (proc / "mountinfo").read_text().splitlines()
    except OSError:
        return mounts
    for line in lines:
        pre, sep, post = line.partition(" - ")
        fields, fs = pre.split(), post.split()
        if not sep or len(fields) < 5 or len(fs) < 3:
            continue
        if fs[0] == "cgroup2":
            mounts.setdefault("", (fields[3], Path(fields[4])))
        elif fs[0] == "cgroup" and "memory" in fs[2].split(","):
            mounts.setdefault("memory", (fields[3], Path(fields[4])))
    return mounts


def _cgroup_memory_limits(proc: Path = Path("/proc/self")) -> list[int]:
    """Memory limits (bytes) on this process's cgroup and every ancestor up
    to the hierarchy root, v2 and v1; [] if none.

    Limits sit on ancestors as often as on the process's own cgroup: systemd
    caps the user slice above the session scope, SLURM the job above the
    step and task.
    """
    mounts = _cgroup_mounts(proc)
    try:
        lines = (proc / "cgroup").read_text().splitlines()
    except OSError:
        return []
    limits = []
    for line in lines:
        parts = line.split(":", 2)
        if len(parts) != 3:
            continue
        _, controllers, rel = parts
        if controllers == "":
            key, name = "", "memory.max"
        elif "memory" in controllers.split(","):
            key, name = "memory", "memory.limit_in_bytes"
        else:
            continue
        if key not in mounts:
            continue
        mount_root, mount_point = mounts[key]
        try:
            sub = PurePosixPath(rel).relative_to(mount_root)
        except ValueError:
            sub = PurePosixPath(".")  # path outside the mounted part
        cgroup_dir = mount_point / sub
        while True:
            try:
                value = (cgroup_dir / name).read_text().strip()
            except OSError:
                value = ""
            if value.isdigit():
                limits.append(int(value))  # "max" (v2) is no limit
            if cgroup_dir == mount_point or cgroup_dir.parent == cgroup_dir:
                break
            cgroup_dir = cgroup_dir.parent
    return limits


def _physical_memory_bytes() -> Optional[int]:
    """Physical RAM (bytes), or None."""
    try:
        return os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_PHYS_PAGES")
    except (ValueError, OSError, AttributeError):
        return None


def _mem_available_bytes() -> Optional[int]:
    """MemAvailable from /proc/meminfo (bytes), or None."""
    try:
        for line in Path("/proc/meminfo").read_text().splitlines():
            if line.startswith("MemAvailable:"):
                return int(line.split()[1]) * 1024
    except (OSError, ValueError, IndexError):
        pass
    return None


def available_memory_gb() -> Optional[float]:
    """Memory this process may use, in GB.

    The SLURM allocation when there is one, else the smaller of physical RAM
    and the memory currently available (other processes on a shared host);
    either way no more than the cgroup limits of the process and its
    ancestors (containers, systemd slices, a SLURM job; a shell from salloc
    runs on the login node with the allocation in its environment).  None
    when none of these is known.
    """
    limits = [c for c in _cgroup_memory_limits() if c > 0]
    slurm_gb = None
    per_node = os.environ.get("SLURM_MEM_PER_NODE")
    per_cpu = os.environ.get("SLURM_MEM_PER_CPU")
    cpus = os.environ.get("SLURM_CPUS_ON_NODE")
    if per_node and per_node.isdigit() and int(per_node) > 0:
        slurm_gb = int(per_node) / 1024
    elif per_cpu and per_cpu.isdigit() and cpus and cpus.isdigit():
        slurm_gb = int(per_cpu) * int(cpus) / 1024
    if slurm_gb is not None:
        return min([slurm_gb] + [c / 1e9 for c in limits])
    candidates = list(limits)
    for value in (_physical_memory_bytes(), _mem_available_bytes()):
        if value is not None and value > 0:
            candidates.append(value)
    return min(candidates) / 1e9 if candidates else None


def minimap2_memory_gb(
    target_bp: int, batch_bp: int, query_bp: Optional[int] = None,
) -> float:
    """Memory (GB) of a minimap2 whole-assembly alignment with a mini-batch
    of *batch_bp* query bases (at least minimap2's default batch).

    A batch holds no more than the query, so with *query_bp* (an estimate,
    given the same margin as -K) a query smaller than the batch is costed
    at its own size.
    """
    in_flight = max(_MM2_DEFAULT_BATCH_BP, batch_bp)
    if query_bp is not None:
        in_flight = min(in_flight, int(query_bp * _MM2_BATCH_MARGIN))
    return (
        target_bp * _MM2_INDEX_BYTES_PER_BP / 1e9
        + in_flight * _MM2_BATCH_BYTES_PER_BP / 1e9
        + _MM2_FIXED_GB
    )


def minimap2_whole_batch_bp(query_bp: int) -> int:
    """-K (bases) that holds all of a query of about *query_bp* bases."""
    return max(_MM2_DEFAULT_BATCH_BP, int(query_bp * _MM2_BATCH_MARGIN))


def minimap2_request_gb(target_bp: int, query_bp: int) -> float:
    """Memory (GB) to request for a job that aligns the whole query in one
    batch: :func:`minimap2_batch_bp` given this much picks the whole batch.
    """
    return minimap2_memory_gb(
        target_bp, minimap2_whole_batch_bp(query_bp), query_bp,
    ) / _MM2_MEMORY_HEADROOM


def minimap2_batch_bp(
    target_bp: int, query_bp: int, memory_gb: Optional[float],
) -> int:
    """Mini-batch size (-K, bases) for a query of about *query_bp* bases.

    The whole query (:func:`minimap2_whole_batch_bp`) when a batch of that
    size fits *memory_gb* (:func:`minimap2_memory_gb`) or the memory is
    unknown; else the largest batch that fits, never below minimap2's
    default (500M), which then may not fit either.
    """
    whole = minimap2_whole_batch_bp(query_bp)
    if memory_gb is None:
        return whole
    spare_gb = (
        memory_gb * _MM2_MEMORY_HEADROOM
        - target_bp * _MM2_INDEX_BYTES_PER_BP / 1e9 - _MM2_FIXED_GB
    )
    fits = int(spare_gb * 1e9 / _MM2_BATCH_BYTES_PER_BP)
    return max(_MM2_DEFAULT_BATCH_BP, min(whole, fits))


# Global safety multiplier for wall-time estimates.  Under-requesting causes
# SLURM TIMEOUT kills which hang the coordinator (executorlib futures never
# resolve), so we deliberately over-request.  Over-requesting only wastes
# scheduler priority, not actual compute time — jobs exit as soon as they finish.
_TIME_SAFETY_FACTOR = 3


def _scale_time(base_minutes: int, genome_bp: int, scale_bp: int = 500_000_000) -> int:
    """Scale wall-time linearly with genome size, then apply safety factor.

    *base_minutes* is for a genome of *scale_bp* bases.
    Minimum returned is *base_minutes* × ``_TIME_SAFETY_FACTOR``.
    """
    if genome_bp <= 0:
        return base_minutes * _TIME_SAFETY_FACTOR
    factor = max(1.0, genome_bp / scale_bp)
    return max(base_minutes, int(math.ceil(base_minutes * factor * _TIME_SAFETY_FACTOR)))


# ---------------------------------------------------------------------------
# Per-phase estimators
# ---------------------------------------------------------------------------
def estimate_synteny_resources(
    ref_path: Path,
    qry_path: Path,
    synteny_mode: str,
    config: ClusterConfig,
) -> ResourceSpec:
    """Estimate resources for synteny alignment (phase 3)."""
    ref_bp = estimate_fasta_bp(ref_path)
    qry_bp = estimate_fasta_bp(qry_path)

    if synteny_mode == "protein":
        # miniprot: memory dominated by query index
        mem_gb = max(2.0, qry_bp * 6 / 1e9 + 1.0)
        time_min = _scale_time(30, qry_bp)
    else:
        # minimap2 whole-genome: reference index plus the whole query in
        # one mini-batch (external_tools.query_batch_option); a smaller
        # allocation gets a smaller batch.
        mem_gb = max(4.0, minimap2_request_gb(ref_bp, qry_bp))
        time_min = _scale_time(60, max(ref_bp, qry_bp))

    cores = min(32, config.max_threads)

    spec = ResourceSpec(
        cores=cores,
        memory_gb=mem_gb,
        time_minutes=time_min,
        job_name="synteny",
    )
    return clamp_resources(spec, config)


def estimate_blast_resources(
    query_path: Path,
    config: ClusterConfig,
    job_name: str = "blast",
) -> ResourceSpec:
    """Estimate resources for BLAST-based detection (organelle, rDNA)."""
    qry_bp = estimate_fasta_bp(query_path)
    time_min = _scale_time(15, qry_bp, scale_bp=200_000_000)

    spec = ResourceSpec(
        cores=min(8, config.max_threads),
        memory_gb=2.0,
        time_minutes=time_min,
        job_name=job_name,
    )
    return clamp_resources(spec, config)


def estimate_debris_resources(
    query_path: Path,
    config: ClusterConfig,
) -> ResourceSpec:
    """Estimate resources for chromosome debris detection (phase 6)."""
    qry_bp = estimate_fasta_bp(query_path)
    mem_gb = max(2.0, qry_bp * 8 / 1e9 + 1.0)
    time_min = _scale_time(30, qry_bp)

    spec = ResourceSpec(
        cores=min(8, config.max_threads),
        memory_gb=mem_gb,
        time_minutes=time_min,
        job_name="debris",
    )
    return clamp_resources(spec, config)


def estimate_reference_homology_resources(
    ref_path: Path,
    query_bp: int,
    config: ClusterConfig,
) -> ResourceSpec:
    """Estimate resources for the reference homology alignment of contigs
    left after the earlier phases (phase 8): *query_bp* bases of them,
    aligned to the whole reference with minimap2's default mini-batch.

    Time grows with the query and with the reference: these contigs failed the
    synteny gate and are often repeat-dense, so each seeds hits across a larger
    reference, and indexing it takes ~10 minutes per Gb.
    """
    ref_bp = estimate_fasta_bp(ref_path)
    mem_gb = max(4.0, minimap2_memory_gb(ref_bp, _MM2_DEFAULT_BATCH_BP, query_bp)
                 / _MM2_MEMORY_HEADROOM)
    ref_factor = max(1.0, ref_bp / 1_000_000_000)
    time_minutes = (_scale_time(60, int(query_bp * ref_factor))
                    + int(math.ceil(10 * ref_bp / 1_000_000_000)))
    spec = ResourceSpec(
        cores=min(16, config.max_threads),
        memory_gb=mem_gb,
        time_minutes=time_minutes,
        job_name="ref_homology",
    )
    return clamp_resources(spec, config)


def estimate_cobiont_resources(
    centrifuger_idx: str,
    config: ClusterConfig,
) -> ResourceSpec:
    """Estimate resources for cobiont detection (phase 7)."""
    # Index size drives memory; try .1.cfr first, fall back to prefix.cfr
    idx_path = Path(centrifuger_idx + ".1.cfr")
    if not idx_path.exists():
        idx_path = Path(centrifuger_idx + ".cfr")
    idx_bytes = _file_size_bytes(idx_path)
    mem_gb = max(4.0, idx_bytes * 1.2 / 1e9 + 2.0)

    spec = ResourceSpec(
        cores=min(16, config.max_threads),
        memory_gb=mem_gb,
        time_minutes=30 * _TIME_SAFETY_FACTOR,
        job_name="cobiont",
    )
    return clamp_resources(spec, config)


def estimate_pairwise_resources(
    left_fasta: Path,
    right_fasta: Path,
    config: ClusterConfig,
    *,
    protein: bool = False,
) -> ResourceSpec:
    """Estimate resources for pairwise assembly-vs-assembly synteny alignment.

    *protein*: miniprot against each assembly in turn, rather than minimap2.
    """
    left_bp = estimate_fasta_bp(left_fasta)
    right_bp = estimate_fasta_bp(right_fasta)
    max_bp = max(left_bp, right_bp)

    if protein:
        # miniprot: one assembly's index at a time
        mem_gb = max(4.0, max_bp * 8 / 1e9 + 2.0)
    else:
        # minimap2 whole-genome: target (left) index plus the whole query
        # (right) in one mini-batch (external_tools.query_batch_option); a
        # smaller allocation gets a smaller batch.
        mem_gb = max(4.0, minimap2_request_gb(left_bp, right_bp))
    time_min = _scale_time(30, max_bp)
    cores = min(32, config.max_threads)

    spec = ResourceSpec(
        cores=cores,
        memory_gb=mem_gb,
        time_minutes=time_min,
        job_name="pairwise",
    )
    return clamp_resources(spec, config)


def estimate_sister_alignment_resources(
    anchors_fasta: Path,
    config: ClusterConfig,
) -> ResourceSpec:
    """Estimate resources for aligning pooled candidates to one sister's anchors."""
    target_bp = estimate_fasta_bp(anchors_fasta)

    # minimap2 index of the anchors dominates memory; the query set is small.
    mem_gb = max(4.0, target_bp * 8 / 1e9 + 2.0)
    time_min = _scale_time(30, target_bp)
    cores = min(32, config.max_threads)

    spec = ResourceSpec(
        cores=cores,
        memory_gb=mem_gb,
        time_minutes=time_min,
        job_name="sister_aln",
    )
    return clamp_resources(spec, config)


def estimate_compleasm_resources(
    fasta_path: Path,
    config: ClusterConfig,
) -> ResourceSpec:
    """Estimate resources for compleasm BUSCO evaluation (phase 15)."""
    qry_bp = estimate_fasta_bp(fasta_path)
    # compleasm/miniprot: memory scales modestly with genome size
    mem_gb = max(4.0, qry_bp * 4 / 1e9 + 2.0)
    # the job also chooses the chromosome and other contigs' hits again
    # (compleasm analyze per set, in parallel: ~12 min for a 2.3 Gb assembly)
    time_min = _scale_time(30, qry_bp) + _scale_time(5, qry_bp)

    spec = ResourceSpec(
        cores=min(16, config.max_threads),
        memory_gb=mem_gb,
        time_minutes=time_min,
        job_name="compleasm",
    )
    return clamp_resources(spec, config)


def estimate_busco_selection_resources(n_groups: int, config: ClusterConfig) -> ResourceSpec:
    """BUSCO hits of contig subsets chosen again from a compleasm run
    (``compleasm analyze``, one process per subset, each holding its share of
    the miniprot alignments: ~0.9 GB and ~10 min for a 0.7 GB GFF)."""
    from dnadis.detection.compleasm import MAX_SELECT_WORKERS

    cores = max(1, min(n_groups, MAX_SELECT_WORKERS))
    spec = ResourceSpec(cores=cores, memory_gb=2.0 + 1.5 * cores, time_minutes=120,
                        job_name="busco_selection")
    return clamp_resources(spec, config)


def estimate_read_test_resources(config: ClusterConfig) -> ResourceSpec:
    """Resources for the copy read test on the depth alignment (phase 12;
    pysam, one core)."""
    spec = ResourceSpec(cores=1, memory_gb=4.0, time_minutes=240, job_name="read_test")
    return clamp_resources(spec, config)


def estimate_heterozygosity_resources(config: ClusterConfig) -> ResourceSpec:
    """Resources for the heterozygosity estimate (phase 12): pysam counts over
    ~50 Mb of single-copy stretches, split across processes (~20 min on one
    core at 30x single-copy depth)."""
    spec = ResourceSpec(cores=8, memory_gb=8.0, time_minutes=240, job_name="heterozygosity")
    return clamp_resources(spec, config)


def estimate_organelle_graph_resources(config: ClusterConfig) -> ResourceSpec:
    """Resources for the chrM master circle (phase 12): the reads on the
    chrM contigs mapped to the graph nodes, a small integer program."""
    spec = ResourceSpec(cores=8, memory_gb=16.0, time_minutes=120, job_name="organelle_graph")
    return clamp_resources(spec, config)


def estimate_depth_resources(
    reads_path: Path,
    assembly_path: Path,
    config: ClusterConfig,
    haplotypes: int = 0,
) -> ResourceSpec:
    """Estimate resources for read depth analysis (phase 2).

    *haplotypes*: haplotype groups the reads are also aligned to one by one
    (``read_depth.ensure_haplotype_alignment``); each pass adds about the
    time of the whole-assembly alignment, and none needs more memory.
    """
    asm_bp = estimate_fasta_bp(assembly_path)
    reads_bytes = _file_size_bytes(reads_path)

    # Memory: index + sort buffer (8 GB sort budget to reduce NFS spill)
    mem_gb = max(32.0, asm_bp * 8 / 1e9 + 8.0)
    # Time scales with reads file size (alignment dominates)
    time_min = _scale_time(60, reads_bytes, scale_bp=2_000_000_000) * (1 + max(0, haplotypes))

    spec = ResourceSpec(
        cores=min(32, config.max_threads),
        memory_gb=mem_gb,
        time_minutes=time_min,
        job_name="depth",
    )
    return clamp_resources(spec, config)


def estimate_hic_index_resources(
    bam_path: Path,
    genome_bp: int,
    config: ClusterConfig,
) -> ResourceSpec:
    """Estimate resources for one pass over a name-sorted Hi-C BAM into the
    contact index (``hic/contacts.py``): about 1 h per 25 GB of BAM (pysam,
    ~0.7 M records/s), memory for the fine cis arrays (two int32 classes of
    genome / 5 kb x 201 diagonals, plus a bincount of the same size)."""
    try:
        bam_gb = Path(bam_path).stat().st_size / 1e9
    except OSError:
        bam_gb = 10.0
    time_min = int(math.ceil(max(30.0, bam_gb * 2.4) * _TIME_SAFETY_FACTOR))
    cells = genome_bp / 5_000 * 201
    mem_gb = max(8.0, cells * 4 * 5 / 1e9 + 4.0)
    spec = ResourceSpec(cores=min(4, config.max_threads), memory_gb=mem_gb,
                        time_minutes=time_min, job_name="hic_index")
    return clamp_resources(spec, config)
