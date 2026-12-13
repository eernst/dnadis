#!/usr/bin/env python3
"""Compleasm (BUSCO completeness) evaluation for dnadis.

Runs compleasm on classified FASTA subsets to provide reference-independent
gene completeness metrics based on BUSCO orthologs.
"""
from __future__ import annotations

import json
import os
import re
import shutil
import subprocess
from pathlib import Path
from typing import Optional

import threading
from collections import defaultdict
from typing import Callable, Iterable, List, Tuple

from dnadis.models import CompleasmResult, ContigClassification
from dnadis.utils.io_utils import file_exists_and_valid, have_exe
from dnadis.utils.logging_config import get_logger

logger = get_logger("compleasm")


def parse_compleasm_summary(summary_path: Path) -> Optional[CompleasmResult]:
    """Parse a compleasm summary.txt file into a CompleasmResult.

    Expected format::

        ## lineage: eukaryota_odb12
        S:85.27%, 110
        D:6.98%, 9
        F:3.88%, 5
        I:0.78%, 1
        M:3.10%, 4
        N:129

    Args:
        summary_path: Path to compleasm summary.txt output.

    Returns:
        CompleasmResult or None if the file cannot be parsed.
    """
    if not file_exists_and_valid(summary_path):
        logger.warning(f"Compleasm summary not found: {summary_path}")
        return None

    text = summary_path.read_text()

    # Parse lineage
    lineage_match = re.search(r"## lineage:\s*(\S+)", text)
    lineage = lineage_match.group(1) if lineage_match else "unknown"

    lineage_subdir = summary_path.parent / lineage if lineage != "unknown" else None
    full_table_path: Optional[Path] = None
    translated_protein_path: Optional[Path] = None
    if lineage_subdir is not None:
        candidate_full = lineage_subdir / "full_table_busco_format.tsv"
        if candidate_full.exists():
            full_table_path = candidate_full
        candidate_prot = lineage_subdir / "translated_protein.fasta"
        if candidate_prot.exists():
            translated_protein_path = candidate_prot

    # Parse category lines: X:pct%, count
    categories = {}
    for code in ("S", "D", "F", "I", "M"):
        match = re.search(rf"{code}:([\d.]+)%,\s*(\d+)", text)
        if match:
            categories[code] = (float(match.group(1)), int(match.group(2)))
        else:
            categories[code] = (0.0, 0)

    # Parse N (total)
    n_match = re.search(r"N:(\d+)", text)
    n_total = int(n_match.group(1)) if n_match else 0

    return CompleasmResult(
        lineage=lineage,
        n_total=n_total,
        n_single=categories["S"][1],
        n_duplicated=categories["D"][1],
        n_fragmented=categories["F"][1],
        n_interspersed=categories["I"][1],
        n_missing=categories["M"][1],
        pct_single=categories["S"][0],
        pct_duplicated=categories["D"][0],
        pct_fragmented=categories["F"][0],
        pct_interspersed=categories["I"][0],
        pct_missing=categories["M"][0],
        summary_path=summary_path,
        full_table_path=full_table_path,
        translated_protein_path=translated_protein_path,
    )


def validate_compleasm_setup(
    lineage: str,
    library_path: Optional[str],
    compleasm_exe: Optional[str],
) -> Tuple[Optional[str], List[str]]:
    """Check compleasm prerequisites up front.

    Returns ``(fatal, warnings)`` where ``fatal`` is a single error message (or
    None) and ``warnings`` is a list of advisory lines.  The caller is expected
    to exit on ``fatal`` and log each warning.

    The important case: when no complete library is supplied, compleasm's
    ``Downloader`` runs a live BUSCO fetch on first use.  Its eager
    placement-file download (``download_placement``) crashes on current odb12
    data (``strain.split(".")`` sees >3 dot-fields), which aborts BUSCO deep in
    a per-assembly phase.  A library directory that already contains the
    lineage and a ``placement_files.done`` marker skips the download entirely.
    Surfacing this before the pipeline starts turns a late, cryptic crash into
    an actionable up-front message.
    """
    warnings: List[str] = []

    # Executable resolvable?
    if compleasm_exe:
        if not Path(compleasm_exe).is_file():
            return (
                f"--compleasm-path points to a missing file: {compleasm_exe}",
                warnings,
            )
    elif not have_exe("compleasm"):
        warnings.append(
            "compleasm not found in PATH and --compleasm-path not set; "
            "BUSCO evaluation will be skipped. Install compleasm or pass "
            "--compleasm-path."
        )
        return (None, warnings)

    remedy = (
        "Set --compleasm-library to a pre-downloaded library containing "
        f"'{lineage}_odb*' and a 'placement_files.done' marker to skip the "
        "download."
    )

    if not library_path:
        warnings.append(
            "No --compleasm-library set: compleasm will download BUSCO lineage "
            "and placement files to ./mb_downloads on first use. Current BUSCO "
            "odb12 data triggers a known crash in compleasm's placement-file "
            "downloader, which aborts BUSCO evaluation. " + remedy
        )
        return (None, warnings)

    lib = Path(library_path)
    if not lib.is_dir():
        return (
            f"--compleasm-library directory does not exist: {library_path}",
            warnings,
        )

    # Lineage present?  compleasm appends the odb version (e.g. liliopsida_odb12);
    # accept a name the user already qualified with _odb.
    if "_odb" in lineage:
        lineage_present = (lib / lineage).is_dir()
    else:
        lineage_present = any(lib.glob(f"{lineage}_odb*"))
    if not lineage_present:
        warnings.append(
            f"--compleasm-library {library_path} has no '{lineage}_odb*' "
            "lineage; compleasm will try to download it at runtime (may crash "
            "on current BUSCO data). " + remedy
        )

    # Placement marker present?  Its absence is what forces the crashing fetch.
    if not (lib / "placement_files.done").exists():
        warnings.append(
            f"--compleasm-library {library_path} is missing the "
            "'placement_files.done' marker; compleasm will attempt the "
            "placement-file download that crashes on current BUSCO odb12 data. "
            + remedy
        )

    return (None, warnings)


def run_compleasm(
    fasta: Path,
    output_dir: Path,
    lineage: str,
    threads: int,
    library_path: Optional[str] = None,
    compleasm_exe: Optional[str] = None,
    resource_spec=None,
) -> Optional[CompleasmResult]:
    """Run compleasm on a FASTA file and return parsed results.

    Args:
        fasta: Input FASTA file.
        output_dir: Output directory for compleasm.
        lineage: BUSCO lineage name (e.g., "eukaryota", "viridiplantae").
        threads: Number of threads.
        library_path: Path to pre-downloaded lineage files (optional).
        compleasm_exe: Path to compleasm executable (e.g., from a separate
            conda environment). If None, uses ``compleasm`` from PATH.
        resource_spec: ResourceSpec for SLURM submission (unused locally).

    Returns:
        CompleasmResult or None if compleasm is unavailable or fails.
    """
    exe = compleasm_exe or "compleasm"
    if compleasm_exe:
        if not Path(compleasm_exe).is_file():
            logger.warning(f"compleasm not found at {compleasm_exe}, skipping BUSCO evaluation")
            return None
    elif not have_exe("compleasm"):
        logger.warning("compleasm not found in PATH, skipping BUSCO evaluation")
        return None

    if not file_exists_and_valid(fasta):
        logger.info(f"Skipping compleasm: input FASTA empty or missing ({fasta.name})")
        return None

    summary_path = output_dir / "summary.txt"
    inputs = _compleasm_inputs(fasta, lineage, library_path)

    # Re-use cached result if available
    if file_exists_and_valid(summary_path):
        if _compleasm_cache_matches(output_dir, summary_path, fasta, inputs):
            logger.info(f"Reusing cached compleasm result: {summary_path}")
            _write_compleasm_inputs(output_dir, inputs)
            return parse_compleasm_summary(summary_path)
        # compleasm reuses intermediate files of an earlier run in its output folder
        logger.info(f"Cached compleasm result in {output_dir} is for another FASTA or "
                    "lineage: rerunning")
        shutil.rmtree(output_dir)

    output_dir.mkdir(parents=True, exist_ok=True)

    cmd = [
        exe, "run",
        "-a", str(fasta),
        "-o", str(output_dir),
        "-l", lineage,
        "-t", str(threads),
    ]
    if library_path:
        cmd.extend(["-L", library_path])

    logger.info(f"Running compleasm ({lineage}) on {fasta.name}")

    # When using --compleasm-path, prepend its parent directory to PATH so
    # compleasm can find sibling tools (hmmsearch, miniprot) from the same
    # conda environment.
    env = None
    if compleasm_exe:
        env = os.environ.copy()
        env["PATH"] = str(Path(compleasm_exe).resolve().parent) + os.pathsep + env.get("PATH", "")

    err_path = output_dir / "compleasm.err"
    try:
        with err_path.open("w") as err_fh:
            ret = subprocess.run(cmd, capture_output=False, stderr=err_fh, stdout=subprocess.DEVNULL, check=False, env=env)
        if ret.returncode != 0:
            logger.warning(f"compleasm failed (exit {ret.returncode}); see {err_path}")
            return None
    except Exception as e:
        logger.warning(f"compleasm error: {e}")
        return None

    result = parse_compleasm_summary(summary_path)
    if result is not None:
        _write_compleasm_inputs(output_dir, inputs)
    return result


COMPLEASM_INPUTS = "compleasm.inputs.json"


def _compleasm_inputs(fasta: Path, lineage: str, library_path: Optional[str]) -> dict:
    from dnadis.analysis.read_depth import assembly_fingerprint
    return {
        "fasta": str(Path(fasta).resolve()),
        "fasta_fingerprint": assembly_fingerprint(Path(fasta)),
        "lineage": lineage,
        "library": str(Path(library_path).resolve()) if library_path else None,
    }


def _compleasm_cache_matches(output_dir: Path, summary_path: Path, fasta: Path,
                             inputs: dict) -> bool:
    """Whether the compleasm result in *output_dir* is for these inputs.

    A result from before the inputs record counts when it is newer than the
    FASTA (one overwritten since is not).
    """
    record = output_dir / COMPLEASM_INPUTS
    if not record.exists():
        return summary_path.stat().st_mtime >= Path(fasta).stat().st_mtime
    try:
        recorded = json.loads(record.read_text())
    except (OSError, json.JSONDecodeError):
        return False
    return all(recorded.get(k) == inputs[k] for k in ("fasta_fingerprint", "lineage"))


def _write_compleasm_inputs(output_dir: Path, inputs: dict) -> None:
    try:
        (output_dir / COMPLEASM_INPUTS).write_text(json.dumps(inputs, indent=1) + "\n")
    except OSError as e:
        logger.warning(f"Could not write {output_dir / COMPLEASM_INPUTS}: {e}")


def _write_derived_summary(
    summary_path: Path,
    lineage: str,
    n_single: int,
    n_duplicated: int,
    n_fragmented: int,
    n_missing: int,
    n_total: int,
) -> None:
    """Write a compleasm-format summary.txt for a derived subset.

    Shape matches compleasm's own output so it parses cleanly with
    :func:`parse_compleasm_summary` and so the same downstream report
    paths consume it without special casing.  The ``I`` (interspaced)
    line is always emitted as zero because compleasm's
    ``full_table_busco_format.tsv`` does not propagate that status.
    """
    if n_total <= 0:
        pct = {"S": 0.0, "D": 0.0, "F": 0.0, "I": 0.0, "M": 0.0}
    else:
        pct = {
            "S": 100.0 * n_single / n_total,
            "D": 100.0 * n_duplicated / n_total,
            "F": 100.0 * n_fragmented / n_total,
            "I": 0.0,
            "M": 100.0 * n_missing / n_total,
        }
    summary_path.parent.mkdir(parents=True, exist_ok=True)
    summary_path.write_text(
        f"## lineage: {lineage}\n"
        f"S:{pct['S']:.2f}%, {n_single}\n"
        f"D:{pct['D']:.2f}%, {n_duplicated}\n"
        f"F:{pct['F']:.2f}%, {n_fragmented}\n"
        f"I:{pct['I']:.2f}%, 0\n"
        f"M:{pct['M']:.2f}%, {n_missing}\n"
        f"N:{n_total}\n"
    )


# Classes of chromosome-length contigs (at least --chr-like-minlen), the
# compleasm ``chrs`` subset; every other contig is ``non_chrs``.
CHROMOSOME_LENGTH_CLASSES = frozenset({"chrom_assigned", "chrom_unassigned"})


def derive_chrs_non_chrs_compleasm(
    full_result: CompleasmResult,
    classifications: Iterable[ContigClassification],
    chrs_out_dir: Path,
    non_chrs_out_dir: Path,
) -> Tuple[Optional[CompleasmResult], Optional[CompleasmResult]]:
    """Derive (compleasm_chrs, compleasm_non_chrs) from a full-assembly run.

    Splits ``full_result.full_table_path`` by joining each row's contig
    against ``classifications``: chromosome-length contigs (chrom_assigned and
    chrom_unassigned, at least ``--chr-like-minlen``) → chrs; everything else
    (chromosome fragments, copies, unplaced contigs, organelles, …) →
    non_chrs.  Fragments stay out of chrs because a haplotype-level copy of a
    chromosome region can pass the fragment test (unique against the
    reference, short of chromosome length) while duplicating BUSCOs the
    chromosomes already carry, which would inflate the chromosomes'
    duplicated share.  For each split, writes a compleasm-format
    ``summary.txt`` and a filtered ``full_table_busco_format.tsv`` under
    ``{out_dir}/{lineage}/`` so the user can browse the split directly.

    Status counts in derived summaries follow the same rule compleasm
    applies to the whole assembly, but on the per-split row subset:

    * 0 rows for this BUSCO in the split → ``Missing``
    * 1 non-Fragmented row → ``Complete``
    * ≥ 2 non-Fragmented rows → ``Duplicated``
    * only Fragmented rows → ``Fragmented``

    Returns ``(chrs_result, non_chrs_result)``.  Either can be ``None``
    if the full-table cannot be read.
    """
    contig_to_split: dict = {}
    for clf in classifications:
        cat = "chrs" if clf.classification in CHROMOSOME_LENGTH_CLASSES else "non_chrs"
        contig_to_split[clf.original_name] = cat
        contig_to_split[clf.new_name] = cat
    # Hits on contigs dnadis did not classify (compleasm ran on a FASTA whose
    # contig didn't survive into the classification list) are skipped rather
    # than misattributed.
    return _split_full_table(full_result, contig_to_split.get, chrs_out_dir, non_chrs_out_dir)


def _split_full_table(
    full_result: CompleasmResult,
    split_of: Callable[[str], Optional[str]],
    chrs_out_dir: Path,
    non_chrs_out_dir: Path,
) -> Tuple[Optional[CompleasmResult], Optional[CompleasmResult]]:
    """Split a full-table into ``chrs``/``non_chrs`` by ``split_of(contig)``
    (``None`` skips the hit) and write a compleasm-format result for each."""
    if full_result is None or full_result.full_table_path is None:
        return None, None
    if not file_exists_and_valid(full_result.full_table_path):
        return None, None

    per_split_status: dict = {"chrs": defaultdict(list), "non_chrs": defaultdict(list)}
    raw_lines: dict = {"chrs": [], "non_chrs": []}

    header = (
        "# Busco id\tStatus\tSequence\tGene Start\tGene End\tStrand\tScore\tLength"
    )

    with full_result.full_table_path.open() as fh:
        for line in fh:
            stripped = line.rstrip("\n")
            if not stripped or stripped.startswith("#"):
                continue
            cols = stripped.split("\t")
            if len(cols) < 2:
                continue
            bid, status = cols[0], cols[1]
            if status == "Missing":
                continue
            contig = cols[2] if len(cols) >= 3 else ""
            split = split_of(contig)
            if split is None:
                continue
            per_split_status[split][bid].append(status)
            raw_lines[split].append(stripped)

    def _build(split: str, out_dir: Path) -> Optional[CompleasmResult]:
        bid_to_statuses = per_split_status[split]
        n_S = n_D = n_F = 0
        for statuses in bid_to_statuses.values():
            non_frag = [s for s in statuses if s != "Fragmented"]
            if not non_frag:
                n_F += 1
            elif len(non_frag) == 1:
                n_S += 1
            else:
                n_D += 1
        n_present = n_S + n_D + n_F
        n_missing = max(0, full_result.n_total - n_present)

        out_dir.mkdir(parents=True, exist_ok=True)
        lineage_subdir = out_dir / full_result.lineage
        lineage_subdir.mkdir(parents=True, exist_ok=True)
        summary_path = out_dir / "summary.txt"
        ft_path = lineage_subdir / "full_table_busco_format.tsv"

        _write_derived_summary(
            summary_path,
            lineage=full_result.lineage,
            n_single=n_S,
            n_duplicated=n_D,
            n_fragmented=n_F,
            n_missing=n_missing,
            n_total=full_result.n_total,
        )
        with ft_path.open("w") as out_fh:
            out_fh.write(header + "\n")
            for line in raw_lines[split]:
                out_fh.write(line + "\n")
        return parse_compleasm_summary(summary_path)

    return _build("chrs", chrs_out_dir), _build("non_chrs", non_chrs_out_dir)


# ---------------------------------------------------------------------------
# Reference baseline
# ---------------------------------------------------------------------------

REFERENCE_COMPLEASM_COLUMNS = [
    "reference",
    "compleasm_lineage",
    "compleasm_chrs_N", "compleasm_chrs_S", "compleasm_chrs_D",
    "compleasm_chrs_F", "compleasm_chrs_I", "compleasm_chrs_M",
    "compleasm_non_chrs_N", "compleasm_non_chrs_S", "compleasm_non_chrs_D",
    "compleasm_non_chrs_F", "compleasm_non_chrs_I", "compleasm_non_chrs_M",
]


def derive_reference_compleasm(
    full_result: CompleasmResult,
    ref_dir: Path,
) -> Tuple[Optional[CompleasmResult], Optional[CompleasmResult]]:
    """Split a whole-reference compleasm run into nuclear chromosomes
    (``chrs``, the counterpart of a query's chromosome contigs) and every
    other sequence (``non_chrs``: unplaced scaffolds, organelles), under
    ``ref_dir/compleasm_chrs`` and ``ref_dir/compleasm_non_chrs``."""
    from dnadis.utils.reference_utils import is_nuclear_chromosome

    return _split_full_table(
        full_result,
        lambda contig: "chrs" if is_nuclear_chromosome(contig) else "non_chrs",
        ref_dir / "compleasm_chrs",
        ref_dir / "compleasm_non_chrs",
    )


def write_reference_compleasm_tsv(
    path: Path,
    reference_name: str,
    chrs: Optional[CompleasmResult],
    non_chrs: Optional[CompleasmResult],
) -> None:
    """One-row TSV with the reference's BUSCO completeness, in the
    ``compleasm_*`` columns of ``comparison_summary.tsv``."""
    lineage = chrs.lineage if chrs else (non_chrs.lineage if non_chrs else "")
    row = [
        reference_name,
        lineage,
        *(chrs.tsv_fields() if chrs else [""] * 6),
        *(non_chrs.tsv_fields() if non_chrs else [""] * 6),
    ]
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        "\t".join(REFERENCE_COMPLEASM_COLUMNS) + "\n" + "\t".join(row) + "\n"
    )


class ReferenceCompleasm:
    """The reference's compleasm run, shared by every assembly's report and
    the species tree.

    ``start`` submits the whole-reference job and returns its future.  With
    ``eager`` (``--cluster``) the job is submitted at once and runs beside
    the assemblies; otherwise (the local executor runs jobs on submission)
    it runs when first needed, after the first assembly's own compleasm.
    :meth:`tsv` waits for it once (thread-safe: assemblies render their
    reports concurrently in ``--cluster`` mode), splits it into nuclear
    chromosomes and the rest and writes ``reference.compleasm_summary.tsv``.
    A failed job leaves the reports without a reference row.
    """

    def __init__(self, start: Callable[[], object], ref_dir: Path,
                 reference_name: str, eager: bool = False):
        self._start = start
        self.ref_dir = ref_dir
        self.reference_name = reference_name
        self._lock = threading.Lock()
        self._future = start() if eager else None
        self._done = False
        self._full: Optional[CompleasmResult] = None
        self._tsv: Optional[Path] = None

    def result(self) -> Optional[CompleasmResult]:
        """The whole-reference result (``None`` when the job failed), so the
        object stands in for the job's future."""
        self._resolve()
        return self._full

    def tsv(self) -> Optional[Path]:
        """Path of ``reference.compleasm_summary.tsv`` (``None`` without a result)."""
        self._resolve()
        return self._tsv

    def _resolve(self) -> None:
        with self._lock:
            if self._done:
                return
            self._done = True
            try:
                if self._future is None:
                    self._future = self._start()
                self._full = self._future.result()
            except Exception as e:
                logger.warning(f"Reference compleasm failed: {e}")
                return
            if self._full is None:
                return
            chrs, non_chrs = derive_reference_compleasm(self._full, self.ref_dir)
            if chrs is None and non_chrs is None:
                return
            path = self.ref_dir / "reference.compleasm_summary.tsv"
            write_reference_compleasm_tsv(path, self.reference_name, chrs, non_chrs)
            if chrs:
                logger.done(f"Compleasm reference chromosomes: {chrs.summary_line()}")
            self._tsv = path


def submit_reference_compleasm(args, ref_ctx, output_dir: Path, executor, cluster_config):
    """Compleasm on the whole reference, with the queries' lineage, library
    and executable, into ``{output_dir}/reference/compleasm`` (reused by
    reruns).  Returns a :class:`ReferenceCompleasm` (submitted at once with
    ``--cluster``), or ``None`` when compleasm is off."""
    if not args.compleasm_lineage or args.skip_compleasm:
        return None
    ref_dir = output_dir / "reference"
    use_cluster = bool(cluster_config and cluster_config.enabled)
    spec = None
    threads = args.threads
    if use_cluster:
        from dnadis.utils.resource_estimation import estimate_compleasm_resources
        spec = estimate_compleasm_resources(ref_ctx.ref, cluster_config)
        threads = spec.cores

    def start():
        return executor.submit(
            run_compleasm,
            fasta=ref_ctx.ref,
            output_dir=ref_dir / "compleasm",
            lineage=args.compleasm_lineage,
            threads=threads,
            library_path=args.compleasm_library,
            compleasm_exe=args.compleasm_path,
            resource_spec=spec,
        )

    return ReferenceCompleasm(
        start, ref_dir, args.reference_name or Path(args.ref).stem, eager=use_cluster,
    )
