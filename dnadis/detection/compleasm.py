#!/usr/bin/env python3
"""Compleasm (BUSCO completeness) evaluation for dnadis.

Runs compleasm on classified FASTA subsets to provide reference-independent
gene completeness metrics based on BUSCO orthologs.
"""
from __future__ import annotations

import hashlib
import json
import os
import re
import shutil
import subprocess
import tempfile
import threading
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Callable, Dict, Iterable, List, Mapping, Optional, Tuple, Union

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
            return _with_run_settings(parse_compleasm_summary(summary_path),
                                      compleasm_exe, library_path, output_dir)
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

    env = _compleasm_env(compleasm_exe)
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
    return _with_run_settings(result, compleasm_exe, library_path, output_dir)


def _compleasm_env(compleasm_exe: Optional[str]) -> Optional[dict]:
    """With ``--compleasm-path``, PATH starting with its folder, so compleasm
    finds sibling tools (hmmsearch, miniprot) of the same conda environment."""
    if not compleasm_exe:
        return None
    env = os.environ.copy()
    env["PATH"] = str(Path(compleasm_exe).resolve().parent) + os.pathsep + env.get("PATH", "")
    return env


def _with_run_settings(result: Optional[CompleasmResult], compleasm_exe: Optional[str],
                       library_path: Optional[str],
                       output_dir: Path) -> Optional[CompleasmResult]:
    if result is not None:
        result.compleasm_exe = compleasm_exe
        result.library_path = _keep_selection_library(output_dir, result.lineage,
                                                      library_path)
    return result


# The lineage files compleasm analyze reads (it neither searches nor
# downloads), copied beside the run
SELECTION_LIBRARY = "selection_library"
# scores_cutoff last: its presence marks a complete copy
_SELECTION_LIBRARY_FILES = ("lengths_cutoff", "dataset.cfg", "scores_cutoff")


def _keep_selection_library(output_dir: Path, lineage: str,
                            library_path: Optional[str]) -> Optional[str]:
    """Absolute path of a library holding the lineage's cutoffs for
    ``compleasm analyze``, copied into *output_dir* from the run's library.

    Without ``--compleasm-library`` compleasm downloads to ``./mb_downloads``
    of its working directory, which with ``--cluster`` is the job's own
    folder: a selection in another job, or a rerun that reused the run
    without downloading, would not find it there.  ``None`` when neither
    the copy nor the library holds the cutoffs."""
    dst = output_dir / SELECTION_LIBRARY / lineage
    if not (dst / "scores_cutoff").is_file():
        src = Path(library_path or "mb_downloads") / lineage
        if not (src / "scores_cutoff").is_file():
            return None
        try:
            dst.mkdir(parents=True, exist_ok=True)
            for name in _SELECTION_LIBRARY_FILES:
                if (src / name).is_file():
                    shutil.copy2(src / name, dst / name)
        except OSError as e:
            logger.warning(f"Could not copy the {lineage} cutoffs to {dst}: {e}")
            return None
    return str(dst.parent.resolve())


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
    n_interspersed: int = 0,
) -> None:
    """Write a compleasm-format summary.txt for a derived subset.

    Shape matches compleasm's own output so it parses cleanly with
    :func:`parse_compleasm_summary` and so the same downstream report
    paths consume it without special casing.  A table split writes ``I``
    (interspaced) as zero because compleasm's ``full_table_busco_format.tsv``
    does not carry that status.
    """
    if n_total <= 0:
        pct = {"S": 0.0, "D": 0.0, "F": 0.0, "I": 0.0, "M": 0.0}
    else:
        pct = {
            "S": 100.0 * n_single / n_total,
            "D": 100.0 * n_duplicated / n_total,
            "F": 100.0 * n_fragmented / n_total,
            "I": 100.0 * n_interspersed / n_total,
            "M": 100.0 * n_missing / n_total,
        }
    summary_path.parent.mkdir(parents=True, exist_ok=True)
    summary_path.write_text(
        f"## lineage: {lineage}\n"
        f"S:{pct['S']:.2f}%, {n_single}\n"
        f"D:{pct['D']:.2f}%, {n_duplicated}\n"
        f"F:{pct['F']:.2f}%, {n_fragmented}\n"
        f"I:{pct['I']:.2f}%, {n_interspersed}\n"
        f"M:{pct['M']:.2f}%, {n_missing}\n"
        f"N:{n_total}\n"
    )


# Classes of chromosome-length contigs (at least --chr-like-minlen), the
# compleasm ``chrs`` subset; every other contig is ``non_chrs``.
CHROMOSOME_LENGTH_CLASSES = frozenset({"chrom_assigned", "chrom_unassigned"})


# ---------------------------------------------------------------------------
# Hits on a subset of contigs
# ---------------------------------------------------------------------------
#
# compleasm writes, per BUSCO, the hits it chose over the whole assembly: the
# best-scoring alignment and those close to it.  A subset's best copy can lose
# to a better-scoring copy elsewhere (a haplotig, a homeolog), so splitting
# the whole-assembly table by contig misses BUSCOs the subset carries.
# select_compleasm() instead runs compleasm's own selection again
# (``compleasm analyze``) on the miniprot alignments and hmmsearch results of
# each subset's contigs; nothing is aligned or searched again.  hmmsearch
# scores each translated alignment on its own, so the run's results
# restricted to a subset are what a search of the subset gives (compleasm
# takes a BUSCO's hits from the protein scoring best in the search).  What
# differs from a run on the subset's sequences alone: miniprot reports
# further alignments of a protein only within 95% of its best score
# (``--outs``), so a copy scoring below that against a copy in another subset
# was not aligned.

# Bump when the selection or its outputs change for the same inputs.
SELECTION_VERSION = 2
SELECTION_RECORD = "selection.inputs.json"
# Contigs with miniprot alignments, written beside the GFF on first use and
# kept by ``dnadis cleanup``, so a cached selection can be checked after the
# GFF is gone.
MINIPROT_CONTIGS = "miniprot_contigs.txt"
# compleasm analyze holds the subset's alignments in memory (~0.5 GB for a
# 0.5 GB GFF); at most this many run at once.
MAX_SELECT_WORKERS = 8
_SELECTED_GFF = "miniprot_selected.gff"


def _lineage_dir(full: CompleasmResult) -> Optional[Path]:
    if full is None or full.full_table_path is None:
        return None
    return full.full_table_path.parent


def miniprot_contigs(lineage_dir: Path) -> Optional[List[str]]:
    """Names of the contigs with miniprot alignments in a compleasm run
    (``None`` when neither the GFF nor the list written from it exists)."""
    listing = lineage_dir / MINIPROT_CONTIGS
    gff = lineage_dir / "miniprot_output.gff"
    if listing.exists() and (not gff.exists()
                             or listing.stat().st_mtime >= gff.stat().st_mtime):
        return listing.read_text().split()
    if not gff.exists():
        return None
    names = set()
    with gff.open() as fh:
        for line in fh:
            if line.startswith("##PAF"):
                contig = line.split("\t", 7)[6]
                if contig != "*":
                    names.add(contig)
    ordered = sorted(names)
    tmp = listing.with_suffix(".tmp")
    try:
        tmp.write_text("".join(f"{n}\n" for n in ordered))
        tmp.replace(listing)
    except OSError as e:
        logger.warning(f"Could not write {listing}: {e}")
    return ordered


def _split_gff(gff: Path, group_of: Callable[[str], Optional[str]],
               out_paths: Dict[str, Path]) -> Dict[str, int]:
    """Write each alignment of *gff* (a ``##PAF`` line and the lines up to
    the next one) to the file of its contig's group; returns the number of
    alignments per group."""
    counts = {g: 0 for g in out_paths}
    handles = {g: p.open("w") for g, p in out_paths.items()}
    try:
        for fh in handles.values():
            fh.write("##gff-version 3\n")
        current = None
        with gff.open() as src:
            for line in src:
                if line.startswith("##PAF"):
                    group = group_of(line.split("\t", 7)[6])
                    current = handles.get(group)
                    if current is not None:
                        counts[group] += 1
                elif line.startswith("##gff-version"):
                    continue
                if current is not None:
                    current.write(line)
    finally:
        for fh in handles.values():
            fh.close()
    return counts


def _contigs_digest(contigs: Iterable[str]) -> str:
    h = hashlib.sha1()
    for name in sorted(contigs):
        h.update(name.encode())
        h.update(b"\n")
    return h.hexdigest()


def _file_stamp(path: Optional[Path]) -> Optional[list]:
    try:
        st = path.stat()
    except (AttributeError, OSError):
        return None
    return [st.st_size, st.st_mtime_ns]


def _lineage_args(lineage: str) -> Tuple[str, Optional[str]]:
    """``(lineage, odb)`` for compleasm from a summary's ``<lineage>_odbNN``."""
    m = re.fullmatch(r"(.+)_(odb\d+)", lineage)
    return (m.group(1), m.group(2)) if m else (lineage, None)


def _write_empty_selection(out_dir: Path, full: CompleasmResult) -> None:
    """A selection of a subset without alignments: every BUSCO missing."""
    lineage_subdir = out_dir / full.lineage
    lineage_subdir.mkdir(parents=True, exist_ok=True)
    _write_derived_summary(out_dir / "summary.txt", full.lineage, 0, 0, 0, full.n_total,
                           full.n_total)
    (lineage_subdir / "full_table_busco_format.tsv").write_text(_FULL_TABLE_HEADER + "\n")


def _rewrite_selection_summary(out_dir: Path, full: CompleasmResult) -> bool:
    """compleasm counts N over the BUSCOs with an alignment in its input;
    a subset's summary is rewritten with the run's N, the rest missing."""
    got = parse_compleasm_summary(out_dir / "summary.txt")
    if got is None:
        return False
    found = got.n_single + got.n_duplicated + got.n_fragmented + got.n_interspersed
    _write_derived_summary(out_dir / "summary.txt", full.lineage, got.n_single,
                           got.n_duplicated, got.n_fragmented, max(0, full.n_total - found),
                           full.n_total, n_interspersed=got.n_interspersed)
    return True


def _split_hmmer(hmmer: Path, group_of: Callable[[str], Optional[str]],
                 out_dirs: Dict[str, Path]) -> None:
    """Write each group's rows of the run's hmmsearch results (targets are
    ``protein|contig:start-stop``) to a file of the same name in its folder
    of *out_dirs*, in the order of the run's file.  A group without rows in
    a file gets no file (compleasm reads the files present)."""
    for d in out_dirs.values():
        d.mkdir(parents=True, exist_ok=True)
    contig_group: Dict[str, Optional[str]] = {}
    for src in sorted(hmmer.iterdir()):
        comments: List[str] = []
        lines: Dict[str, List[str]] = {g: [] for g in out_dirs}
        with src.open() as fh:
            for line in fh:
                if line.startswith("#"):
                    comments.append(line)
                    continue
                target = line.split(None, 1)[0]
                contig = target.split("|", 1)[1].rsplit(":", 1)[0] if "|" in target else ""
                if contig not in contig_group:
                    contig_group[contig] = group_of(contig)
                group = contig_group[contig]
                if group in lines:
                    lines[group].append(line)
        for g, d in out_dirs.items():
            if lines[g]:
                (d / src.name).write_text("".join(comments + lines[g]))


def _selection_result(out_dir: Path, full: CompleasmResult) -> Optional[CompleasmResult]:
    result = parse_compleasm_summary(out_dir / "summary.txt")
    if result is not None:
        # the selection's own translations were removed: the run's hold every
        # alignment under the same names
        result.translated_protein_path = full.translated_protein_path
        result.compleasm_exe = full.compleasm_exe
        result.library_path = full.library_path
    return result


def _run_analyze(exe: str, env: Optional[dict], gff: Path, out_dir: Path,
                 full: CompleasmResult) -> bool:
    lineage, odb = _lineage_args(full.lineage)
    cmd = [exe, "analyze", "-g", str(gff), "-l", lineage, "-o", str(out_dir), "-t", "1"]
    if odb:
        cmd += ["--odb", odb]
    if full.library_path:
        cmd += ["-L", str(full.library_path)]
    err_path = out_dir / "compleasm.err"
    try:
        with err_path.open("w") as err_fh:
            ret = subprocess.run(cmd, stdout=subprocess.DEVNULL, stderr=err_fh, env=env,
                                 check=False)
    except OSError as e:
        logger.warning(f"compleasm analyze could not run: {e}")
        return False
    if ret.returncode != 0:
        try:
            tail = err_path.read_text().strip().splitlines()[-3:]
        except OSError:
            tail = []
        logger.warning(f"compleasm analyze failed (exit {ret.returncode}) in {out_dir}"
                       + (": " + " | ".join(tail) if tail else ""))
        return False
    return True


GroupOf = Union[Mapping[str, str], Callable[[str], Optional[str]]]


def _lookup(group_of: GroupOf) -> Callable[[str], Optional[str]]:
    return group_of.get if isinstance(group_of, Mapping) else group_of


def select_compleasm(
    full: CompleasmResult,
    group_of: GroupOf,
    out_dirs: Dict[str, Path],
    workers: int = 1,
) -> Dict[str, Optional[CompleasmResult]]:
    """compleasm results for groups of a run's contigs, each from the hits on
    its own contigs.

    *group_of* (a mapping, or a function) gives a contig name (as in the
    FASTA compleasm ran on) a key of *out_dirs*, or ``None`` for a contig in
    no group.  Each group's alignments and hmmsearch results go to
    ``compleasm analyze`` in its folder of *out_dirs*; a group without
    alignments has every BUSCO missing.  A selection is reused while ``selection.inputs.json`` records
    the same run and contigs.  A group comes back ``None`` when its selection
    cannot be made (the run's alignments or hmmsearch results removed, or
    compleasm failing); callers fall back to the run's table.
    """
    group_of = _lookup(group_of)
    results: Dict[str, Optional[CompleasmResult]] = {g: None for g in out_dirs}
    lineage_dir = _lineage_dir(full)
    if lineage_dir is None or not out_dirs:
        return results
    universe = miniprot_contigs(lineage_dir)
    if universe is None:
        return results
    members: Dict[str, List[str]] = {g: [] for g in out_dirs}
    for contig in universe:
        group = group_of(contig)
        if group in members:
            members[group].append(contig)

    run = {
        "summary": _file_stamp(full.summary_path),
        "full_table": _file_stamp(full.full_table_path),
        "lineage": full.lineage,
        "library": str(full.library_path) if full.library_path else None,
    }
    todo: Dict[str, dict] = {}
    for group, out_dir in out_dirs.items():
        inputs = {"version": SELECTION_VERSION, "run": run,
                  "contigs": _contigs_digest(members[group])}
        record = out_dir / SELECTION_RECORD
        try:
            cached = json.loads(record.read_text()) == inputs
        except (OSError, json.JSONDecodeError):
            cached = False
        if cached and file_exists_and_valid(out_dir / "summary.txt"):
            results[group] = _selection_result(out_dir, full)
            continue
        if out_dir.exists():
            shutil.rmtree(out_dir)
        if not members[group]:
            _write_empty_selection(out_dir, full)
            record.write_text(json.dumps(inputs, indent=1) + "\n")
            results[group] = _selection_result(out_dir, full)
            continue
        todo[group] = inputs
    if not todo:
        return results

    gff = lineage_dir / "miniprot_output.gff"
    hmmer = lineage_dir / "hmmer_output"
    if not (gff.exists() and hmmer.is_dir() and (lineage_dir / "hmmsearch.done").exists()):
        logger.warning(f"compleasm alignments of {lineage_dir} were removed "
                       "(dnadis cleanup): BUSCO hits of contig subsets cannot be chosen again")
        return results
    if full.compleasm_exe and not Path(full.compleasm_exe).is_file():
        logger.warning(f"compleasm not found at {full.compleasm_exe}")
        return results
    if not full.compleasm_exe and not have_exe("compleasm"):
        logger.warning("compleasm not found in PATH")
        return results

    # The hmmsearch results, one small file per BUSCO and group, are written
    # to local scratch (on a network file system, creating and removing them
    # took most of the time) and linked into each group's run folder.
    scratch = Path(tempfile.mkdtemp(prefix="dnadis_busco_selection_"))
    try:
        return _select_groups(full, group_of, out_dirs, todo, gff, hmmer, scratch,
                              results, workers)
    finally:
        shutil.rmtree(scratch, ignore_errors=True)


def _select_groups(full: CompleasmResult, group_of: Callable[[str], Optional[str]],
                   out_dirs: Dict[str, Path], todo: Dict[str, dict], gff: Path,
                   hmmer: Path, scratch: Path,
                   results: Dict[str, Optional[CompleasmResult]],
                   workers: int) -> Dict[str, Optional[CompleasmResult]]:
    exe = full.compleasm_exe or "compleasm"
    gff_paths = {}
    hmmer_dirs = {}
    for i, group in enumerate(todo):
        run_dir = out_dirs[group] / full.lineage
        run_dir.mkdir(parents=True)
        (run_dir / "hmmsearch.done").touch()
        gff_paths[group] = out_dirs[group] / _SELECTED_GFF
        hmmer_dirs[group] = scratch / str(i)
    try:
        counts = _split_gff(gff, group_of, gff_paths)
        _split_hmmer(hmmer, group_of, hmmer_dirs)
        for group in todo:
            (out_dirs[group] / full.lineage / "hmmer_output").symlink_to(hmmer_dirs[group])
    except (OSError, IndexError) as e:
        logger.warning(f"Could not split the compleasm results of {hmmer.parent}: {e}")
        for group in todo:
            shutil.rmtree(out_dirs[group], ignore_errors=True)
        return results
    env = _compleasm_env(full.compleasm_exe)

    def select(group: str) -> Optional[CompleasmResult]:
        out_dir = out_dirs[group]
        run_dir = out_dir / full.lineage
        try:
            if counts[group] == 0:
                ok = True
                shutil.rmtree(run_dir)
                _write_empty_selection(out_dir, full)
            else:
                ok = (_run_analyze(exe, env, gff_paths[group], out_dir, full)
                      and _rewrite_selection_summary(out_dir, full))
        finally:
            for name in ("hmmer_output", "hmmsearch.done", "translated_protein.fasta",
                         "gene_marker.fasta"):
                (run_dir / name).unlink(missing_ok=True)
            shutil.rmtree(hmmer_dirs[group], ignore_errors=True)
            gff_paths[group].unlink(missing_ok=True)
        if not ok:
            shutil.rmtree(out_dir, ignore_errors=True)
            return None
        (out_dir / SELECTION_RECORD).write_text(json.dumps(todo[group], indent=1) + "\n")
        return _selection_result(out_dir, full)

    n = max(1, min(workers, MAX_SELECT_WORKERS, len(todo)))
    with ThreadPoolExecutor(max_workers=n) as pool:
        for group, result in zip(todo, pool.map(select, todo)):
            results[group] = result
    return results


_FULL_TABLE_HEADER = (
    "# Busco id\tStatus\tSequence\tGene Start\tGene End\tStrand\tScore\tLength"
)


def derive_chrs_non_chrs_compleasm(
    full_result: CompleasmResult,
    classifications: Iterable[ContigClassification],
    chrs_out_dir: Path,
    non_chrs_out_dir: Path,
    workers: int = 1,
) -> Tuple[Optional[CompleasmResult], Optional[CompleasmResult]]:
    """Derive (compleasm_chrs, compleasm_non_chrs) from a full-assembly run.

    Chromosome-length contigs (chrom_assigned and chrom_unassigned, at least
    ``--chr-like-minlen``) → chrs; everything else (chromosome fragments,
    copies, unplaced contigs, organelles, …) → non_chrs.  Fragments stay out
    of chrs because a haplotype-level copy of a chromosome region can pass
    the fragment test (unique against the reference, short of chromosome
    length) while duplicating BUSCOs the chromosomes already carry, which
    would inflate the chromosomes' duplicated share.

    Each split's hits are chosen from its own contigs' alignments
    (:func:`select_compleasm`, in ``{out_dir}/``); where that cannot be done,
    the run's table is split by contig instead (:func:`_split_full_table`),
    which misses BUSCOs whose best copy lies in the other split.

    Returns ``(chrs_result, non_chrs_result)``.  Either can be ``None``
    if the full-table cannot be read.
    """
    return _derive_splits(full_result, chromosome_length_split(classifications),
                          chrs_out_dir, non_chrs_out_dir, workers)


def chromosome_length_split(classifications: Iterable[ContigClassification]) -> Dict[str, str]:
    """``chrs``/``non_chrs`` of each contig, by original and new name.

    Hits on contigs dnadis did not classify (compleasm ran on a FASTA whose
    contig didn't survive into the classification list) are skipped rather
    than misattributed."""
    split: Dict[str, str] = {}
    for clf in classifications:
        cat = "chrs" if clf.classification in CHROMOSOME_LENGTH_CLASSES else "non_chrs"
        split[clf.original_name] = cat
        split[clf.new_name] = cat
    return split


def run_compleasm_split(
    split: Mapping[str, str],
    chrs_out_dir: Path,
    non_chrs_out_dir: Path,
    **run_kwargs,
) -> Tuple[Optional[CompleasmResult], Optional[CompleasmResult], Optional[CompleasmResult]]:
    """:func:`run_compleasm`, then its ``chrs``/``non_chrs`` results by
    *split* (contig name → ``chrs``/``non_chrs``), in one job.  Returns
    ``(full, chrs, non_chrs)``; a failed split leaves ``chrs`` and
    ``non_chrs`` ``None``."""
    full = run_compleasm(**run_kwargs)
    if full is None:
        return None, None, None
    try:
        chrs, non_chrs = _derive_splits(full, split, chrs_out_dir, non_chrs_out_dir, workers=2)
    except Exception as e:  # annotation: keep the whole-assembly result
        logger.warning(f"Could not split the compleasm result: {e}")
        chrs = non_chrs = None
    return full, chrs, non_chrs


def _derive_splits(
    full_result: CompleasmResult,
    split_of: GroupOf,
    chrs_out_dir: Path,
    non_chrs_out_dir: Path,
    workers: int = 1,
) -> Tuple[Optional[CompleasmResult], Optional[CompleasmResult]]:
    if full_result is None or full_result.full_table_path is None:
        return None, None
    split_of = _lookup(split_of)
    out_dirs = {"chrs": chrs_out_dir, "non_chrs": non_chrs_out_dir}
    selected = select_compleasm(full_result, split_of, out_dirs, workers=workers)
    if all(selected.values()):
        return selected["chrs"], selected["non_chrs"]
    missing = [s for s, r in selected.items() if r is None]
    # callers warn (the result's from_run_table), also when this ran in a job
    logger.info(f"BUSCO hits of {' and '.join(missing)} taken from the whole-assembly "
                "table: BUSCOs whose best copy lies elsewhere count as missing there")
    table = _split_full_table(full_result, split_of, chrs_out_dir, non_chrs_out_dir,
                              only=missing)
    return selected["chrs"] or table[0], selected["non_chrs"] or table[1]


def _split_full_table(
    full_result: CompleasmResult,
    split_of: Callable[[str], Optional[str]],
    chrs_out_dir: Path,
    non_chrs_out_dir: Path,
    only: Iterable[str] = ("chrs", "non_chrs"),
) -> Tuple[Optional[CompleasmResult], Optional[CompleasmResult]]:
    """Split a full-table into ``chrs``/``non_chrs`` by ``split_of(contig)``
    (``None`` skips the hit) and write a compleasm-format result for each
    split in *only*.

    A BUSCO's rows in a split count as compleasm counts them: one
    non-Fragmented row ``Complete``, several ``Duplicated``, only Fragmented
    rows ``Fragmented``, none ``Missing``; the Status column is rewritten to
    match."""
    if full_result is None or full_result.full_table_path is None:
        return None, None
    if not file_exists_and_valid(full_result.full_table_path):
        return None, None

    rows: dict = {"chrs": defaultdict(list), "non_chrs": defaultdict(list)}
    with full_result.full_table_path.open() as fh:
        for line in fh:
            stripped = line.rstrip("\n")
            if not stripped or stripped.startswith("#"):
                continue
            cols = stripped.split("\t")
            if len(cols) < 3 or cols[1] == "Missing":
                continue
            split = split_of(cols[2])
            if split is None:
                continue
            rows[split][cols[0]].append(cols)

    def _build(split: str, out_dir: Path) -> Optional[CompleasmResult]:
        n_S = n_D = n_F = 0
        lines = []
        for bid, bid_rows in rows[split].items():
            n_complete = sum(1 for cols in bid_rows if cols[1] != "Fragmented")
            if n_complete == 0:
                n_F += 1
            elif n_complete == 1:
                n_S += 1
            else:
                n_D += 1
            for cols in bid_rows:
                if cols[1] != "Fragmented":
                    cols = [cols[0], "Complete" if n_complete == 1 else "Duplicated", *cols[2:]]
                lines.append("\t".join(cols))
        n_present = n_S + n_D + n_F
        n_missing = max(0, full_result.n_total - n_present)

        if out_dir.exists():
            shutil.rmtree(out_dir)   # a selection of an earlier run
        lineage_subdir = out_dir / full_result.lineage
        lineage_subdir.mkdir(parents=True, exist_ok=True)
        summary_path = out_dir / "summary.txt"
        _write_derived_summary(
            summary_path,
            lineage=full_result.lineage,
            n_single=n_S,
            n_duplicated=n_D,
            n_fragmented=n_F,
            n_missing=n_missing,
            n_total=full_result.n_total,
        )
        (lineage_subdir / "full_table_busco_format.tsv").write_text(
            "\n".join([_FULL_TABLE_HEADER, *lines]) + "\n")
        result = parse_compleasm_summary(summary_path)
        if result is not None:
            result.translated_protein_path = full_result.translated_protein_path
            result.from_run_table = True
        return result

    out = {"chrs": chrs_out_dir, "non_chrs": non_chrs_out_dir}
    return tuple(_build(s, out[s]) if s in only else None for s in ("chrs", "non_chrs"))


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
    workers: int = 1,
    split: Optional[Mapping[str, str]] = None,
) -> Tuple[Optional[CompleasmResult], Optional[CompleasmResult]]:
    """Split a whole-reference compleasm run into nuclear chromosomes
    (``chrs``, the counterpart of a query's chromosome contigs) and every
    other sequence (``non_chrs``: unplaced scaffolds, organelles), under
    ``ref_dir/compleasm_chrs`` and ``ref_dir/compleasm_non_chrs``, each
    from the hits on its own sequences.  *split* (sequence name →
    ``chrs``/``non_chrs``, :func:`reference_split`) is needed where the
    reference naming settings of the run are not loaded (a job)."""
    from dnadis.utils.reference_utils import is_nuclear_chromosome

    return _derive_splits(
        full_result,
        split if split is not None
        else (lambda contig: "chrs" if is_nuclear_chromosome(contig) else "non_chrs"),
        ref_dir / "compleasm_chrs",
        ref_dir / "compleasm_non_chrs",
        workers,
    )


def reference_split(names: Iterable[str]) -> Dict[str, str]:
    """``chrs`` for the nuclear chromosomes among the reference sequence
    *names*, ``non_chrs`` for the rest."""
    from dnadis.utils.reference_utils import is_nuclear_chromosome

    return {n: "chrs" if is_nuclear_chromosome(n) else "non_chrs" for n in names}


def run_reference_compleasm(split: Mapping[str, str], ref_dir: Path, **run_kwargs):
    """:func:`run_compleasm` on the reference, then its nuclear-chromosome
    and other results, in one job: ``(full, chrs, non_chrs)``."""
    full = run_compleasm(**run_kwargs)
    if full is None:
        return None, None, None
    try:
        chrs, non_chrs = derive_reference_compleasm(full, ref_dir, workers=2, split=split)
    except Exception as e:  # annotation: keep the whole-reference result
        logger.warning(f"Could not split the reference compleasm result: {e}")
        chrs = non_chrs = None
    return full, chrs, non_chrs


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
                got = self._future.result()
            except Exception as e:
                logger.warning(f"Reference compleasm failed: {e}")
                return
            if isinstance(got, tuple):  # run_reference_compleasm
                self._full, chrs, non_chrs = got
            else:
                self._full = got
                chrs = non_chrs = None
                if got is not None:
                    chrs, non_chrs = derive_reference_compleasm(got, self.ref_dir, workers=2)
            if self._full is None:
                return
            for r in (chrs, non_chrs):
                if r is not None and r.from_run_table:
                    logger.warning("Reference BUSCO hits of nuclear chromosomes and other "
                                   "sequences taken from the whole-reference table")
                    break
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

    # names read with the run's reference naming settings, which a job lacks
    split = reference_split(getattr(ref_ctx, "ref_ids_raw", None) or ())

    def start():
        return executor.submit(
            run_reference_compleasm,
            split,
            ref_dir,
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
