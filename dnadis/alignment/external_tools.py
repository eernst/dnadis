#!/usr/bin/env python3
"""
External alignment tool runners for dnadis.

Contains functions to run minimap2, mm2plus, gffread, and miniprot.
"""
from __future__ import annotations

import math
import re
import shlex
import subprocess
from pathlib import Path
from typing import List, Optional

from dnadis.utils.io_utils import (
    file_exists_and_valid, have_exe, output_is_current, run_to_gzip,
)
from dnadis.utils.logging_config import get_logger
from dnadis.utils.resource_estimation import (
    available_memory_gb, estimate_fasta_bp, minimap2_batch_bp, minimap2_memory_gb,
)

logger = get_logger("external_tools")


# Pattern to detect dangerous shell metacharacters that could enable command injection
_DANGEROUS_SHELL_CHARS = re.compile(r'[;&|`$(){}[\]<>!\\\'\"#]')


def validate_extra_args(args_str: str, arg_name: str = "extra_args") -> str:
    """Validate extra command-line arguments for shell safety.

    Checks for dangerous shell metacharacters that could enable command injection.
    This is a defense-in-depth measure since shlex.split() is used, but provides
    an additional layer of protection and clearer error messages.

    Args:
        args_str: The argument string to validate
        arg_name: Name of the argument for error messages

    Returns:
        The validated and stripped argument string

    Raises:
        ValueError: If dangerous shell metacharacters are detected
    """
    if not args_str:
        return ""
    args_str = args_str.strip()
    if _DANGEROUS_SHELL_CHARS.search(args_str):
        raise ValueError(f"Invalid characters in {arg_name}: shell metacharacters not allowed")
    return args_str


# IQ-TREE model strings (-m): names joined by "+", with parameters and
# mixtures in braces, e.g. LG+F+G4{0.7}, MIX{JTT,WAG}+G4, GTR{1,2,1,1,2}+FO.
# The command is run without a shell, so braces are safe here.
_IQTREE_MODEL_RE = re.compile(r"[A-Za-z0-9+_.,:{}*/\-]+")


def validate_iqtree_model(model: str) -> str:
    """Check an IQ-TREE substitution model string (``-m``).

    Raises:
        ValueError: if *model* is empty or holds characters outside IQ-TREE's
            model syntax (whitespace, shell metacharacters).
    """
    model = model.strip()
    if not _IQTREE_MODEL_RE.fullmatch(model):
        raise ValueError(
            f"Invalid IQ-TREE model {model!r}: use model syntax such as "
            "JTT+F+I+R5 or LG+G4{0.7} (letters, digits and + . , : { } * / _ -)"
        )
    return model


# ----------------------------
# Minimap2/mm2plus detection and helpers
# ----------------------------
# mm2plus is a drop-in replacement for minimap2 with additional features.
# We prefer mm2plus if available, otherwise fall back to minimap2.
_MINIMAP2_EXE: Optional[str] = None


def get_minimap2_exe() -> Optional[str]:
    """Detect and cache the minimap2/mm2plus executable.

    Prefers mm2plus if available, falls back to minimap2.
    Returns None if neither is found.
    """
    global _MINIMAP2_EXE
    if _MINIMAP2_EXE is None:
        if have_exe("mm2plus"):
            _MINIMAP2_EXE = "mm2plus"
        elif have_exe("minimap2"):
            _MINIMAP2_EXE = "minimap2"
        else:
            _MINIMAP2_EXE = ""  # Mark as checked but not found
    return _MINIMAP2_EXE if _MINIMAP2_EXE else None


def run_minimap2(
    ref: Path,
    qry: Path,
    paf_out: Path,
    threads: int,
    preset: Optional[str] = None,
    extra_args: Optional[List[str]] = None,
    gzip_output: bool = False,
    err_path: Optional[Path] = None,
) -> bool:
    """Run minimap2/mm2plus alignment.

    Uses mm2plus if available, otherwise minimap2. Both are functionally
    equivalent for our use cases.

    Args:
        ref: Reference FASTA path
        qry: Query FASTA path
        paf_out: Output PAF path (will be gzipped if gzip_output=True)
        threads: Number of threads
        preset: Minimap2 preset (e.g., "asm5", "asm20")
        extra_args: Additional command-line arguments
        gzip_output: If True, compress output with gzip
        err_path: Path for stderr output (optional)

    Returns:
        True if alignment succeeded, False otherwise
    """
    # Check if output already exists and is valid
    if file_exists_and_valid(paf_out):
        logger.info(f"PAF exists, reusing: {paf_out}")
        return True

    mapper = get_minimap2_exe()
    if not mapper:
        logger.warning("Neither mm2plus nor minimap2 found in PATH")
        return False

    # Build command
    cmd = [mapper, "-t", str(threads)]
    if preset:
        cmd += ["-x", preset]
    if extra_args:
        cmd.extend(extra_args)

    if gzip_output:
        # Output to stdout for gzip compression
        cmd += [str(ref), str(qry)]
    else:
        # Output directly to file
        cmd += ["-o", str(paf_out), str(ref), str(qry)]

    logger.info(f"Running {mapper} -> {paf_out}")

    if err_path:
        err_path.parent.mkdir(parents=True, exist_ok=True)

    try:
        if gzip_output:
            run_to_gzip(cmd, paf_out, err_path or Path("/dev/null"))
        else:
            if err_path:
                with err_path.open("wb") as err_fh:
                    ret = subprocess.run(cmd, stderr=err_fh, check=False)
            else:
                ret = subprocess.run(cmd, stderr=subprocess.DEVNULL, check=False)
            if ret.returncode != 0:
                logger.warning(f"{mapper} failed with return code {ret.returncode}")
                return False
    except Exception as e:
        logger.warning(f"{mapper} failed: {e}")
        return False

    return True


def query_batch_option(ref: Path, qry: Path) -> List[str]:
    """minimap2 ``-K`` that puts as much of *qry* in one mini-batch as fits.

    minimap2 spreads a mini-batch across threads one query sequence at a
    time, and chaining a sequence is single-threaded, so the default batch
    (-K 500M) of a chromosome-level query holds only a few chromosomes and
    leaves most threads idle.  The whole query in one batch keeps every
    thread busy, at the cost of chaining memory for every chromosome at once
    (:func:`~dnadis.utils.resource_estimation.minimap2_batch_bp`).

    -K does not change the alignments or their order (minimap2 writes each
    batch in input order), so it stays out of
    :func:`synteny_minimap2_options` and the options record, like ``-t``.
    """
    ref_bp = estimate_fasta_bp(ref)
    qry_bp = estimate_fasta_bp(qry)
    memory_gb = available_memory_gb()
    batch_bp = minimap2_batch_bp(ref_bp, qry_bp, memory_gb)
    need_gb = minimap2_memory_gb(ref_bp, batch_bp, qry_bp)
    if memory_gb is not None and need_gb > memory_gb:
        logger.warning(
            f"minimap2 alignment of {qry} to {ref} may need "
            f"~{need_gb:.0f} GB, more than the "
            f"{memory_gb:.0f} GB available"
        )
    elif batch_bp < qry_bp:
        logger.info(
            f"minimap2 mini-batch {batch_bp / 1e9:.1f} Gb of a ~{qry_bp / 1e9:.1f} Gb "
            f"query, to fit {memory_gb:.0f} GB of memory"
        )
    return ["-K", f"{math.ceil(batch_bp / 1e6)}M"]


def synteny_minimap2_options(
    preset: Optional[str],
    k: Optional[int],
    w: Optional[int],
    permissive: bool = False,
) -> List[str]:
    """minimap2 options for :func:`run_minimap2_synteny`, without threads,
    batch size or paths.

    These options decide the alignments, so a cached PAF is reused only when
    it was made with the same list (see :func:`synteny_paf_is_current`).
    """
    if permissive:
        opts = [
            "-c",  # Generate CIGAR
            "-f1",  # Seed only from minimizers occurring once in the reference (mid_occ=1)
            "-B2",  # Mismatch penalty (low for nearly identical sequences)
            "-O1,24",  # Gap open penalty (low extension, high open)
            "-s", "10",  # Minimal chaining score
            "--max-chain-skip=300",  # Allow skipping many seeds (chain through repeats)
            "-z", "10000,1000",  # High Z-drop (tolerate long gaps in chain)
            "-r", "50000",  # Large bandwidth (50kb - tolerate structural variations)
            # No long-join: joining the chains on either side of a short insert
            # of another chromosome turns the insert's own chain secondary, and
            # it is not restored when z-drop splits the joined chain.
            "--no-long-join",
        ]
    else:
        # Conservative chaining (legacy, not used in dnadis)
        opts = [
            "-c",
            "-f1",
            "-B2",
            "-O1,24",
            "-s", "10",
            "--max-chain-skip=80",
            "-z", "2000,200",
        ]
    if preset:
        opts += ["-x", preset]
    if k is not None:
        opts += ["-k", str(k)]
    if w is not None:
        opts += ["-w", str(w)]
    return opts


def synteny_options_record(output: Path) -> Path:
    """Sidecar file holding the minimap2 options *output* was made with.

    *output* is a synteny PAF, or a pairwise macro_blocks TSV derived from one.
    """
    return Path(f"{output}.args")


def synteny_options_match(output: Path, options: List[str]) -> bool:
    """True if *output*'s options record exists and equals *options*."""
    record = synteny_options_record(output)
    try:
        return record.read_text().split() == options
    except OSError:
        return False


def synteny_paf_is_current(
    paf_gz: Path, ref: Path, qry: Path, options: List[str],
) -> bool:
    """True if *paf_gz* is newer than both inputs and was made with *options*.

    A PAF without an options record predates the record and is realigned.
    """
    return output_is_current(paf_gz, ref, qry) and synteny_options_match(paf_gz, options)


def run_minimap2_synteny(
    ref: Path,
    qry: Path,
    paf_gz_out: Path,
    threads: int,
    preset: Optional[str],
    k: Optional[int],
    w: Optional[int],
    err_path: Path,
    permissive: bool = False,
) -> None:
    """Run minimap2/mm2plus for whole-genome synteny alignment (nucleotide mode).

    This function is used exclusively for --synteny-mode nucleotide, which performs
    chromosome-scale structural composition analysis via whole-genome nucleotide
    alignment. The permissive chaining parameters create megabase-scale synteny
    blocks suitable for chromosome classification and architecture visualization.

    Args:
        ref: Reference genome FASTA
        qry: Query assembly FASTA
        paf_gz_out: Output PAF file (will be gzipped)
        threads: Number of threads for minimap2
        preset: Minimap2 preset (e.g., asm20 for cross-species, asm5 for same-species)
        k: K-mer size override (optional)
        w: Minimizer window size override (optional)
        err_path: Path for stderr output
        permissive: If True, use permissive chaining (default for nucleotide mode).
            If False, use conservative parameters (legacy, not used in dnadis).

    Permissive mode (default for nucleotide mode):
        Parameters: -c -f1 -B2 -O1,24 -s 10 --max-chain-skip=300 -z 10000,1000 -r 50000
        --no-long-join
        - -f1 sets the minimizer occurrence cutoff to 1: only minimizers that
          occur once in the reference seed alignments (an explicit count is not
          raised to the preset's -U lower bound)
        - Chains through repetitive regions and small gaps (kb-scale)
        - --no-long-join keeps chains on either side of a short insert of
          another chromosome apart, so the insert's own alignment stays primary
        - Creates continuous megabase-scale blocks for chromosome architecture analysis
        - Suitable for both within-species and cross-species comparisons
        - Balanced by downstream filtering (identity, length, gate thresholds)

    Conservative mode (legacy, not used):
        Parameters: -c -f1 -B2 -O1,24 -s 10 --max-chain-skip=80 -z 2000,200
        - Fragments alignments at ambiguous repeats
        - Preserves fine-scale structural variant details
        - Not suitable for chromosome classification (too fragmented)

    The query is read in one mini-batch when memory allows
    (:func:`query_batch_option`), so chromosomes are chained on all threads
    at once.

    Output:
        Gzipped PAF file with whole-genome alignment records, and
        ``<paf_gz_out>.args`` with the options used. A cached PAF is reused only
        when it is newer than both inputs and its options match.

    Raises:
        RuntimeError: If neither mm2plus nor minimap2 is available
    """
    options = synteny_minimap2_options(preset, k, w, permissive=permissive)
    if synteny_paf_is_current(paf_gz_out, ref, qry, options):
        logger.info(f"PAF.gz exists, reusing: {paf_gz_out}")
        return

    mapper = get_minimap2_exe()
    if not mapper:
        raise RuntimeError("Neither mm2plus nor minimap2 found in PATH")

    cmd = [
        mapper, *options, "-t", str(threads), *query_batch_option(ref, qry),
        str(ref), str(qry),
    ]

    mode = "permissive" if permissive else "conservative"
    logger.info(f"Running {mapper} ({mode} mode) -> {paf_gz_out} (stderr: {err_path})")
    run_to_gzip(cmd, paf_gz_out, err_path)
    synteny_options_record(paf_gz_out).write_text(" ".join(options) + "\n")


def run_gffread_extract_proteins(
    gffread_exe: str,
    ref_fasta: Path,
    ref_gff3: Path,
    proteins_faa: Path,
    err_path: Path,
) -> None:
    """
    Use gffread to extract protein sequences from reference genome + GFF3.
      gffread -g ref.fa -y proteins.fa ref.gff3
    """
    if file_exists_and_valid(proteins_faa):
        logger.info(f"Proteins FASTA exists, reusing: {proteins_faa}")
        return

    if not have_exe(gffread_exe):
        raise RuntimeError(f"gffread executable not found/usable: {gffread_exe}")

    cmd = [gffread_exe, "-g", str(ref_fasta), "-y", str(proteins_faa), str(ref_gff3)]
    logger.info(f"Extracting proteins with gffread (stderr: {err_path}): " + " ".join(cmd))

    err_path.parent.mkdir(parents=True, exist_ok=True)
    with err_path.open("wb") as err_fh:
        ret = subprocess.call(cmd, stdout=subprocess.DEVNULL, stderr=err_fh)

    if ret != 0:
        raise RuntimeError(f"gffread failed with return code {ret} (see {err_path})")

    if not proteins_faa.exists() or proteins_faa.stat().st_size == 0:
        raise RuntimeError(f"gffread produced empty proteins FASTA: {proteins_faa}")


def run_miniprot(
    miniprot_exe: str,
    query_fasta: Path,
    proteins_faa: Path,
    paf_gz_out: Path,
    threads: int,
    extra_args: str,
    err_path: Path,
) -> None:
    """
    Align proteins to query genome with miniprot.
    Typical usage:
      miniprot -t N <target_genome.fa> <query_proteins.faa> > out.paf
    Here target = query genome, query = reference proteins.
    Output is gzipped PAF.
    """
    if output_is_current(paf_gz_out, query_fasta, proteins_faa):
        logger.info(f"miniprot PAF.gz exists, reusing: {paf_gz_out}")
        return

    if not have_exe(miniprot_exe):
        raise RuntimeError(f"miniprot executable not found/usable: {miniprot_exe}")

    cmd = [miniprot_exe, "-t", str(threads)]
    if extra_args:
        # Validate for shell safety and use shlex.split for proper argument parsing
        validated = validate_extra_args(extra_args, "--miniprot-args")
        cmd += shlex.split(validated)
    cmd += [str(query_fasta), str(proteins_faa)]

    logger.info(f"Running miniprot -> {paf_gz_out} (stderr: {err_path}): " + " ".join(cmd))
    run_to_gzip(cmd, paf_gz_out, err_path)


def run_cdhit_est(
    input_fasta: Path,
    output_prefix: Path,
    identity: float = 0.95,
    threads: int = 1,
    err_path: Optional[Path] = None,
) -> bool:
    """Run cd-hit-est to cluster nucleotide sequences.

    Args:
        input_fasta: Input FASTA file with sequences to cluster
        output_prefix: Output prefix (creates prefix and prefix.clstr)
        identity: Sequence identity threshold (0.0-1.0) [0.95]
        threads: Number of threads
        err_path: Path for stderr output

    Returns:
        True if successful, False if cd-hit-est not available
    """
    if not have_exe("cd-hit-est"):
        return False

    if file_exists_and_valid(output_prefix):
        logger.info(f"cd-hit-est output exists, reusing: {output_prefix}")
        return True

    # Choose word size based on identity threshold (cd-hit-est requirement)
    if identity >= 0.90:
        word_size = 8
    elif identity >= 0.88:
        word_size = 7
    elif identity >= 0.85:
        word_size = 6
    elif identity >= 0.80:
        word_size = 5
    else:
        word_size = 4

    cmd = [
        "cd-hit-est",
        "-i", str(input_fasta),
        "-o", str(output_prefix),
        "-c", str(identity),
        "-n", str(word_size),
        "-T", str(threads),
        "-M", "0",  # Unlimited memory
        "-d", "0",  # Full sequence name in output
    ]

    logger.info(f"Running cd-hit-est (identity={identity}) -> {output_prefix}")

    if err_path:
        err_path.parent.mkdir(parents=True, exist_ok=True)

    try:
        if err_path:
            with err_path.open("wb") as err_fh:
                ret = subprocess.run(cmd, stderr=err_fh, stdout=subprocess.DEVNULL, check=False)
        else:
            ret = subprocess.run(cmd, stderr=subprocess.DEVNULL, stdout=subprocess.DEVNULL, check=False)
        if ret.returncode != 0:
            logger.warning(f"cd-hit-est failed with return code {ret.returncode}")
            return False
    except Exception as e:
        logger.warning(f"cd-hit-est failed: {e}")
        return False

    return True


def run_mafft(
    input_fasta: Path,
    output_fasta: Path,
    threads: int = 1,
    err_path: Optional[Path] = None,
    algorithm: str = "auto",
    quiet: bool = False,
) -> bool:
    """Run MAFFT multiple sequence alignment.

    Args:
        input_fasta: Input FASTA with sequences to align
        output_fasta: Output aligned FASTA
        threads: Number of threads
        err_path: Path for stderr output
        algorithm: "auto" (default, --auto) or "linsi" (--localpair --maxiterate 1000)
        quiet: If True, demote the per-invocation start/reuse logs to DEBUG.
            Useful when running thousands of per-gene alignments where the
            per-call line would drown out other output.

    Returns:
        True if successful, False if MAFFT not available
    """
    if not have_exe("mafft"):
        return False

    if output_is_current(output_fasta, input_fasta):
        (logger.debug if quiet else logger.info)(f"MAFFT output exists, reusing: {output_fasta}")
        return True

    if algorithm == "linsi":
        algo_args = ["--localpair", "--maxiterate", "1000"]
    elif algorithm == "auto":
        algo_args = ["--auto"]
    else:
        raise ValueError(f"Unknown MAFFT algorithm: {algorithm!r}")

    cmd = [
        "mafft",
        *algo_args,
        "--thread", str(threads),
        str(input_fasta),
    ]

    (logger.debug if quiet else logger.info)(f"Running MAFFT -> {output_fasta}")

    if err_path:
        err_path.parent.mkdir(parents=True, exist_ok=True)

    try:
        if err_path:
            with output_fasta.open("w") as out_fh, err_path.open("wb") as err_fh:
                ret = subprocess.run(cmd, stdout=out_fh, stderr=err_fh, check=False)
        else:
            with output_fasta.open("w") as out_fh:
                ret = subprocess.run(cmd, stdout=out_fh, stderr=subprocess.DEVNULL, check=False)
        if ret.returncode != 0:
            logger.warning(f"MAFFT failed with return code {ret.returncode}")
            return False
    except Exception as e:
        logger.warning(f"MAFFT failed: {e}")
        return False

    return True


def run_trimal(
    input_msa: Path,
    output_msa: Path,
    mode: str = "gappyout",
    err_path: Optional[Path] = None,
    quiet: bool = False,
) -> bool:
    """Run trimAl to trim columns from a multiple sequence alignment.

    Args:
        input_msa: Input aligned FASTA
        output_msa: Output trimmed aligned FASTA
        mode: trimAl heuristic mode ("gappyout", "strict", "strictplus", "automated1")
        err_path: Path for stderr output
        quiet: If True, demote start/reuse logs to DEBUG.

    Returns:
        True if successful, False if trimAl is not available or the run failed.
    """
    if not have_exe("trimal"):
        return False

    if output_is_current(output_msa, input_msa):
        (logger.debug if quiet else logger.info)(f"trimAl output exists, reusing: {output_msa}")
        return True

    if mode not in {"gappyout", "strict", "strictplus", "automated1", "nogaps", "noallgaps"}:
        raise ValueError(f"Unknown trimAl mode: {mode!r}")

    cmd = [
        "trimal",
        "-in", str(input_msa),
        "-out", str(output_msa),
        f"-{mode}",
    ]

    (logger.debug if quiet else logger.info)(f"Running trimAl ({mode}) -> {output_msa}")

    try:
        if err_path:
            err_path.parent.mkdir(parents=True, exist_ok=True)
            with err_path.open("wb") as err_fh:
                ret = subprocess.run(cmd, stdout=subprocess.DEVNULL, stderr=err_fh, check=False)
        else:
            ret = subprocess.run(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=False)
        if ret.returncode != 0:
            logger.warning(f"trimAl failed with return code {ret.returncode}")
            return False
    except Exception as e:
        logger.warning(f"trimAl failed: {e}")
        return False

    return True


def get_iqtree_exe() -> Optional[str]:
    """Return the IQ-TREE executable name found on PATH, preferring iqtree3."""
    for name in ("iqtree3", "iqtree2", "iqtree"):
        if have_exe(name):
            return name
    return None


# IQ-TREE options whose values do not change the tree: input/output paths
# (a moved or copied run directory) and compute resources.
_IQTREE_NON_RESULT_OPTS = frozenset({"-s", "--prefix", "-T", "--mem"})


def _iqtree_reuse_key(cmd_text: str) -> List[str]:
    """The command tokens that determine the tree, i.e. without the options
    in ``_IQTREE_NON_RESULT_OPTS`` and their values."""
    tokens = cmd_text.split()
    key: List[str] = []
    i = 0
    while i < len(tokens):
        if tokens[i] in _IQTREE_NON_RESULT_OPTS:
            i += 2
            continue
        key.append(tokens[i])
        i += 1
    return key


def run_iqtree(
    supermatrix: Path,
    prefix: Path,
    threads: int = 1,
    max_mem_gb: int = 64,
    bootstrap: int = 1000,
    alrt: int = 1000,
    models: str = "LG,WAG,JTT",
    outgroup: Optional[str] = None,
    err_path: Optional[Path] = None,
    model: Optional[str] = None,
    fast: bool = False,
) -> bool:
    """Run IQ-TREE on a concatenated protein supermatrix.

    The output Newick is at ``{prefix}.treefile``; branch support values are
    ``SH-aLRT/UFBoot`` (in that order in the newick), or the one that was run.

    Args:
        supermatrix: Concatenated alignment FASTA.
        prefix: Output prefix; IQ-TREE appends ``.treefile``, ``.iqtree``, etc.
        threads: CPU threads (``-T``).
        max_mem_gb: Peak memory cap in GB passed to ``--mem``.
        bootstrap: Ultrafast bootstrap replicates (``-B``); 0 disables.
        alrt: SH-aLRT replicates (``--alrt``); 0 disables.
        models: Comma-separated model set passed to ``--mset`` (ModelFinder).
        outgroup: Taxon name(s) for ``-o`` (comma-separated for multiple); None = unrooted.
        err_path: Path for stderr.
        model: Substitution model passed to ``-m`` (e.g. ``JTT+F+I+R5``); skips
            ModelFinder, and *models* is not used.
        fast: Pass ``--fast`` (NNI-only search from two starting trees).
            IQ-TREE does not run ultrafast bootstrap with ``--fast``, so
            *bootstrap* is not used.

    Returns:
        True on success, False otherwise.
    """
    exe = get_iqtree_exe()
    if exe is None:
        logger.warning("IQ-TREE not found in PATH (looked for iqtree3, iqtree2, iqtree)")
        return False

    treefile = Path(f"{prefix}.treefile")

    if model:
        model = validate_iqtree_model(model)
    else:
        validate_extra_args(models, arg_name="iqtree models")
    if outgroup is not None:
        validate_extra_args(outgroup, arg_name="iqtree outgroup")

    cmd = [
        exe,
        "-s", str(supermatrix),
        "--prefix", str(prefix),
        "-T", str(threads),
        "--redo",
        *(["-m", model] if model else ["--mset", models]),
        "--mem", f"{max_mem_gb}G",
    ]
    if fast:
        cmd.append("--fast")
    elif bootstrap and bootstrap > 0:
        cmd.extend(["-B", str(bootstrap)])
    if alrt and alrt > 0:
        cmd.extend(["--alrt", str(alrt)])
    if outgroup:
        cmd.extend(["-o", outgroup])

    # Reuse a tree only if it is newer than the supermatrix and was built
    # with the same settings (model set, replicates, outgroup, ...).
    cmd_record = Path(f"{prefix}.cmd")
    cmd_text = " ".join(cmd) + "\n"
    if output_is_current(treefile, supermatrix) and file_exists_and_valid(cmd_record):
        if _iqtree_reuse_key(cmd_record.read_text()) == _iqtree_reuse_key(cmd_text):
            logger.info(f"IQ-TREE output exists, reusing: {treefile}")
            return True

    logger.info(f"Running {exe} -> {treefile}")
    # A record left from an earlier run must not outlive a failed rerun that
    # may already have rewritten the treefile.
    cmd_record.unlink(missing_ok=True)

    try:
        if err_path:
            err_path.parent.mkdir(parents=True, exist_ok=True)
            with err_path.open("wb") as err_fh:
                ret = subprocess.run(cmd, stdout=subprocess.DEVNULL, stderr=err_fh, check=False)
        else:
            ret = subprocess.run(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=False)
        if ret.returncode != 0:
            logger.warning(f"IQ-TREE failed with return code {ret.returncode}")
            return False
    except Exception as e:
        logger.warning(f"IQ-TREE failed: {e}")
        return False

    if not file_exists_and_valid(treefile):
        return False
    cmd_record.write_text(cmd_text)
    return True
