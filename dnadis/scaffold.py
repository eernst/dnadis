"""``dnadis scaffold RESULTS``: scaffold the assemblies of an assessment.

The pipeline runs again in ``RESULTS/scaffold/`` with the settings of the
``dnadis assess`` run (``RESULTS/dnadis_run.json``) and scaffolding on, on
each assembly's broken FASTA (``assess --break`` or ``misjoin break
--results``) where it has one, else on its input FASTA.  The contig-level
assessment in ``RESULTS/<name>/`` stays as it is.

Before the run, ``seed_from_assess()`` places the assessment's work in the
new folder, where each step's cache then validates it with its own key:

* the reference folder, copied;
* an assembly scaffolded from its input FASTA: its work folder and synteny
  and GC caches, copied, and its read alignments, hard-linked (the BAMs are
  only ever replaced, never rewritten in place, so the link cannot change the
  assessment's copy);
* a broken assembly: its read alignments lifted through the break AGP
  (``misjoin.breaker.lift_alignment()``), with alignment records for the
  broken FASTA.  Everything else depends on contig names and boundaries and
  is recomputed; read alignment takes hours, the rest minutes.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import shutil
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional

from dnadis.utils.logging_config import get_logger

logger = get_logger("cli")

SCAFFOLD_DIR = "scaffold"
LIFT_RECORD = "lifted_from.json"

# Options that change how the run executes or what it adds, not what it
# computes: no warning when they differ from the assessment's.
EXECUTION_DESTS = frozenset({
    "threads", "cluster", "max_threads_dist", "max_mem_dist", "max_time_dist",
    "partition", "qos", "keep_executor_cache", "skip_plot", "keep_depth_bam",
    "verbose", "quiet", "log_file", "config", "dump_config", "no_self_contained_html",
    "uncompressed_fasta", "skip_fusion_misjoin_check", "scaffold_gap_size",
    "scaffold_rdna_contigs", "results_dir", "fasta", "agp", "no_breaks", "no_hic",
})


@dataclass
class ScaffoldInput:
    """One assembly of a scaffold run."""

    name: str
    input_fasta: Path               # the FASTA the assessment read
    reads: Optional[Path]
    fasta: Path                     # the FASTA scaffolded
    agp: Optional[Path] = None      # break AGP of fasta to input_fasta's contigs

    @property
    def broken(self) -> bool:
        return self.fasta.resolve() != self.input_fasta.resolve()


def _pairs(values: List[str], flag: str) -> Dict[str, Path]:
    out: Dict[str, Path] = {}
    for v in values or []:
        if "=" not in v:
            sys.exit(f"[error] {flag} expects NAME=PATH, got {v!r}")
        name, path = v.split("=", 1)
        out[name] = Path(path).absolute()
    return out


def choose_inputs(record: dict, results_dir: Path, fasta_overrides: Dict[str, Path],
                  agp_overrides: Dict[str, Path], no_breaks: bool) -> List[ScaffoldInput]:
    """The FASTA to scaffold per assembly: ``--fasta``, else the broken FASTA
    in its results folder (unless ``no_breaks``), else the input FASTA."""
    from dnadis.assess import broken_outputs
    from dnadis.utils.run_record import recorded_assemblies

    try:
        assemblies = recorded_assemblies(record)
    except ValueError as e:
        sys.exit(f"[error] {e}")
    names = {name for _, name, _ in assemblies}
    unknown = sorted((set(fasta_overrides) | set(agp_overrides)) - names)
    if unknown:
        sys.exit(f"[error] not assemblies of {results_dir}: {', '.join(unknown)} "
                 f"(assemblies: {', '.join(sorted(names))})")
    stray = sorted(set(agp_overrides) - set(fasta_overrides))
    if stray:
        sys.exit(f"[error] --agp without --fasta for: {', '.join(stray)}")
    out = []
    for fasta, name, reads in assemblies:
        if name in fasta_overrides:
            chosen, agp = fasta_overrides[name], agp_overrides.get(name)
            if not chosen.exists():
                sys.exit(f"[error] --fasta {name}={chosen}: not found")
        else:
            bf, ba = broken_outputs(results_dir / name, name)
            if not no_breaks and bf.exists() and ba.exists():
                chosen, agp = bf, ba
            else:
                chosen, agp = fasta, None
        out.append(ScaffoldInput(name, fasta, reads, chosen, agp))
    return out


def _path_dests() -> set:
    from dnadis.cli import _validate_input_dir, _validate_input_path, build_pipeline_parser
    return {a.dest for a in build_pipeline_parser("dnadis")._actions
            if a.type in (_validate_input_path, _validate_input_dir, Path)}


def scaffold_args(cli_args, explicit: set, record: dict, results_dir: Path):
    """Namespace of the scaffold run: the recorded settings, overridden by the
    options given on the command line or in ``--config``."""
    from dnadis.cli import _fill_pipeline_defaults, build_pipeline_parser
    from dnadis.utils.run_record import GUESSED_PATH_DESTS, PATH_DESTS, absolute_path_value

    path_dests = _path_dests()
    args = argparse.Namespace()
    for dest, value in record["settings"].items():
        if dest in path_dests and isinstance(value, str) and value:
            value = Path(value)
        setattr(args, dest, value)
    _fill_pipeline_defaults(args)
    # misjoin options the record lacks (a newer dnadis added them): the fusion
    # check reads them all
    for a in build_pipeline_parser("assess")._actions:
        if a.dest.startswith("misjoin_") and not hasattr(args, a.dest):
            setattr(args, a.dest, a.default)
    changed = []
    for dest in sorted(explicit):
        value = getattr(cli_args, dest)
        if dest in PATH_DESTS:
            value = absolute_path_value(value, guess=dest in GUESSED_PATH_DESTS)
            if dest in path_dests and isinstance(value, str) and value:
                value = Path(value)
        recorded = record["settings"].get(dest)
        if dest not in EXECUTION_DESTS and str(value) != str(recorded):
            changed.append(f"--{dest.replace('_', '-')} {value} (assessed with {recorded})")
        setattr(args, dest, value)
    for dest in ("results_dir", "fasta", "agp", "no_breaks", "no_hic", "config"):
        setattr(args, dest, getattr(cli_args, dest, None))
    if "log_file" not in explicit:
        args.log_file = None
    args.scaffold = True
    args.output_dir = str(results_dir / SCAFFOLD_DIR)
    return args, changed


def main(argv: List[str]) -> int:
    from dnadis.cli import _check_pipeline_args, _parse_pipeline_argv, build_pipeline_parser, run_pipeline
    from dnadis.utils.run_record import read_run_record

    p = build_pipeline_parser("scaffold")
    cli_args, explicit, _ = _parse_pipeline_argv(p, argv)
    results_dir = Path(cli_args.results_dir).resolve()
    try:
        record = read_run_record(results_dir)
    except ValueError as e:
        sys.exit(f"[error] {e}")
    args, changed = scaffold_args(cli_args, explicit, record, results_dir)
    inputs = choose_inputs(record, results_dir, _pairs(cli_args.fasta, "--fasta"),
                           _pairs(cli_args.agp, "--agp"), cli_args.no_breaks)
    if not getattr(args, "fofn", None) and not getattr(args, "assembly_dir", None):
        # single-assembly mode: the pipeline checks read -q
        args.query = inputs[0].fasta
        args.assembly_name = inputs[0].name
    is_multi = _check_pipeline_args(build_pipeline_parser("dnadis"), args, [])

    scaffold_dir = results_dir / SCAFFOLD_DIR
    scaffold_dir.mkdir(parents=True, exist_ok=True)
    from dnadis.utils.logging_config import setup_logging
    setup_logging(verbose=args.verbose, quiet=args.quiet,
                  log_file=args.log_file or str(scaffold_dir / "dnadis.log"))
    if record.get("status") != "complete":
        logger.warning(f"The assessment in {results_dir} did not complete "
                       f"(status {record.get('status')}"
                       + (f"; failed: {', '.join(record['failed'])}" if record.get("failed") else "")
                       + "); scaffolding every assembly of its record")
    for c in changed:
        logger.warning(f"Option differs from the assessment's: {c}; the scaffold outputs "
                       "are not those of the assessed settings")
    defaults = build_pipeline_parser("dnadis")
    for dest in ("miniprot", "compleasm_path"):
        value = getattr(args, dest, None)
        if value and value != defaults.get_default(dest):
            logger.info(f"Program from the run record: --{dest.replace('_', '-')} {value}")
    for si in inputs:
        logger.info(f"{si.name}: scaffolding {si.fasta}"
                    + (" (broken)" if si.broken else ""))
    seed_from_assess(results_dir, scaffold_dir, inputs, threads=args.threads)
    # the Hi-C index of a broken assembly composes its AGP after the lift to
    # the input (hic.scaffold_joins)
    args.scaffold_break_agps = {si.name: si.agp for si in inputs if si.broken and si.agp}
    run_pipeline(args, is_multi, command="scaffold",
                 assemblies=[(si.fasta, si.name, si.reads) for si in inputs],
                 run_paths={si.name: si.input_fasta for si in inputs})
    return 0


# ---------------------------------------------------------------------------
# Carrying the assessment's work into the scaffold folder
# ---------------------------------------------------------------------------
def _copy_missing(src: Path, dst: Path, skip=lambda p: False) -> int:
    """Copy *src* (file or tree) to *dst*: files *dst* lacks, and files the
    assessment rewrote since they were placed (newer in *src*; the copy keeps
    the mtime, a hard link shares it).  BAMs and their indexes are
    hard-linked.  Returns the files placed."""
    if not src.exists():
        return 0
    n = 0
    for path in ([src] if src.is_file() else sorted(src.rglob("*"))):
        if path.is_dir() or skip(path):
            continue
        target = dst if src.is_file() else dst / path.relative_to(src)
        if target.exists() or target.is_symlink():
            try:
                if path.stat().st_mtime_ns <= target.stat().st_mtime_ns:
                    continue
            except OSError:
                continue
            target.unlink()     # never write through a hard link
        target.parent.mkdir(parents=True, exist_ok=True)
        if path.name.endswith((".bam", ".bam.bai", ".bam.csi", ".cram", ".cram.crai")):
            try:
                os.link(path, target)
                n += 1
                continue
            except OSError:
                pass
        shutil.copy2(path, target, follow_symlinks=True)
        n += 1
    return n


def _sha1(path: Path) -> str:
    h = hashlib.sha1()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 22), b""):
            h.update(block)
    return h.hexdigest()


def seed_from_assess(results_dir: Path, scaffold_dir: Path, inputs: List[ScaffoldInput],
                     threads: int = 1) -> None:
    """Place the assessment's work in *scaffold_dir* (see the module docstring).

    Files the scaffold folder already has are kept unless the assessment's
    copy is newer (a re-assessment rewrote it): the others are the scaffold
    run's own, from an earlier run, and their caches decide whether they
    still serve.
    """
    n = _copy_missing(results_dir / "reference", scaffold_dir / "reference")
    if n:
        logger.info(f"Reference work of the assessment: {n} files placed in "
                    f"{scaffold_dir / 'reference'}")
    for si in inputs:
        src = results_dir / si.name
        dst = scaffold_dir / si.name
        work = f"{si.name}_classification"
        if not si.broken:
            n = _copy_missing(src / work, dst / work,
                              skip=lambda p: "scaffolding" in p.relative_to(src / work).parts)
            for suffix in ("gc_content.tsv", "gc_content.metadata.json", "all_vs_ref.paf.gz",
                           "all_vs_ref.paf.gz.args", "miniprot.paf.gz", "satellites.bed",
                           "satellites.bed.json"):
                n += _copy_missing(src / f"{si.name}.{suffix}", dst / f"{si.name}.{suffix}")
            if n:
                logger.info(f"{si.name}: {n} files of the assessment's work placed in {dst}")
            continue
        if si.agp is None:
            logger.info(f"{si.name}: no AGP for {si.fasta}; reads are aligned again")
            continue
        try:
            lift_read_alignments(src / work / "read_depth", dst / work / "read_depth", si,
                                 threads=threads)
        except Exception as e:  # the depth step aligns the reads instead
            logger.warning(f"{si.name}: read alignments not carried over ({e}); reads are "
                           "aligned again")


def _stamp(path: Path) -> Optional[List[int]]:
    try:
        st = path.stat()
    except OSError:
        return None
    return [st.st_size, st.st_mtime_ns]


def _check_pieces(pieces, src_bam: Path, fasta: Path) -> None:
    """Raise ValueError unless the AGP pieces are ranges of the BAM's contigs
    and name the broken FASTA's sequences, at its lengths."""
    import pysam

    from dnadis.utils.sequence_utils import read_fasta_lengths

    with pysam.AlignmentFile(str(src_bam), "rb") as fh:
        contigs = dict(zip(fh.references, fh.lengths))
    bad = [pc.name for pc in pieces if pc.contig not in contigs or pc.end > contigs[pc.contig]]
    if bad:
        raise ValueError(f"AGP pieces outside the aligned contigs: {', '.join(bad[:5])}")
    lengths = read_fasta_lengths(fasta)
    if {pc.name: pc.length for pc in pieces} != lengths:
        raise ValueError(f"the AGP's pieces are not the sequences of {fasta.name}")


def lift_read_alignments(src_dir: Path, dst_dir: Path, si: ScaffoldInput,
                         threads: int = 1) -> None:
    """Lift the assessment's depth (and per-haplotype) alignment of *si* to its
    broken FASTA, with the records the depth step validates them by.

    Skipped when *dst_dir* holds a lift of the same alignments through the
    same AGP to the same FASTA; raises ValueError when there is nothing to
    lift (no kept BAM, an alignment of another FASTA, an AGP that is not a
    break AGP of these contigs and this FASTA, or no record left).
    """
    from dnadis.analysis import read_depth as rd
    from dnadis.misjoin.breaker import lift_alignment, read_break_agp
    from dnadis.utils.haplotypes import haplotype_groups, unmatched_contigs

    src_bam = src_dir / "aligned_reads.sorted.bam"
    meta_path = src_dir / "alignment_metadata.json"
    if not src_bam.exists() or not meta_path.exists():
        raise ValueError(f"no kept depth alignment in {src_dir} (--no-keep-depth-bam?)")
    meta = json.loads(meta_path.read_text())
    if meta.get("assembly") != str(si.input_fasta.resolve()):
        raise ValueError(f"the alignment in {src_dir} is of {meta.get('assembly')}, not "
                         f"{si.input_fasta}")
    pieces = read_break_agp(si.agp)
    hap_bam, hap_rec = src_dir / rd.HAPLOTYPE_BAM, src_dir / rd.HAPLOTYPE_RECORD
    lift = {"source_bam": str(src_bam), "source_stamp": _stamp(src_bam),
            "source_haplotype_stamp": _stamp(hap_bam) if hap_rec.exists() else None,
            "agp_sha1": _sha1(si.agp), "fasta_fingerprint": rd.assembly_fingerprint(si.fasta)}
    dst_bam = dst_dir / "aligned_reads.sorted.bam"
    try:
        if dst_bam.exists() and json.loads((dst_dir / LIFT_RECORD).read_text()) == lift:
            # The FASTA may have been rewritten with the same content (assess
            # --break writes it every run); the per-haplotype record keys on
            # its stamp.
            dst_rec = dst_dir / rd.HAPLOTYPE_RECORD
            if dst_rec.exists():
                record = json.loads(dst_rec.read_text())
                if record.get("assembly_stamp") != _stamp(si.fasta):
                    record["assembly_stamp"] = _stamp(si.fasta)
                    dst_rec.write_text(json.dumps(record, indent=2))
            logger.info(f"{si.name}: reusing the lifted read alignment in {dst_dir}")
            return
    except (OSError, ValueError):
        pass
    _check_pieces(pieces, src_bam, si.fasta)
    # A lift of an earlier alignment or AGP: everything derived from it goes.
    if dst_dir.exists():
        shutil.rmtree(dst_dir)
    dst_dir.mkdir(parents=True)
    logger.info(f"{si.name}: lifting the assessment's read alignment through {si.agp.name}")
    try:
        counts = lift_alignment(src_bam, pieces, dst_bam, threads=threads)
        if not counts["kept"]:
            raise ValueError("no alignment record lies within a piece")
    except BaseException:
        shutil.rmtree(dst_dir, ignore_errors=True)
        raise
    logger.info(f"{si.name}: {counts['kept']:,} alignment records kept, {counts['dropped']:,} "
                "dropped (across a cut, or in sequence the pieces leave out)")
    lifted = dict(meta)
    lifted.update(assembly=str(si.fasta.resolve()), assembly_name=si.fasta.name,
                  assembly_fingerprint=lift["fasta_fingerprint"])
    (dst_dir / "alignment_metadata.json").write_text(json.dumps(lifted, indent=2))

    if hap_bam.exists() and hap_rec.exists():
        record = json.loads(hap_rec.read_text())
        lengths = {pc.name: pc.length for pc in pieces}
        groups = haplotype_groups(lengths, record["pattern"])
        if groups:
            lift_alignment(hap_bam, pieces, dst_dir / rd.HAPLOTYPE_BAM, threads=threads)
            unmatched = unmatched_contigs(lengths, groups)
            settings = dict(record["settings"])
            settings.update(assembly=lifted["assembly"], assembly_name=si.fasta.name,
                            assembly_fingerprint=lift["fasta_fingerprint"])
            record.update(
                settings=settings, assembly_stamp=_stamp(si.fasta),
                groups={g: len(v) for g, v in groups.items()}, unmatched=len(unmatched),
                contigs_digest=rd._groups_digest(groups, unmatched))
            (dst_dir / rd.HAPLOTYPE_RECORD).write_text(json.dumps(record, indent=2))
            logger.info(f"{si.name}: per-haplotype alignment lifted too")
    (dst_dir / LIFT_RECORD).write_text(json.dumps(lift, indent=1) + "\n")
