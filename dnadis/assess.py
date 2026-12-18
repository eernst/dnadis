"""Steps of ``dnadis assess`` after the per-assembly pipeline.

``run_misjoin_calls()`` runs ``dnadis misjoin identify`` on every contig of
every assembly, with the other assemblies of the run (and any
``--misjoin-sister-results`` folder) as sisters and each assembly's reads
where an alignment to its input contigs exists, writes
``<name>/<name>.misjoins.tsv`` and fills the ``misjoin_*`` columns of the
fusion rows of ``rearrangements.tsv`` from the same calls.  With ``--break``,
``break_assemblies()`` splits each assembly's input contigs at its accepted
breaks into ``<name>/<name>.broken.fasta.gz`` and ``<name>.broken.agp``, the
input of ``dnadis scaffold``.
"""
from __future__ import annotations

import traceback
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

from dnadis.utils.logging_config import clear_assembly_context, get_logger

logger = get_logger("cli")

BROKEN_FASTA_SUFFIX = "broken.fasta.gz"
BROKEN_AGP_SUFFIX = "broken.agp"


def broken_outputs(directory: Path, name: str) -> Tuple[Path, Path]:
    """Broken FASTA and AGP of assembly *name* in its results folder."""
    return (Path(directory) / f"{name}.{BROKEN_FASTA_SUFFIX}",
            Path(directory) / f"{name}.{BROKEN_AGP_SUFFIX}")


def _bam_indexed(bam: Path) -> bool:
    """True when *bam* exists with a .bai or .csi index beside it."""
    return bam.exists() and any(
        Path(str(bam) + ext).exists() or bam.with_suffix(ext).exists() for ext in (".bai", ".csi"))


def evidence_bams(results: list, assemblies: Sequence, keep_depth_bam: bool) -> Dict[str, Path]:
    """Assembly -> indexed alignment of its reads to its input contigs.

    In order: the per-haplotype alignment of an assembly holding both
    haplotypes, the reads themselves when given as an aligned BAM, the depth
    alignment kept with ``--keep-depth-bam``.  The depth step's alignments
    count only when this run's depth step made or validated them
    (``mean_chrom_depth`` set; with ``--skip-depth`` or a failed depth step a
    BAM on disk may be from an earlier run).
    """
    from dnadis.analysis.read_depth import HAPLOTYPE_BAM, ReadFormat, detect_read_format

    reads_of = {name: reads for _, name, reads in assemblies}
    bams: Dict[str, Path] = {}
    for r in results:
        name = r.assembly_name
        reads = reads_of.get(name)
        if not reads:
            continue
        depth_dir = Path(r.outprefix).parent / f"{name}_classification" / "read_depth"
        depth_bam = depth_dir / "aligned_reads.sorted.bam"
        hap_bam = depth_dir / HAPLOTYPE_BAM
        current = getattr(r, "mean_chrom_depth", None) is not None
        try:
            fmt = detect_read_format(Path(reads))
        except Exception:  # unreadable or unknown format: no reads
            fmt = None
        if current and _bam_indexed(hap_bam):
            bams[name] = hap_bam
        elif fmt == ReadFormat.ALIGNED_BAM and _bam_indexed(Path(reads)):
            bams[name] = Path(reads)
        elif keep_depth_bam and current and _bam_indexed(depth_bam):
            bams[name] = depth_bam
    return bams


def run_misjoin_calls(
    args,
    results: list,
    assemblies: Sequence,
    output_dir: Path,
    executor=None,
    cluster_config=None,
    telomere_motif: Optional[str] = None,
) -> Dict[str, Path]:
    """Call misjoins on every assembly of the run; returns name -> misjoins TSV.

    A failure is logged and returns no TSVs (the ``misjoin_*`` columns of
    rearrangements.tsv stay empty).
    """
    from dnadis.misjoin import identify as idf
    from dnadis.misjoin import sisters as sis
    from dnadis.misjoin.cli import (derived_pairs, hic_inputs_from_args, identify_params_from_args,
                                    sister_results_assemblies)
    from dnadis.misjoin.fusion_check import annotate_rearrangements_tsv

    clear_assembly_context()
    logger.phase("Misjoin calls (sister assemblies and reads)")
    try:
        outputs = {r.assembly_name: sis.AssemblyOutputs(r.assembly_name, Path(r.outprefix).parent)
                   for r in results}
        sisters = dict(outputs)
        for extra, extra_found in sister_results_assemblies(
                args.misjoin_sister_results, flag="--misjoin-sister-results"):
            for name, a in extra_found.items():
                if name in sisters:
                    logger.warning(f"Sister {name} from {extra} shadows one of the same name; "
                                   "skipped")
                    continue
                sisters[name] = a
        for name in args.misjoin_exclude_sister:
            sisters.pop(name, None)
        fastas = {name: Path(path) for path, name, _ in assemblies if name in outputs}
        derived = derived_pairs(set(sisters), fastas, args.misjoin_same_run_sisters,
                                args.misjoin_derived)
        bams = evidence_bams(results, assemblies, args.keep_depth_bam)
        params = identify_params_from_args(
            args, telomere_motif if telomere_motif is not None
            else idf.IdentifyParams().telomere_motif, prefix="misjoin-")
        inputs = idf.IdentifyInputs(targets=outputs, sisters=sisters, fastas=fastas,
                                    bams=bams, derived=derived,
                                    hic=hic_inputs_from_args(args, set(outputs)))
        logger.info(
            f"Misjoin calls on {len(outputs)} assemblies; sisters: {len(sisters)} assemblies "
            f"(each assembly's own left out)"
            + (f"; reads for {', '.join(sorted(bams))}" if bams else "; no read alignments")
            + (f"; Hi-C or AGP for {', '.join(sorted(inputs.hic))}" if inputs.hic else ""))
        calls = idf.identify(inputs, Path(output_dir) / "misjoin_work", params,
                             threads=args.threads, executor=executor,
                             cluster_config=cluster_config)
    except SystemExit as e:                 # a refused option or sisters folder
        logger.error("Misjoin calls failed; misjoin_* columns left empty: "
                     f"{str(e).removeprefix('[error] ')}")
        return {}
    except Exception as e:
        logger.error(f"Misjoin calls failed; misjoin_* columns left empty: {e}\n"
                     f"{traceback.format_exc()}")
        return {}

    tsvs: Dict[str, Path] = {}
    for r in results:
        name = r.assembly_name
        jcs = calls.get(name, [])
        path = outputs[name].path("misjoins.tsv")
        idf.write_tsv([row for jc in jcs for row in idf.call_rows(jc)], path)
        tsvs[name] = path
        n_break = sum(1 for jc in jcs if jc.action == "break")
        n_review = sum(1 for jc in jcs if jc.action == "review")
        logger.done(f"{name}: {len(jcs)} junctions, {n_break} to break, {n_review} to "
                    f"review: {path}")
        if r.rearrangements_tsv and Path(r.rearrangements_tsv).exists():
            n = annotate_rearrangements_tsv(Path(r.rearrangements_tsv), jcs)
            if n:
                logger.info(f"{name}: misjoin verdicts on {n} fusion rows of "
                            f"{Path(r.rearrangements_tsv).name}")
    return tsvs


def break_assemblies(
    args, results: list, assemblies: Sequence, misjoin_tsvs: Dict[str, Path],
    output_dir: Optional[Path] = None,
) -> Dict[str, Tuple[Path, Path]]:
    """Split each assembly's input contigs at its accepted breaks (``--break``).

    Accepted: rows with action ``break`` at ``--break-min-confidence`` or
    higher.  An assembly without accepted breaks, or one that failed in this
    run (``assemblies`` not in ``results``; their folders are under
    ``output_dir``), gets no broken files: an earlier run's are removed, so
    ``dnadis scaffold`` does not read them.  Returns name -> (broken FASTA, AGP).
    """
    from dnadis.misjoin import breaker

    min_conf = None if args.break_min_confidence == "any" else args.break_min_confidence
    fastas = {name: Path(path) for path, name, _ in assemblies}
    done = {r.assembly_name for r in results}
    if output_dir is not None:
        for name in sorted(set(fastas) - done):
            stale = [p for p in broken_outputs(Path(output_dir) / name, name) if p.exists()]
            for p in stale:
                p.unlink()
            if stale:
                logger.info(f"{name}: failed in this run; removed the broken FASTA of an "
                            "earlier run")
    out: Dict[str, Tuple[Path, Path]] = {}
    for r in results:
        name = r.assembly_name
        fasta_out, agp_out = broken_outputs(Path(r.outprefix).parent, name)
        tsv = misjoin_tsvs.get(name)
        breaks: Dict[str, List[int]] = {}
        if tsv is not None:
            breaks = breaker.read_breaks(tsv, breaker.DEFAULT_ACTIONS, name, min_conf)
        if not breaks:
            stale = [p for p in (fasta_out, agp_out) if p.exists()]
            for p in stale:
                p.unlink()
            logger.info(f"{name}: no {args.break_min_confidence}-confidence breaks"
                        + (" (misjoin calls failed)" if tsv is None else "")
                        + ("; removed the broken FASTA of an earlier run" if stale else ""))
            continue
        try:
            breaker.break_fasta(fastas[name], breaks, fasta_out, agp_out, threads=args.threads)
        except Exception as e:
            logger.error(f"{name}: breaking the contigs failed: {e}")
            for p in (fasta_out, agp_out):
                if p.exists():
                    p.unlink()
            continue
        n = sum(len(v) for v in breaks.values())
        logger.done(f"{name}: {n} breaks in {len(breaks)} contigs: {fasta_out}")
        out[name] = (fasta_out, agp_out)
    return out
