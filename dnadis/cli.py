#!/usr/bin/env python3
"""Command-line interface for dnadis.

This module provides the main entry point for the dnadis tool,
which classifies genome assembly contigs into biological categories using
synteny evidence (protein-anchored or nucleotide whole-genome alignment),
organelle alignments, and taxonomic screening.

Each contig receives:
- A classification category (chrom_assigned, organelle_complete, debris, etc.)
- A confidence level (high/medium/low) based on evidence strength
- A new name reflecting its assignment (e.g., chr5A, chrC, contig_1)
- Optional read depth metrics (if --reads provided)

Classification confidence is determined by multiple lines of evidence:
- Gene proportion: fraction of reference genes aligned to the contig
- GC content deviation: how many standard deviations from expected baseline
- Alignment coverage and identity
- Protein hit counts

Read depth analysis (optional):
- Auto-detects read format (FASTQ, BAM, CRAM)
- Samples reads to a target coverage while streaming them to the mapper (optional, off by default)
- Aligns with minimap2 using appropriate preset for read type
- Computes depth statistics from read mappings (mean, median, std, breadth)

See README.md for full documentation and examples.
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time
import traceback
from collections import Counter, defaultdict
from datetime import datetime, timedelta
from pathlib import Path
from typing import Dict, List, NamedTuple, Optional, Set, Tuple


class _TeeWriter:
    """Write to two file-like objects simultaneously (e.g. stderr + log file)."""

    def __init__(self, a: object, b: object) -> None:
        self._a = a
        self._b = b

    def write(self, data: str) -> int:
        self._a.write(data)  # type: ignore[union-attr]
        try:
            self._b.write(data)  # type: ignore[union-attr]
            self._b.flush()  # type: ignore[union-attr]
        except OSError:
            pass
        return len(data)

    def flush(self) -> None:
        self._a.flush()  # type: ignore[union-attr]
        try:
            self._b.flush()  # type: ignore[union-attr]
        except OSError:
            pass

    def fileno(self) -> int:
        return self._a.fileno()  # type: ignore[union-attr]

    def isatty(self) -> bool:
        return self._a.isatty()  # type: ignore[union-attr]


def _validate_input_path(path_str: str) -> Path:
    """Validate that an input file path exists and is readable.

    Used as argparse type for input file arguments.
    """
    path = Path(path_str).resolve()
    if not path.exists():
        raise argparse.ArgumentTypeError(f"Input file not found: {path}")
    if not path.is_file():
        raise argparse.ArgumentTypeError(f"Input path is not a file: {path}")
    return path


def _validate_input_dir(path_str: str) -> Path:
    """Validate that an input directory path exists.

    Used as argparse type for directory arguments.
    """
    path = Path(path_str).resolve()
    if not path.exists():
        raise argparse.ArgumentTypeError(f"Directory not found: {path}")
    if not path.is_dir():
        raise argparse.ArgumentTypeError(f"Not a directory: {path}")
    return path


def _positive_int(value: str) -> int:
    """Validate that a value is a positive integer.

    Used as argparse type for thread count and similar arguments.
    """
    try:
        ivalue = int(value)
    except ValueError:
        raise argparse.ArgumentTypeError(f"Invalid integer value: {value}")
    if ivalue <= 0:
        raise argparse.ArgumentTypeError(f"Value must be positive, got {value}")
    return ivalue


def _nonneg_int(value: str) -> int:
    """argparse type for a non-negative integer (distances that may be 0)."""
    try:
        ivalue = int(value)
    except ValueError:
        raise argparse.ArgumentTypeError(f"Invalid integer value: {value}")
    if ivalue < 0:
        raise argparse.ArgumentTypeError(f"Value must be 0 or more, got {value}")
    return ivalue

from dnadis.utils.haplotypes import DEFAULT_HAPLOTYPE_PATTERN, compile_haplotype_pattern
from dnadis.utils.io_utils import file_exists_and_valid, merge_intervals, output_is_current, replace_if_changed
from dnadis.utils.sequence_utils import (
    calculate_gc_content_fasta,
    calculate_gc_stats,
    check_gc_cache,
    check_ref_gc_cache,
    read_fasta_lengths,
    read_fasta_sequences,
    read_gc_content_tsv,
    read_ref_gc_tsv,
    resolve_circular_contigs,
    scan_fasta_gaps,
    write_filtered_fasta,
    write_gc_content_tsv,
    write_ref_gc_tsv,
)
from dnadis.utils.reference_utils import (
    build_ref_id_maps,
    compile_ref_id_patterns,
    configure_sex_chromosomes,
    filter_gff3_by_ref,
    get_min_nuclear_chrom_length,
    is_nuclear_chromosome,
    normalize_ref_lengths,
    parse_gff3_transcript_coords,
    set_ref_id_patterns,
    split_chrom_subgenome,
    write_ref_lengths_tsv,
)
from dnadis.alignment.external_tools import (
    run_gffread_extract_proteins,
    run_minimap2_synteny,
    synteny_minimap2_options,
    synteny_paf_is_current,
    run_miniprot,
    validate_iqtree_model,
)
from dnadis.alignment.stats import (
    parse_paf_primary,
    write_stats_tsv,
)
from dnadis.alignment.chain_parsing import (
    parse_miniprot_synteny_evidence_and_segments,
    parse_paf_chain_evidence_and_segments,
)
from dnadis.detection.organelle import (
    OrganelleThresholds,
    prepare_organelle_references,
    detect_organelles,
    repick_by_read_depth,
)
from dnadis.detection.rdna import (
    prepare_rdna_reference,
    rdna_setup_error,
    detect_rdna_contigs,
)
from dnadis.detection.debris import detect_chromosome_debris
from dnadis.detection.cobiont import detect_cobionts
from dnadis.detection.compleasm import run_compleasm
from dnadis.classification.classifier import (
    assign_contig_names,
    apply_organelle_swaps,
    classify_all_contigs,
    classify_debris_and_unclassified,
    compute_mean_gene_proportion,
    count_genes_per_ref_chrom,
    determine_contig_orientations,
    gc_deviation,
)
from dnadis.output.fasta_output import (
    find_stale_outputs,
    write_classified_fastas,
    write_per_subgenome_chrs_fastas,
)
from dnadis.output.tsv_output import (
    build_segment_support_from_rows,
    write_chain_segments_tsv,
    write_chain_summary_tsv,
    write_contig_summary_tsv,
    write_cobiont_summary_tsv,
    write_macro_blocks_tsv,
    write_rdna_annotations_gff3,
    write_rdna_annotations_tsv,
    write_rdna_arrays_tsv,
)
from dnadis.output.plotting import run_assembly_report
from dnadis.models import AssemblyResult, ContigClassification, OrganelleCalls, ReferenceContext


class _RemovedOrganelleTolerance(argparse.Action):
    """--chrC/chrM-len-tolerance: accepted and ignored with a warning."""

    def __call__(self, parser, namespace, values, option_string=None):
        organelle = "chrC" if "chrC" in option_string else "chrM"
        # Logging is not configured yet while arguments are parsed
        print(
            f"[warn] {option_string} is no longer used; set --{organelle}-min-len-ratio / "
            f"--{organelle}-max-len-ratio instead",
            file=sys.stderr,
        )


def organelle_thresholds_from_args(args) -> OrganelleThresholds:
    """Organelle call criteria from the command-line arguments."""
    return OrganelleThresholds(
        min_ref_cov=args.organelle_min_ref_cov,
        min_query_cov=args.organelle_min_cov,
        set_min_ref_cov=args.organelle_set_min_ref_cov,
        same_genome_identity=args.organelle_same_genome_identity,
        max_end_gap=args.chrC_max_end_gap,
        layout=args.organelle_layout,
        len_ratio=(
            ("chrC", args.chrC_min_len_ratio, args.chrC_max_len_ratio),
            ("chrM", args.chrM_min_len_ratio, args.chrM_max_len_ratio),
        ),
    )


# ---------------------------------------------------------------------------
# prepare_reference: compute shared reference state once
# ---------------------------------------------------------------------------
def prepare_reference(args, ref_outprefix: Path) -> ReferenceContext:
    """Prepare shared reference data used by all assemblies.

    Reads the reference FASTA, builds ID normalization maps, computes GC
    baseline, processes GFF3 / extracts proteins, prepares organelle and
    rDNA references, and computes ``chr_like_minlen``.

    Args:
        args: Parsed command-line arguments.
        ref_outprefix: Output prefix for reference-only files.

    Returns:
        :class:`ReferenceContext` with all shared reference state.
    """
    from dnadis.utils.logging_config import get_logger
    logger = get_logger("cli")

    logger.phase("Preparing reference")

    ref = args.ref

    # Create output directory
    out_dir = ref_outprefix.parent
    if out_dir and not out_dir.exists():
        try:
            out_dir.mkdir(parents=True, exist_ok=True)
            logger.info(f"Created output directory: {out_dir}")
        except PermissionError as e:
            sys.exit(f"[error] Cannot create output directory {out_dir}: {e}")
        except OSError as e:
            sys.exit(f"[error] Failed to create output directory {out_dir}: {e}")

    # Read reference FASTA
    ref_lengths_raw = read_fasta_lengths(ref)
    # Before any reference ID is normalized: which names are sex chromosomes
    # depends on the reference's naming (chrV is chromosome 5 in Roman-numbered
    # references).
    configure_sex_chromosomes(ref_lengths_raw)
    ref_orig_to_norm, ref_norm_to_orig = build_ref_id_maps(ref_lengths_raw.keys())
    ref_lengths_norm = normalize_ref_lengths(ref_lengths_raw, ref_orig_to_norm)
    ref_ids_raw = set(ref_lengths_raw)

    # Compute reference GC content (cached across reruns)
    ref_gc_tsv = Path(str(ref_outprefix) + ".ref_gc.tsv")
    ref_gc_meta = Path(str(ref_outprefix) + ".ref_gc.metadata.json")
    if check_ref_gc_cache(ref_gc_tsv, ref_gc_meta, ref):
        logger.info(f"Reusing cached reference GC content: {ref_gc_tsv}")
        ref_gc_all = read_ref_gc_tsv(ref_gc_tsv)
    else:
        ref_gc_all = calculate_gc_content_fasta(ref)
        write_ref_gc_tsv(ref_gc_tsv, ref_gc_meta, ref_gc_all, ref)
    ref_gc_nuclear = {
        ref_norm_to_orig.get(k, k): v
        for k, v in ref_gc_all.items()
        if is_nuclear_chromosome(k)
    }
    ref_gc_mean, ref_gc_std, ref_gc_mean_whole, ref_gc_std_whole = _ref_gc_baselines(
        ref, ref_gc_nuclear, ref_outprefix, ref_lengths_raw,
        satellite_mask=getattr(args, "gc_satellite_mask", True),
        threads=getattr(args, "threads", 1) or 1)

    # Telomere calls at reference sequence ends, for the reference pills of
    # the comparison synteny plot (same rules and motif as the contig calls)
    from dnadis.detection.telomere import (
        DEFAULT_TELOMERE_MOTIF, canonical_motif, record_telomere_unit,
        reference_telomeres, resolve_telomere_caller,
    )
    ref_telomeres = None
    telomere_caller = "builtin"
    try:
        telomere_motif = (canonical_motif(args.telomere_motif) if args.telomere_motif
                          else DEFAULT_TELOMERE_MOTIF)
    except ValueError as e:
        sys.exit(f"[error] --telomere-motif: {e}")
    if not args.skip_telomeres:
        # Without --telomere-motif, tidk finds the repeat unit from the
        # reference sequence ends; the assemblies are searched with it.
        if args.telomere_max_offset < 0:
            sys.exit(f"[error] --telomere-max-offset must be 0 or more, "
                     f"got {args.telomere_max_offset}")
        try:
            telomere_caller = resolve_telomere_caller(args.telomere_caller)
        except (RuntimeError, ValueError) as e:
            sys.exit(f"[error] --telomere-caller: {e}")
        telomere_motif, ref_telomeres = reference_telomeres(
            ref,
            Path(str(ref_outprefix) + ".ref_telomeres.tsv"),
            motif=args.telomere_motif,
            window_size=args.telomere_window,
            min_repeats=args.telomere_min_repeats,
            min_bp=args.telomere_min_bp,
            max_offset=args.telomere_max_offset,
            caller=telomere_caller,
        )
    # Read by `dnadis misjoin` for its telomere arrays, also with --skip-telomeres
    record_telomere_unit(Path(str(ref_outprefix) + ".telomere_unit.json"),
                         telomere_motif, given=bool(args.telomere_motif))
    # Write reference lengths TSV
    # Rewritten every run (cheap; lengths are in hand) so its kind column
    # follows the current nuclear-chromosome patterns; kept when unchanged.
    ref_lengths_tsv = Path(str(ref_outprefix) + ".ref_lengths.tsv")
    ref_lengths_tmp = Path(str(ref_lengths_tsv) + ".tmp")
    write_ref_lengths_tsv(ref_lengths_tmp, ref, lengths=ref_lengths_raw,
                          telomeres=ref_telomeres)
    if replace_if_changed(ref_lengths_tmp, ref_lengths_tsv):
        logger.info(f"Wrote reference lengths: {ref_lengths_tsv}")
    else:
        logger.info(f"Reference lengths TSV unchanged: {ref_lengths_tsv}")

    # --- GFF3 processing and protein extraction ---
    ref_gff3 = None
    tx2loc = {}
    tx2gene = {}
    proteins_faa = None

    if args.ref_gff3:
        filtered_ref_gff3 = Path(str(ref_outprefix) + ".ref_gff3.filtered.gff3")
        ref_gff3 = filter_gff3_by_ref(
            args.ref_gff3,
            ref_ids_raw,
            filtered_ref_gff3,
            ref_norm_to_orig=ref_norm_to_orig,
        )
        if args.synteny_mode == "protein":
            logger.info(f"Protein-anchor mode: parsing GFF3 for protein extraction (ref GFF3: {ref_gff3})")
        else:
            logger.info(f"GFF3 provided in nucleotide mode: will use for gene count statistics (ref GFF3: {ref_gff3})")

        tx2loc, tx2gene = parse_gff3_transcript_coords(ref_gff3, ref_id_map=ref_orig_to_norm)
        if not (tx2loc and tx2gene):
            if args.synteny_mode == "protein":
                raise RuntimeError(f"No transcript features found in GFF3 (mRNA/transcript with ID=...). File: {ref_gff3}")
            else:
                logger.warning("No transcript features found in GFF3 - gene count statistics will not be available")
                ref_gff3 = None

    if args.synteny_mode == "protein":
        if not ref_gff3:
            raise RuntimeError("--ref-gff3 is required for protein mode but GFF3 processing failed")
        proteins_faa = Path(str(ref_outprefix) + ".ref_proteins.fa")
        gffread_err = Path(str(ref_outprefix) + ".gffread.err")
        run_gffread_extract_proteins("gffread", ref, ref_gff3, proteins_faa, gffread_err)

    # --- Compute chr_like_minlen ---
    if args.chr_like_minlen is None:
        min_nuclear = get_min_nuclear_chrom_length(ref_lengths_norm)
        chr_like_minlen = int(min_nuclear * 0.25) if min_nuclear > 0 else 100_000
        logger.info(f"chr_like_minlen not specified, using 25% of smallest nuclear chrom: {chr_like_minlen}")
    else:
        chr_like_minlen = args.chr_like_minlen

    # --- Prepare organelle references ---
    chrC_ref_path: Optional[Path] = None
    chrM_ref_path: Optional[Path] = None
    if not args.skip_organelles:
        ref_work_dir = ref_outprefix.parent / f"{ref_outprefix.name}_classification"
        ref_work_dir.mkdir(parents=True, exist_ok=True)
        chrC_ref_path, chrM_ref_path = prepare_organelle_references(
            ref_fasta=ref,
            chrC_ref_arg=getattr(args, 'chrC_ref', None),
            chrM_ref_arg=getattr(args, 'chrM_ref', None),
            work_dir=ref_work_dir / "organelles",
            ref_norm_to_orig=ref_norm_to_orig,
            layout=args.organelle_layout,
        )

    # --- Prepare rDNA reference ---
    rdna_ref_path: Optional[Path] = None
    if not args.skip_rdna:
        rdna_ref_path = prepare_rdna_reference(args.rdna_ref)
        problem = rdna_setup_error(
            args.rdna_ref, rdna_ref_path, getattr(args, "rdna_ref_features", None),
            getattr(args, "rdna_unit_range", None), not args.skip_rdna_consensus,
        )
        if problem:
            sys.exit(f"[error] {problem}")

    logger.done("Reference preparation complete")

    return ReferenceContext(
        ref=ref,
        ref_lengths_norm=ref_lengths_norm,
        ref_orig_to_norm=ref_orig_to_norm,
        ref_norm_to_orig=ref_norm_to_orig,
        ref_ids_raw=ref_ids_raw,
        ref_gc_all=ref_gc_all,
        ref_gc_mean=ref_gc_mean,
        ref_gc_std=ref_gc_std,
        ref_gff3=ref_gff3,
        tx2loc=tx2loc,
        tx2gene=tx2gene,
        proteins_faa=proteins_faa,
        chrC_ref=chrC_ref_path,
        chrM_ref=chrM_ref_path,
        rdna_ref=rdna_ref_path,
        chr_like_minlen=chr_like_minlen,
        ref_lengths_tsv=ref_lengths_tsv,
        telomere_motif=telomere_motif,
        telomere_caller=telomere_caller,
        ref_gc_mean_whole=ref_gc_mean_whole,
        ref_gc_std_whole=ref_gc_std_whole,
    )


# ---------------------------------------------------------------------------
# Reciprocal translocation detection and resolution
# ---------------------------------------------------------------------------
def _resolve_reciprocal_translocations(
    best_ref: Dict[str, str],
    span_frac: Dict[Tuple[str, str], float],
) -> Dict[str, str]:
    """Detect reciprocal translocations and resolve with 1:1 assignment.

    When two contigs are both assigned to the same reference chromosome R1
    and their second-best reference R2 has zero assigned contigs, this is
    the signature of a reciprocal translocation.  The weaker contig (lower
    R1 span fraction) is reassigned to R2.

    After main contig resolution, fragments assigned to R1 are re-evaluated:
    if a fragment's second-best reference is R2 (now occupied by the
    reassigned main contig), the fragment is also moved to R2 so it can be
    scaffolded with the main contig.

    Only fires when exactly 2 main contigs (non-fragment-sized) compete for
    the same ref and the partner ref is empty.  Does not fire for 3+ contigs
    (likely polyploidy, not a reciprocal translocation).

    Args:
        best_ref: Dict of contig → best reference chromosome (modified copy returned).
        span_frac: Dict of (contig, ref_id) → span fraction score.

    Returns:
        New best_ref dict with reciprocal translocations resolved.
    """
    from dnadis.utils.logging_config import get_logger
    logger = get_logger("cli")

    result = dict(best_ref)

    # Group contigs by assigned ref
    ref_to_contigs: Dict[str, list] = defaultdict(list)
    for ctg, rid in result.items():
        if rid:
            ref_to_contigs[rid].append(ctg)

    # Set of all assigned refs (for checking empty partner)
    assigned_refs = set(result.values()) - {""}

    # Pre-index span_frac by contig for O(1) per-contig lookups
    span_frac_by_ctg: Dict[str, list] = defaultdict(list)
    for (q, r), sf in span_frac.items():
        span_frac_by_ctg[q].append((sf, r))

    # Find refs with 2+ contigs — candidate reciprocal translocations.
    # Sort contigs by span fraction descending to identify the top-2 "main"
    # contigs.  If the 2nd-strongest contig's partner ref is empty, it's a
    # reciprocal translocation.  Any remaining contigs are fragments.
    resolved_partners: set = set()  # Track (rid, partner_ref) pairs resolved

    for rid, contigs in list(ref_to_contigs.items()):
        if len(contigs) < 2:
            continue

        # Sort by span fraction for this ref, descending
        ranked = sorted(contigs, key=lambda c: span_frac.get((c, rid), 0.0), reverse=True)
        stronger, weaker = ranked[0], ranked[1]
        fragments = ranked[2:]  # Any additional contigs are fragments

        # Find second-best ref for both contigs
        weaker_refs = sorted(
            [(sf, r) for sf, r in span_frac_by_ctg.get(weaker, []) if r != rid],
            reverse=True,
        )
        stronger_refs = sorted(
            [(sf, r) for sf, r in span_frac_by_ctg.get(stronger, []) if r != rid],
            reverse=True,
        )
        if not weaker_refs or not stronger_refs:
            continue
        partner_frac, partner_ref = weaker_refs[0]

        # Reciprocal signature: both contigs share the same partner ref as
        # their second-best, and the stronger contig also has substantial
        # partner coverage (it carries one arm of the translocation).
        # This distinguishes reciprocal translocations from polyploidy
        # where the second-best coverage is just noise.
        stronger_partner_frac = stronger_refs[0][0]
        if stronger_refs[0][1] != partner_ref:
            continue
        # Both contigs must have meaningful partner coverage (>5% of partner ref)
        if stronger_partner_frac < 0.05 or partner_frac < 0.05:
            continue

        # Only resolve if partner ref is empty
        if partner_ref in assigned_refs:
            continue

        # Only resolve if the weaker contig has non-trivial partner coverage
        if partner_frac <= 0:
            continue

        logger.info(
            f"Reciprocal translocation: {weaker} reassigned "
            f"{rid} (frac {span_frac.get((weaker, rid), 0):.3f}) → "
            f"{partner_ref} (frac {partner_frac:.3f})"
        )
        result[weaker] = partner_ref
        assigned_refs.add(partner_ref)
        resolved_partners.add((rid, partner_ref))

        # Re-evaluate fragments: those whose second-best is partner_ref
        # should follow the reassigned main contig
        for frag in fragments:
            frag_refs = sorted(
                [(sf, r) for sf, r in span_frac_by_ctg.get(frag, []) if r != rid],
                reverse=True,
            )
            if frag_refs and frag_refs[0][1] == partner_ref:
                logger.info(
                    f"  Fragment {frag} follows → {partner_ref} "
                    f"(frac {frag_refs[0][0]:.3f})"
                )
                result[frag] = partner_ref

    return result


def _rdna_blast_all_contigs(blast_query_fasta: Path, qry: Path) -> bool:
    """Whether the phase-5 rDNA BLAST searches every contig instead of the
    non-chromosome subset the other BLAST searches use.

    Only non-chromosome contigs can become rDNA-class, but chromosome hits
    are needed twice: the consensus step (phase 14) finds no arrays without
    them in a chromosome-level assembly, which carries its arrays on
    chromosome contigs (acrocentric short arms, NOR ends), and the GC check
    of chromosome confidence leaves the arrays out (gc_excluding_rdna_arrays()).
    """
    return Path(blast_query_fasta) != Path(qry)


def _ref_gc_baselines(
    ref: Path,
    ref_gc_nuclear: Dict[str, float],
    ref_outprefix: Path,
    lengths: Optional[Dict[str, int]],
    satellite_mask: bool,
    threads: int = 1,
) -> Tuple[Optional[float], Optional[float], Optional[float], Optional[float]]:
    """Reference nuclear GC baselines: (mean, std) for chromosome confidence,
    with satellite arrays left out when ``satellite_mask`` (as the assembly
    side does; ref_gc_all, reported, stays whole-sequence), and (mean, std)
    with them kept, for contigs whose GC keeps theirs (None, None without
    masking). All None without nuclear chromosomes."""
    from dnadis.utils.logging_config import get_logger
    logger = get_logger("cli")

    if not ref_gc_nuclear:
        logger.warning("Could not compute reference GC baseline (no nuclear chromosomes found)")
        return None, None, None, None
    mean_whole = std_whole = None
    if not satellite_mask:
        mean, std = calculate_gc_stats(ref_gc_nuclear)
        logger.info(f"Reference nuclear GC: mean={mean:.3f}, std={std:.3f}")
        _warn_unusable_gc_baseline("Reference nuclear GC", ref_gc_nuclear, std)
        return mean, std, None, None
    mean_whole, std_whole = calculate_gc_stats(ref_gc_nuclear)
    logger.info(f"Reference nuclear GC with satellite arrays: mean={mean_whole:.3f}, "
                f"std={std_whole:.3f}")
    _warn_unusable_gc_baseline("Reference nuclear GC", ref_gc_nuclear, std_whole)
    masked = _ref_gc_without_satellites(ref, ref_gc_nuclear, ref_outprefix,
                                        lengths=lengths, threads=threads)
    mean, std = calculate_gc_stats(masked)
    if _masked_gc_baseline_problem(masked, std, ref_gc_nuclear, std_whole,
                                   "Reference nuclear GC"):
        return mean_whole, std_whole, mean_whole, std_whole
    logger.info(f"Reference nuclear GC: mean={mean:.3f}, std={std:.3f} "
                f"(satellite arrays left out, n={len(masked)})")
    return mean, std, mean_whole, std_whole


def _masked_gc_baseline_problem(
    masked: Dict[str, float],
    std: float,
    whole: Dict[str, float],
    std_whole: float,
    label: str,
) -> bool:
    """Whether a GC baseline with satellite arrays left out (``masked``, its
    SD ``std``) cannot replace the one with them kept (``whole``, SD
    ``std_whole``): fewer than 2 chromosomes left, or an SD below MIN_GC_STD
    (which gc_deviation() does not judge by) where the baseline with them
    has one it does. Logged when the baseline with them is usable."""
    from dnadis.classification.classifier import MIN_GC_STD
    from dnadis.utils.logging_config import get_logger

    whole_usable = len(whole) >= 2 and std_whole >= MIN_GC_STD
    if len(masked) < 2:
        reason = f"{len(masked)} chromosome(s) left after those over the cap"
    elif std < MIN_GC_STD and whole_usable:
        reason = f"std {std:.4f} is below {MIN_GC_STD}"
    else:
        return False
    if whole_usable:
        get_logger("cli").warning(f"{label} without satellite arrays: {reason}; the baseline "
                                  f"with them is used instead (contigs whose GC leaves their "
                                  f"satellites out keep that GC, so their check is looser)")
    return True


def _warn_unusable_gc_baseline(label: str, gc: Dict[str, float], std: float) -> None:
    """Warn that GC deviations against a baseline are not computed (fewer than
    2 chromosomes, or an SD below MIN_GC_STD)."""
    from dnadis.classification.classifier import MIN_GC_STD
    from dnadis.utils.logging_config import get_logger

    if len(gc) < 2 or std < MIN_GC_STD:
        get_logger("cli").warning(
            f"{label}: std {std:.4f} from {len(gc)} chromosome(s) is below {MIN_GC_STD}; "
            f"GC deviations against it are not computed")


def _ref_gc_without_satellites(
    ref: Path,
    ref_gc_nuclear: Dict[str, float],
    ref_outprefix: Path,
    lengths: Optional[Dict[str, int]] = None,
    threads: int = 1,
) -> Dict[str, float]:
    """GC of the reference nuclear chromosomes with satellite arrays left out,
    for the baseline of contigs compared with their satellites masked.

    Chromosomes with more than MAX_GC_MASKED_FRAC in arrays are left out of
    the result (their GC keeps the arrays, so it does not belong in this
    baseline); chromosomes without arrays keep their whole-sequence GC. The
    spans are cached in ``<ref_outprefix>.ref_satellites.bed``, the result in
    ``<ref_outprefix>.ref_gc_ex_satellites.json``, both reused while the
    reference and the detection are unchanged. ``lengths``: the reference
    sequence lengths, read from ``ref`` when not given."""
    from dnadis.detection.rdna_consensus import MAX_GC_MASKED_FRAC
    from dnadis.detection.satellites import (
        combine_gc_mask_spans,
        satellite_cache_record,
        satellite_spans,
    )
    from dnadis.utils.logging_config import get_logger
    from dnadis.utils.sequence_utils import calculate_gc_content_excluding, read_fasta_lengths
    logger = get_logger("cli")

    names = set(ref_gc_nuclear)
    gc_cache = Path(str(ref_outprefix) + ".ref_gc_ex_satellites.json")
    # format 2: chromosomes over the cap are listed apart ("capped")
    record = {**satellite_cache_record(ref), "names": sorted(names),
              "max_masked_frac": MAX_GC_MASKED_FRAC, "format": 2}
    try:
        cached = json.loads(gc_cache.read_text())
        if (isinstance(cached, dict) and cached.get("record") == record
                and set(cached["gc"]) | set(cached["capped"]) == names):
            gc = {c: float(g) for c, g in cached["gc"].items()}
            logger.info(f"Reusing cached reference GC without satellite arrays: {gc_cache}")
            return gc
    except (OSError, ValueError, TypeError, KeyError, AttributeError):
        pass  # missing or damaged: recomputed

    sat = satellite_spans(ref, names, Path(str(ref_outprefix) + ".ref_satellites.bed"),
                          threads=threads)
    if lengths is None:
        lengths = read_fasta_lengths(ref)
    spans = combine_gc_mask_spans(sat, lengths=lengths, max_masked_frac=MAX_GC_MASKED_FRAC)
    capped = sorted(set(sat) - set(spans))
    for name in capped:
        bp = merge_intervals(sat[name])[1]
        logger.info(f"Reference {name}: {bp:,} of {lengths.get(name, 0):,} bp in satellite "
                    f"arrays, over {MAX_GC_MASKED_FRAC:.0%}; left out of the baseline "
                    f"without satellites")
    masked = calculate_gc_content_excluding(ref, spans) if spans else {}
    for name in sorted(masked):
        bp = sum(e - s for s, e in spans[name])
        logger.info(f"Reference {name} GC without {bp:,} bp of satellite arrays: "
                    f"{masked[name]:.4f} (whole {ref_gc_nuclear[name]:.4f})")
    out = {c: masked.get(c, g) for c, g in ref_gc_nuclear.items() if c not in capped}
    try:
        tmp = Path(f"{gc_cache}.{os.getpid()}.tmp")
        tmp.write_text(json.dumps({"record": record, "gc": out, "capped": capped}, indent=1))
        tmp.replace(gc_cache)
    except OSError as e:
        logger.warning(f"Could not cache reference GC without satellite arrays ({e})")
    return out


class AssemblyGc(NamedTuple):
    """GC for the assembly-baseline deviations (_gc_without_rdna_arrays())."""
    gc_ex: Dict[str, float]          # contig -> GC without its masked arrays
    sat_masked: Optional[Set[str]]   # contigs whose GC leaves satellites out (None: off)
    mean: Optional[float]            # chromosome baseline, arrays left out (whole_mean
                                     # when that cannot judge: _masked_gc_baseline_problem())
    std: Optional[float]
    whole_mean: Optional[float]      # chromosome baseline with satellites kept,
    whole_std: Optional[float]       # for contigs compared with satellites in


def _gc_without_rdna_arrays(
    qry: Path,
    qry_gc: Dict[str, float],
    qry_lengths: Dict[str, int],
    rdna_hit_intervals: Dict[str, list],
    contigs: Set[str],
    chromosome_contigs: Set[str],
    max_gap: int,
    fallback_mean: Optional[float],
    fallback_std: Optional[float],
    satellite_cache: Optional[Path] = None,
    threads: int = 1,
    fallback_whole_mean: Optional[float] = None,
    fallback_whole_std: Optional[float] = None,
) -> AssemblyGc:
    """GC of ``contigs`` outside their rDNA and satellite arrays, and the
    assembly baselines.

    A large 45S array (GC ~0.55) or satellite array (a maize knob, AT-rich)
    can move a chromosome's GC several SDs from the mean.  Satellite arrays
    are found (detection/satellites.py) only with ``satellite_cache`` set
    (their spans are cached there).  A contig more than MAX_GC_MASKED_FRAC in rDNA and satellite
    arrays together keeps only its rDNA arrays out, or whole-contig GC if
    those alone are over it.

    Two chromosome baselines (over ``chromosome_contigs``) are returned, so
    each contig is compared with like: ``mean``/``std`` leave both kinds of
    array out, for the contigs in ``sat_masked``; ``whole_mean``/
    ``whole_std`` leave only rDNA arrays out (the baseline before satellites
    were masked), for every other contig, whose GC keeps its satellites.
    ``mean``/``std`` are taken over the chromosomes in ``sat_masked``, so a
    chromosome over the cap does not bring its satellites into it; with
    fewer than 2 of them, or an SD below MIN_GC_STD where the other has one
    above, they are ``whole_mean``/``whole_std`` (logged), while the contigs
    in ``sat_masked`` keep their satellite-free GC.  Without satellite masking both are the same.  With
    no chromosome contigs the baselines fall back to the given (reference)
    values: ``fallback_mean``/``fallback_std`` and, for ``whole_*``,
    ``fallback_whole_mean``/``fallback_whole_std`` (the reference with
    satellites kept; the former when not given).
    """
    from dnadis.detection.rdna_consensus import (
        MAX_GC_MASKED_FRAC,
        gc_excluding_rdna_arrays,
        rdna_gc_mask_spans,
    )
    from dnadis.detection.satellites import combine_gc_mask_spans, satellite_spans
    from dnadis.utils.logging_config import get_logger
    logger = get_logger("cli")

    rdna = rdna_gc_mask_spans(rdna_hit_intervals, contigs, qry_lengths, max_gap,
                              max_masked_frac=1.0)
    rdna_only = combine_gc_mask_spans(rdna, lengths=qry_lengths,
                                      max_masked_frac=MAX_GC_MASKED_FRAC)
    sat = (satellite_spans(qry, contigs, satellite_cache, threads=threads)
           if satellite_cache is not None else {})
    both = combine_gc_mask_spans(rdna, sat, lengths=qry_lengths,
                                 max_masked_frac=MAX_GC_MASKED_FRAC)
    # Over the cap together: keep the rDNA mask the contig had on its own
    spans = {**rdna_only, **both}
    sat_masked: Optional[Set[str]] = None
    if satellite_cache is not None:
        sat_masked = {c for c in contigs if c in both or not sat.get(c)}
        for c in sorted(c for c in sat if c in contigs and c not in both):
            n_rdna = merge_intervals(rdna.get(c, []))[1]
            n_sat = merge_intervals(sat[c])[1]
            kept = "only rDNA arrays left out" if c in rdna_only else "whole-contig GC kept"
            logger.info(f"{c}: {n_rdna:,} bp of rDNA and {n_sat:,} bp of satellite arrays "
                        f"in {qry_lengths.get(c, 0):,} bp, over {MAX_GC_MASKED_FRAC:.0%}; "
                        f"{kept}")
    gc_ex = gc_excluding_rdna_arrays(qry, spans)
    for contig in sorted(gc_ex):
        n_rdna = merge_intervals(rdna.get(contig, []))[1]
        n_sat = merge_intervals(sat.get(contig, []))[1] if contig in both else 0
        logger.info(
            f"GC of {contig} without {n_rdna:,} bp of rDNA and {n_sat:,} bp of satellite "
            f"arrays: {gc_ex[contig]:.4f} (whole contig {qry_gc.get(contig, float('nan')):.4f})"
        )

    asm_gc_nuclear = {c: gc_ex.get(c, g) for c, g in qry_gc.items() if c in chromosome_contigs}
    if not asm_gc_nuclear:
        logger.warning("No chromosome contigs for assembly GC baseline, using reference GC")
        if fallback_whole_std is None:
            fallback_whole_mean, fallback_whole_std = fallback_mean, fallback_std
        return AssemblyGc(gc_ex, sat_masked, fallback_mean, fallback_std,
                          fallback_whole_mean, fallback_whole_std)
    if satellite_cache is None:
        mean, std = calculate_gc_stats(asm_gc_nuclear)
        logger.info(f"Assembly chromosome GC (rDNA arrays left out): mean={mean:.3f}, "
                    f"std={std:.3f} (n={len(asm_gc_nuclear)})")
        _warn_unusable_gc_baseline("Assembly chromosome GC", asm_gc_nuclear, std)
        return AssemblyGc(gc_ex, None, mean, std, mean, std)
    # Chromosomes over the cap keep their satellites: not in this baseline
    masked_nuclear = {c: g for c, g in asm_gc_nuclear.items() if c in (sat_masked or ())}
    mean, std = calculate_gc_stats(masked_nuclear)
    # The baseline for contigs compared with their satellites in: rDNA arrays
    # left out only (a second pass, only for chromosomes with both kinds)
    redo = {c: rdna_only[c] for c in chromosome_contigs
            if c in rdna_only and spans.get(c) != rdna_only[c]}
    gc_rdna = gc_excluding_rdna_arrays(qry, redo) if redo else {}
    whole_nuclear = {
        c: gc_rdna.get(c, gc_ex.get(c, g) if spans.get(c) == rdna_only.get(c) else g)
        for c, g in qry_gc.items() if c in chromosome_contigs
    }
    whole_mean, whole_std = calculate_gc_stats(whole_nuclear)
    logger.info(f"Assembly chromosome GC (rDNA arrays left out, satellites kept): "
                f"mean={whole_mean:.3f}, std={whole_std:.3f}")
    _warn_unusable_gc_baseline("Assembly chromosome GC", whole_nuclear, whole_std)
    if _masked_gc_baseline_problem(masked_nuclear, std, whole_nuclear, whole_std,
                                   "Assembly chromosome GC"):
        return AssemblyGc(gc_ex, sat_masked, whole_mean, whole_std, whole_mean, whole_std)
    logger.info(f"Assembly chromosome GC (rDNA and satellite arrays left out): "
                f"mean={mean:.3f}, std={std:.3f} (n={len(masked_nuclear)})")
    return AssemblyGc(gc_ex, sat_masked, mean, std, whole_mean, whole_std)


# ---------------------------------------------------------------------------
# run_assembly: per-assembly analysis pipeline
# ---------------------------------------------------------------------------
def _chromosomal_orientations(
    classifications: List[ContigClassification],
    contig_orientations: Dict[str, bool],
) -> None:
    """Keep the orientations (phase 10) of chromosome contigs only
    (``chrom_assigned``, ``chrom_fragment``), in *contig_orientations* and
    each classification's ``reversed``: phase 10 orients every contig with a
    reference assignment, and contigs classified otherwise since (copies,
    rDNA, debris) stay as assembled."""
    from dnadis.output.comparison import CHROMOSOMAL_CLASSES
    from dnadis.utils.logging_config import get_logger
    logger = get_logger("cli")
    for clf in classifications:
        if clf.classification not in CHROMOSOMAL_CLASSES:
            contig_orientations.pop(clf.original_name, None)
            clf.reversed = False
        else:
            clf.reversed = contig_orientations.get(clf.original_name, False)
    n = sum(1 for v in contig_orientations.values() if v)
    logger.info(f"{n} chromosome contig(s) written reverse-complemented to the reference strand")


def run_assembly(
    args,
    ref_ctx: ReferenceContext,
    qry: Path,
    assembly_name: str,
    reads: Optional[Path],
    outprefix: Path,
    executor=None,
    cluster_config=None,
    sister_calls: Optional[Dict[str, "SisterCall"]] = None,
) -> AssemblyResult:
    """Run the full analysis pipeline for a single query assembly.

    See :func:`_run_assembly_phases` for the arguments.  Jobs submitted in
    one phase and collected in a later one (read depth) are cancelled when
    the assembly fails before collecting them, so a failed assembly does not
    keep a SLURM job running while other assemblies continue.
    """
    in_flight: list = []
    try:
        return _run_assembly_phases(
            args, ref_ctx, qry, assembly_name, reads, outprefix,
            executor=executor, cluster_config=cluster_config,
            sister_calls=sister_calls, in_flight=in_flight,
        )
    except BaseException:
        for fut in in_flight:
            if not fut.done():
                fut.cancel()
        raise


def _reference_homology_contigs(
    contigs, already_classified: Set[str], best_ref: Dict[str, str],
) -> Set[str]:
    """Contigs for the phase 8 reference homology alignment.

    Contigs that passed the synteny gate (a best_ref) are chrom_fragment or
    chrom_debris whatever their reference coverage there (the decision tree
    takes them before this evidence), so they are left out.
    """
    return {c for c in contigs if c not in already_classified and not best_ref.get(c)}


def _collect_reference_homology(future) -> Tuple[Set[str], Set[str], Dict]:
    """Result of the phase 8 job, or no evidence when it failed.

    A job stopped for wall time or memory leaves the contigs without
    reference-homology evidence (unclassified) rather than failing the assembly.
    """
    try:
        return future.result()
    except Exception as e:
        from dnadis.utils.logging_config import get_logger
        get_logger("cli").warning(
            f"Reference homology alignment failed; continuing without its evidence: {e}")
        return set(), set(), {}


def _raise_if_failed(future) -> None:
    """Re-raise the error of a finished background job without waiting."""
    if future is not None and future.done():
        future.result()


def no_haplotype_alignment_reason(mode: str, split: Optional[bool]) -> str:
    """Why an assembly holding both haplotypes has no per-haplotype alignment
    (*split*: ``read_depth.reads_split_by_haplotype()``).  Its heterozygosity
    is then left empty: where both copies are assembled, each haplotype's
    reads land on their own copy, whatever their MAPQ."""
    if mode == "off":
        return "--haplotype-alignment off"
    if mode == "auto" and split is False:
        return ("its reads place uniquely (MAPQ >= 20), so --haplotype-alignment auto "
                "made none; --haplotype-alignment on makes it")
    if mode == "auto" and split is None:
        return "read MAPQ not measured (see phase 2); --haplotype-alignment on makes it"
    return "the per-haplotype alignment failed (see phase 2)"


# Read mapping preset for the chrM graph, by --reads-type
_ORGANELLE_GRAPH_PRESETS = {"lrhq": "lr:hq", "r9": "map-ont", "sr": "sr"}
# Min read alignment (bp) counted toward chrM node depth for short reads
# (long reads: GraphSettings.min_aln, 1 kb)
_ORGANELLE_GRAPH_SR_MIN_ALN = 100


def _master_circle_reads(reads, skip_depth: bool, alignment: Optional[Path]):
    """The read alignment for the chrM master circle and whether a
    read-supported circle is expected: (bam, reads_expected).

    With --skip-depth this run made no alignment, so only aligned --reads
    given as input count (an aligned_reads.sorted.bam an earlier run left
    may not match the assembly), and none is expected."""
    depth_ran = bool(reads) and not skip_depth
    if depth_ran or (alignment is not None and alignment == reads):
        return alignment, depth_ran
    return None, depth_ran


def _organelle_graph_spec(cluster_config):
    from dnadis.utils.resource_estimation import estimate_organelle_graph_resources
    return estimate_organelle_graph_resources(cluster_config)


def _attach_master_circle(
    args, calls: OrganelleCalls, classifications, qry: Path, ref_ctx: ReferenceContext,
    work_dir: Path, outprefix: Path, circular: Set[str], alignment: Optional[Path],
    have_reads: bool, executor, resource_spec,
) -> None:
    """--chrM-master-circle auto: build the chrM circle from every chrM
    contig and attach it to the chrM call (organelle_graph.py). Optional:
    on any failure the call stays as it was."""
    from dnadis.utils.logging_config import get_logger
    logger = get_logger("cli")
    from dnadis.classification.classifier import apply_master_circle
    from dnadis.detection.organelle import _read_selected_sequences
    from dnadis.detection.organelle_graph import (
        GraphSettings, build_master_circle, master_circle_inputs, no_circle_reason,
    )

    picked = master_circle_inputs(calls, classifications, "chrM", args.chrM_circle_min_ratio)
    if picked is None:
        logger.info("chrM master circle: not built (no partial set, and no complete chrM "
                    f"contig longer than {args.chrM_circle_min_ratio} x the reference)")
        return
    carrier, inputs = picked
    # the call itself: the complete contig, or every partial set member
    core = set(calls.partial.get("chrM", [])) | {carrier}
    try:
        refs = read_fasta_sequences(ref_ctx.chrM_ref)
        if not refs:
            raise ValueError(f"no sequence in {ref_ctx.chrM_ref}")
        ref_name = calls.ref_name.get("chrM", "chrM")
        ref = {ref_name: refs[ref_name]} if ref_name in refs else dict([next(iter(refs.items()))])
        chrC = [calls.chrC_contig] if calls.chrC_contig else list(calls.partial.get("chrC", []))
        seqs = _read_selected_sequences(qry, set(inputs) | set(chrC))
        missing = sorted(set(inputs) - set(seqs))
        if missing:
            raise ValueError(f"chrM contigs not in {qry}: {', '.join(missing)}")
        decoy = {f"decoy_{c}": seqs[c] for c in chrC if c in seqs}
        if not decoy and ref_ctx.chrC_ref:
            decoy = {f"decoy_{n}": s for n, s in read_fasta_sequences(ref_ctx.chrC_ref).items()}
        total = sum(len(seqs[c]) for c in inputs)
        ref_len = len(next(iter(ref.values())))
        if total > args.chrM_circle_max_input_ratio * ref_len:
            logger.info(f"chrM master circle: not built ({len(inputs)} chrM contigs, {total:,} bp, "
                        f"over --chrM-circle-max-input-ratio {args.chrM_circle_max_input_ratio} "
                        f"x the reference's {ref_len:,} bp)")
            return
        logger.info(f"chrM master circle: {len(inputs)} chrM contigs "
                    f"({total:,} bp), reads "
                    f"{'from ' + str(alignment) if alignment else 'none'}")
        settings = GraphSettings(k=args.organelle_graph_k, max_div=args.organelle_repeat_max_div)
        if args.reads_type == "sr":
            # short reads: depth from their own alignments, no 1 kb minimum
            settings.min_aln = _ORGANELLE_GRAPH_SR_MIN_ALN
        circle = executor.submit(
            build_master_circle,
            "chrM", {c: seqs[c] for c in inputs}, set(circular) & set(inputs), ref,
            work_dir / "organelle_graph",
            threads=max(1, getattr(resource_spec, "cores", 0) or args.threads),
            settings=settings,
            bam=alignment, decoy=decoy,
            read_preset=_ORGANELLE_GRAPH_PRESETS.get(args.reads_type, "map-ont"),
            tables_prefix=outprefix, reads_expected=have_reads,
            core=core, bam_reference=qry,
            resource_spec=resource_spec,
        ).result()
    except Exception as e:  # optional: the contigs stay as called
        logger.warning(f"chrM master circle failed: {e}")
        return
    if circle is None:
        why = no_circle_reason(work_dir / "organelle_graph", "chrM")
        logger.warning(f"chrM master circle: none built ({why or 'see the job log'}); "
                       f"the chrM call stays as assembled")
        return
    apply_master_circle(classifications, calls, "chrM", carrier, circle, ref_len)
    logger.done(f"chrM master circle: {len(circle.sequence):,} bp from {len(inputs)} contigs, "
                f"attached to {carrier} ({circle.summary()})")


def heterozygosity_job(use_cluster: bool, cluster_config, threads: int):
    """Resource request and process count of the heterozygosity estimate:
    the job's cores with ``--cluster``, else ``--threads``."""
    if not use_cluster:
        return None, threads
    from dnadis.utils.resource_estimation import estimate_heterozygosity_resources
    spec = estimate_heterozygosity_resources(cluster_config)
    return spec, spec.cores


def _resolve_contig_sets(args, assembly_name: str, qry_lengths: Dict[str, int]):
    """The ``--contig-sets`` assignment of an assembly (``ContigSets``), or None.

    In a ``dnadis scaffold`` run of a broken or edited FASTA, the sets of the
    input contigs are carried to its sequences through its AGP.
    """
    from dnadis.utils import contig_sets as cs

    spec = cs.spec_for(getattr(args, "contig_sets", None), assembly_name)
    if not spec:
        return None
    agp = (getattr(args, "scaffold_break_agps", None) or {}).get(assembly_name)
    sets = cs.resolve(
        spec, qry_lengths,
        getattr(args, "haplotype_pattern", DEFAULT_HAPLOTYPE_PATTERN),
        agp=Path(agp) if agp else None,
    )
    if sets is not None:
        cs.log_summary(sets, qry_lengths)
    return sets


def _copy_test_partitions(
    contig_sets, chromosome_contigs: Set[str], candidates: Set[str],
) -> List[Tuple[str, Set[str], Set[str]]]:
    """(work subfolder, chromosome contigs, candidates) of each own-assembly
    copy test (phase 6): one over every contig without contig sets; with
    them, one per set (its candidates against its chromosome contigs) and one
    for the candidates of no set, or of a set without chromosome contigs,
    against every chromosome contig."""
    if contig_sets is None:
        return [("", chromosome_contigs, candidates)]
    out = []
    unset = {c for c in candidates if contig_sets.get(c) is None}
    orphan_sets = []
    for i, label in enumerate(contig_sets.labels, start=1):
        cands = {c for c in candidates if contig_sets.get(c) == label}
        if not cands:
            continue
        chrs = {c for c in chromosome_contigs if contig_sets.get(c) == label}
        if chrs:
            out.append((f"set_{i}", chrs, cands))
        else:
            unset |= cands
            orphan_sets.append(f"{label} ({len(cands)})")
    if orphan_sets:
        from dnadis.utils.logging_config import get_logger
        get_logger("cli").info(
            "Contig sets without chromosome contigs, tested against every "
            "chromosome contig: " + ", ".join(orphan_sets))
    if unset:
        out.append(("no_set", chromosome_contigs, unset))
    return out


def _run_assembly_phases(
    args,
    ref_ctx: ReferenceContext,
    qry: Path,
    assembly_name: str,
    reads: Optional[Path],
    outprefix: Path,
    executor=None,
    cluster_config=None,
    sister_calls: Optional[Dict[str, "SisterCall"]] = None,
    in_flight: Optional[list] = None,
) -> AssemblyResult:
    """Run the phases of :func:`run_assembly`.

    Performs synteny analysis, detection (organelle, rDNA, debris,
    cobiont), classification, optional read depth and rDNA consensus,
    scaffolding, and output generation.

    Args:
        args: Parsed command-line arguments (thresholds, tool paths, flags).
        ref_ctx: Shared reference context from :func:`prepare_reference`.
        qry: Path to the query assembly FASTA.
        assembly_name: Short name for this assembly (used in logs/plots).
        reads: Path to reads for depth analysis, or ``None``.
        outprefix: Output prefix for this assembly's files.
        sister_calls: Second-pass calls from sister-assembly anchoring
            (original contig name -> :class:`SisterCall`).  Calls that change
            an assignment replace the reference assignment after the synteny
            gate; all calls are recorded on the contigs' classifications.
        in_flight: Receives futures submitted in one phase and collected in
            a later one, for :func:`run_assembly` to cancel on failure.

    Returns:
        :class:`AssemblyResult` summarizing the assembly's classification.
    """
    from dnadis.utils.logging_config import (
        get_logger, set_assembly_context, begin_phase_timing, end_phase_timing,
    )
    logger = get_logger("cli")
    set_assembly_context(assembly_name)
    pipeline_start = time.monotonic()
    begin_phase_timing()

    # --- Unpack reference context into local variables ---
    # This keeps the rest of the function identical to the original main().
    ref = ref_ctx.ref
    ref_lengths_norm = ref_ctx.ref_lengths_norm
    ref_orig_to_norm = ref_ctx.ref_orig_to_norm
    ref_norm_to_orig = ref_ctx.ref_norm_to_orig
    ref_ids_raw = ref_ctx.ref_ids_raw
    ref_gc_all = ref_ctx.ref_gc_all
    ref_gc_mean = ref_ctx.ref_gc_mean
    ref_gc_std = ref_ctx.ref_gc_std
    ref_gc_mean_whole = getattr(ref_ctx, "ref_gc_mean_whole", None)
    ref_gc_std_whole = getattr(ref_ctx, "ref_gc_std_whole", None)
    ref_gff3 = ref_ctx.ref_gff3
    tx2loc = ref_ctx.tx2loc
    tx2gene = ref_ctx.tx2gene
    proteins_faa = ref_ctx.proteins_faa
    chr_like_minlen = ref_ctx.chr_like_minlen
    ref_lengths_tsv = ref_ctx.ref_lengths_tsv
    ref_lengths = ref_lengths_norm

    # --- Phase 1: Reading query FASTA ---
    logger.phase("Phase 1: Reading query assembly")

    # Create output directory if it doesn't exist
    out_dir = outprefix.parent
    if out_dir and not out_dir.exists():
        try:
            out_dir.mkdir(parents=True, exist_ok=True)
            logger.info(f"Created output directory: {out_dir}")
        except PermissionError as e:
            sys.exit(f"[error] Cannot create output directory {out_dir}: {e}")
        except OSError as e:
            sys.exit(f"[error] Failed to create output directory {out_dir}: {e}")

    # Work directory for intermediate files
    work_dir = outprefix.parent / f"{outprefix.name}_classification"
    work_dir.mkdir(parents=True, exist_ok=True)

    qry_lengths = read_fasta_lengths(qry)
    logger.info(f"Query contigs: {len(qry_lengths)}")
    # Both haplotypes in one FASTA (contig names): read evidence then comes
    # from reads aligned to each haplotype separately (phase 2).
    from dnadis.utils.haplotypes import haplotype_groups
    hap_groups = haplotype_groups(
        qry_lengths, getattr(args, "haplotype_pattern", DEFAULT_HAPLOTYPE_PATTERN))
    hap_mode = getattr(args, "haplotype_alignment", "off")
    if hap_groups:
        logger.info("Haplotypes in the assembly (contig names): " + ", ".join(
            f"{g} {len(n)} contigs" for g, n in hap_groups.items()))
    contig_sets = _resolve_contig_sets(args, assembly_name, qry_lengths)

    # Scaffold gaps (N runs) inside the input sequences
    qry_gaps = scan_fasta_gaps(qry)
    gaps_bed = Path(str(outprefix) + ".gaps.bed")
    if qry_gaps:
        with open(gaps_bed, "w") as fh:
            for contig, runs in qry_gaps.items():
                for start, end in runs:
                    fh.write(f"{contig}\t{start}\t{end}\n")
        n_gaps = sum(len(r) for r in qry_gaps.values())
        gap_bp = sum(e - s for r in qry_gaps.values() for s, e in r)
        logger.info(
            f"Scaffold gaps: {n_gaps} in {len(qry_gaps)} sequence(s), {gap_bp:,} bp: {gaps_bed}"
        )
    elif gaps_bed.exists():
        gaps_bed.unlink()

    # GC content cache paths (per-assembly)
    gc_content_tsv = Path(str(outprefix) + ".gc_content.tsv")
    gc_content_metadata = Path(str(outprefix) + ".gc_content.metadata.json")

    # Compute or load cached GC content for reference and query
    if check_gc_cache(gc_content_tsv, gc_content_metadata, ref, qry):
        logger.info(f"Reusing cached GC content: {gc_content_tsv}")
        _ref_gc_cached, qry_gc = read_gc_content_tsv(gc_content_tsv)
    else:
        logger.info("Computing GC content for query sequences")
        qry_gc = calculate_gc_content_fasta(qry)
        write_gc_content_tsv(gc_content_tsv, gc_content_metadata, ref_gc_all, qry_gc, ref, qry)
        logger.info(f"Cached GC content: {gc_content_tsv}")

    # --- Per-assembly output paths ---
    segments_tsv = Path(str(outprefix) + ".segments.tsv")
    chain_summary_tsv = Path(str(outprefix) + ".evidence_summary.tsv")
    macro_blocks_tsv = Path(str(outprefix) + ".macro_blocks.tsv")

    # minimap2 QA outputs
    paf_gz = Path(str(outprefix) + ".all_vs_ref.paf.gz")
    err_log = Path(str(outprefix) + ".alignment.err")

    # miniprot outputs
    miniprot_paf_gz = Path(str(outprefix) + ".miniprot.paf.gz")
    miniprot_err = Path(str(outprefix) + ".miniprot.err")

    # --- Executor setup ---
    # Import here to avoid circular imports at module level
    from dnadis.utils.distributed import LocalExecutor, LocalFuture, ResourceSpec
    if executor is None:
        executor = LocalExecutor()
    use_cluster = cluster_config is not None and cluster_config.enabled

    # Helper: choose thread count for a submitted job
    def _job_threads(spec: ResourceSpec) -> int:
        """Return thread count: spec.cores in cluster mode, args.threads locally."""
        return spec.cores if use_cluster else args.threads

    # --- Phase 2: Read depth analysis (optional) ---
    # Read alignment needs only the assembly, so it starts first.  With
    # --cluster the job runs beside synteny and the detection phases; its
    # result is collected before classification.
    depth_future = None
    if reads and not args.skip_depth:
        logger.phase("Phase 2: Read depth analysis")
        from dnadis.analysis.read_depth import calculate_depth_metrics

        if use_cluster:
            from dnadis.utils.resource_estimation import estimate_depth_resources
            depth_spec = estimate_depth_resources(
                reads, qry, cluster_config,
                haplotypes=len(hap_groups) if hap_groups and hap_mode != "off" else 0)
        else:
            depth_spec = ResourceSpec()

        depth_future = executor.submit(
            calculate_depth_metrics,
            reads=reads,
            assembly=qry,
            contig_lengths=qry_lengths,
            work_dir=work_dir / "read_depth",
            threads=_job_threads(depth_spec),
            reads_type=args.reads_type,
            window_size=args.depth_window_size,
            target_coverage=args.depth_target_coverage if args.depth_target_coverage > 0 else None,
            # Kept until the copy classes have been tested with reads at the
            # bases where the copies differ (phase 12); removed then unless
            # --keep-depth-bam.
            keep_bam=True,
            sampling=args.depth_sampling,
            fast_chaining=args.depth_fast_chaining,
            haplotype_alignment=hap_mode,
            haplotype_pattern=getattr(args, "haplotype_pattern", DEFAULT_HAPLOTYPE_PATTERN),
            resource_spec=depth_spec if use_cluster else None,
        )
        if use_cluster:
            if in_flight is not None:
                in_flight.append(depth_future)
        else:
            # The local executor runs the step at submit and holds any error,
            # Ctrl-C included, until result(): raise it now, not at phase 12.
            depth_future.result()
    elif reads:
        logger.info("Phase 2: Skipping depth analysis (--skip-depth)")
    else:
        logger.info("Phase 2: Skipping depth analysis (no --reads)")

    # --- Phase 3: Synteny analysis (protein or nucleotide) ---
    if use_cluster:
        from dnadis.utils.resource_estimation import estimate_synteny_resources
        synteny_spec = estimate_synteny_resources(ref, qry, args.synteny_mode, cluster_config)
    else:
        synteny_spec = ResourceSpec()

    if args.synteny_mode == "protein":
        logger.phase("Phase 3: Protein-anchor synteny analysis")

        if output_is_current(miniprot_paf_gz, qry, proteins_faa):
            logger.info(f"Reusing cached miniprot PAF: {miniprot_paf_gz}")
            synteny_future = LocalFuture(lambda: None)
        else:
            synteny_future = executor.submit(
                run_miniprot,
                args.miniprot, qry, proteins_faa, miniprot_paf_gz,
                _job_threads(synteny_spec), args.miniprot_args, miniprot_err,
                resource_spec=synteny_spec if use_cluster else None,
            )
        synteny_future.result()  # block until alignment completes
        if not file_exists_and_valid(miniprot_paf_gz):
            raise RuntimeError(f"Synteny alignment did not produce output: {miniprot_paf_gz}")

        ev = parse_miniprot_synteny_evidence_and_segments(
            miniprot_paf_gz=miniprot_paf_gz,
            contig_lengths=qry_lengths,
            tx2loc=tx2loc,
            tx2gene=tx2gene,
            assign_minlen=args.assign_minlen_protein,
            assign_minmapq=args.assign_minmapq,
            chain_q_gap=args.chain_q_gap,
            chain_r_gap=args.chain_r_gap,
            chain_diag_slop=args.chain_diag_slop,
            assign_min_ident=args.assign_min_ident,
            assign_chain_topk=args.assign_chain_topk,
            assign_chain_score=args.assign_chain_score,
            assign_chain_min_bp=args.assign_chain_min_bp,
            assign_ref_score=args.assign_ref_score,
        )
    else:  # nucleotide mode
        logger.phase("Phase 3: Nucleotide synteny analysis (whole-genome alignment)")
        logger.info("Running minimap2 with permissive chaining for chromosome-scale structural analysis")
        logger.info("Note: Nucleotide mode is optimized for within-species or closely related genomes. "
                    "For highly divergent species, protein mode may provide more reliable assignments.")

        synteny_opts = synteny_minimap2_options(
            args.preset, args.kmer, args.window, permissive=True,
        )
        if synteny_paf_is_current(paf_gz, ref, qry, synteny_opts):
            logger.info(f"Reusing cached minimap2 PAF: {paf_gz}")
            synteny_future = LocalFuture(lambda: None)
        else:
            synteny_future = executor.submit(
                run_minimap2_synteny,
                ref, qry, paf_gz, _job_threads(synteny_spec),
                args.preset, args.kmer, args.window, err_log,
                permissive=True,
                resource_spec=synteny_spec if use_cluster else None,
            )
        synteny_future.result()  # block until alignment completes
        if not file_exists_and_valid(paf_gz):
            raise RuntimeError(f"Synteny alignment did not produce output: {paf_gz}")

        ev = parse_paf_chain_evidence_and_segments(
            paf_gz_path=paf_gz,
            contig_lengths=qry_lengths,
            assign_minlen=args.assign_minlen,
            assign_minmapq=args.assign_minmapq,
            assign_tp=args.assign_tp,
            chain_q_gap=args.chain_q_gap,
            chain_r_gap=args.chain_r_gap,
            chain_diag_slop=args.chain_diag_slop,
            assign_min_ident=args.assign_min_ident,
            assign_chain_topk=args.assign_chain_topk,
            assign_chain_score=args.assign_chain_score,
            assign_chain_min_bp=args.assign_chain_min_bp,
            assign_ref_score=args.assign_ref_score,
            ref_id_map=ref_orig_to_norm,
        )

    # --- Synteny gates: filter weak assignments ---
    seg_count, span_bp = build_segment_support_from_rows(ev.chain_segments_rows)

    # Set min_segments based on synteny mode:
    # - Protein mode: use configurable --miniprot-min-segments (default 5)
    # - Nucleotide mode: always 1 (perfect alignments often produce single continuous matches)
    if args.synteny_mode == "protein":
        min_segments = args.miniprot_min_segments
        min_genes = args.miniprot_min_genes
    else:  # nucleotide mode
        min_segments = 1
        min_genes = 0  # Gene count not required in nucleotide mode

    def _passes_gate(
        q: str,
        ref_id: str,
        clen: int,
        min_seg: int,
        min_synteny_span: int,
        min_span_frac: float,
        min_gen: int,
    ) -> tuple[bool, int, int, float, int]:
        key = (q, ref_id)
        nseg = int(seg_count.get(key, 0) or 0)
        spbp = int(span_bp.get(key, 0) or 0)
        spfrac = (spbp / clen) if clen > 0 else 0.0
        ngen = int(ev.qr_gene_count.get(key, 0) or 0)

        # Gate: contig must meet all thresholds to be assigned
        ok = (nseg >= min_seg) and (spbp >= min_synteny_span) and (spfrac >= min_span_frac) and (ngen >= min_gen)
        return ok, nseg, spbp, spfrac, ngen

    # Gate-aware reranking over candidate refs
    # Make mutable copies for reranking
    best_ref = dict(ev.best_ref)
    best_score = dict(ev.best_score)
    best_bp = dict(ev.best_bp)
    second_ref = dict(ev.second_ref)
    second_score = dict(ev.second_score)
    second_bp = dict(ev.second_bp)

    n_demoted = 0
    n_switched = 0
    n_no_candidates = 0  # Contigs with no alignment candidates
    qr_ref_score = ev.qr_weight_all if args.assign_ref_score == "all" else ev.qr_score_topk

    # Use reference span fraction for candidate ranking when ref lengths are
    # available.  Matches the primary assignment in chain parsing, including
    # the organelle exclusion (see chain_parsing._chains_to_evidence_and_segments
    # for rationale).
    qr_span_frac: Dict[Tuple[str, str], float] = {}
    if ev.qr_ref_span_bp and ref_lengths:
        for (q, rid), ref_span in ev.qr_ref_span_bp.items():
            if not is_nuclear_chromosome(rid):
                continue
            rlen = ref_lengths.get(rid, 0)
            if rlen > 0:
                qr_span_frac[(q, rid)] = ref_span / rlen
    if qr_span_frac:
        ranking_score = qr_span_frac
    else:
        ranking_score = {
            k: v for k, v in qr_ref_score.items()
            if is_nuclear_chromosome(k[1])
        }

    candidates_by_contig = defaultdict(list)
    for (q, ref_id), sc in ranking_score.items():
        if sc > 0:
            candidates_by_contig[q].append((float(sc), ref_id))

    logger.info(f"Assignment score per ref: {args.assign_ref_score}")

    for q in qry_lengths.keys():
        clen = int(qry_lengths.get(q, 0) or ev.qlens_from_paf.get(q, 0) or 0)
        if clen <= 0:
            continue

        cands = candidates_by_contig.get(q, [])
        if not cands:
            best_ref[q] = ""
            best_score[q] = 0.0
            best_bp[q] = 0
            second_ref[q] = ""
            second_score[q] = 0.0
            second_bp[q] = 0
            n_no_candidates += 1
            continue

        cands.sort(key=lambda x: (x[0], int(ev.qr_union_bp.get((q, x[1]), 0) or 0)), reverse=True)
        orig_best = cands[0][1]

        passing = []
        for sc, ref_id in cands:
            ok, _nseg, _spbp, _spfrac, _ngen = _passes_gate(
                q,
                ref_id,
                clen,
                min_segments,
                args.min_synteny_span,
                args.min_span_frac,
                min_genes,
            )
            if ok:
                passing.append((sc, ref_id))
            if len(passing) >= 2:
                break

        if not passing:
            best_ref[q] = ""
            best_score[q] = 0.0
            best_bp[q] = 0
            second_ref[q] = ""
            second_score[q] = 0.0
            second_bp[q] = 0
            n_demoted += 1
            continue

        chosen_score, chosen_ref_id = passing[0]
        best_ref[q] = chosen_ref_id
        best_score[q] = float(chosen_score)
        best_bp[q] = int(ev.qr_union_bp.get((q, chosen_ref_id), 0) or 0)

        if len(passing) > 1:
            second_score_val, second_ref_id = passing[1]
            second_ref[q] = second_ref_id
            second_score[q] = float(second_score_val)
            second_bp[q] = int(ev.qr_union_bp.get((q, second_ref_id), 0) or 0)
        else:
            second_ref[q] = ""
            second_score[q] = 0.0
            second_bp[q] = 0

        if chosen_ref_id != orig_best:
            n_switched += 1

    # Log gate filtering statistics
    n_total = len(qry_lengths)
    n_with_candidates = n_total - n_no_candidates
    n_passing = n_with_candidates - n_demoted
    logger.info(f"Gate filtering: {n_total} contigs, {n_with_candidates} with candidates, "
                f"{n_passing} passing gates, {n_demoted} demoted, {n_switched} switched")
    logger.info(f"Gate thresholds: min_segments={min_segments}, "
                f"min_synteny_span={args.min_synteny_span}, "
                f"min_span_frac={args.min_span_frac}, min_genes={min_genes}")

    # Resolve reciprocal translocations: when two contigs are both assigned
    # to the same ref and the partner ref is empty, reassign the weaker one
    if ranking_score:
        best_ref = _resolve_reciprocal_translocations(best_ref, ranking_score)

    # Second pass: assignments decided by sister assemblies replace the
    # reference assignment of contigs with few reference anchors.
    sister_applied: Set[str] = set()
    if sister_calls:
        from dnadis.alignment.sister_anchoring import apply_sister_calls
        sister_applied = apply_sister_calls(best_ref, sister_calls, ref_orig_to_norm)
        logger.info(f"Sister anchoring: {len(sister_applied)} contig assignments from sister assemblies")

    if args.synteny_mode == "protein":
        plot_suffix = "protein-anchor synteny"
        logger.done(f"Proteins:         {proteins_faa}")
        logger.done(f"miniprot PAF.gz:  {miniprot_paf_gz}")
        logger.done(f"miniprot err:     {miniprot_err}")
    else:  # nucleotide mode
        plot_suffix = "nucleotide synteny"
        logger.done(f"minimap2 PAF.gz:  {paf_gz}")
        logger.done(f"minimap2 err:     {err_log}")

    # Write segments + evidence summary TSVs
    write_chain_segments_tsv(segments_tsv, ev.chain_segments_rows, ref_norm_to_orig=ref_norm_to_orig)
    write_chain_summary_tsv(chain_summary_tsv, ev.chain_summary_rows, ref_norm_to_orig=ref_norm_to_orig)
    logger.done(f"Segments TSV:      {segments_tsv}")
    logger.done(f"Evidence TSV:      {chain_summary_tsv}")

    # Write macro blocks TSV
    write_macro_blocks_tsv(macro_blocks_tsv, ev.macro_block_rows, ref_norm_to_orig=ref_norm_to_orig)
    logger.done(f"Macro blocks TSV:  {macro_blocks_tsv}")

    # --- Identify chromosome contigs early (before BLAST phases) ---
    # This allows creating a filtered FASTA for faster organelle/rDNA/cobiont detection
    chromosome_contigs: Set[str] = set()
    for contig, ref_id in best_ref.items():
        if ref_id and qry_lengths.get(contig, 0) >= chr_like_minlen:
            chromosome_contigs.add(contig)


    # Create filtered FASTA with only non-chromosome contigs for BLAST-based detection
    # This significantly speeds up organelle/rDNA/cobiont BLAST searches
    non_chrom_contigs = set(qry_lengths.keys()) - chromosome_contigs
    non_chrom_fasta = work_dir / "non_chromosome_contigs.fa"
    if non_chrom_contigs:
        logger.info(f"Creating filtered FASTA for BLAST ({len(non_chrom_contigs)} non-chromosome contigs)")
        write_filtered_fasta(qry, non_chrom_fasta, non_chrom_contigs)
        blast_query_fasta = non_chrom_fasta
        blast_query_lengths = {k: v for k, v in qry_lengths.items() if k in non_chrom_contigs}
    else:
        # Edge case: all contigs are chromosomes
        blast_query_fasta = qry
        blast_query_lengths = qry_lengths

    # Resolve which contigs are circular (assembler evidence): organelle
    # detection prefers circular candidates, and the classifier routes circular
    # non-organelle/non-cobiont contigs to circular_element.
    circular_contigs, circular_known = resolve_circular_contigs(
        qry,
        set(qry_lengths.keys()),
        circular_fasta=Path(args.circular_fasta) if args.circular_fasta else None,
        circular_list=Path(args.circular_list) if args.circular_list else None,
    )

    # A read-depth job that already failed (bad reads file, aligner error)
    # stops the run here rather than after the detection phases.
    _raise_if_failed(depth_future)

    # --- Phases 4-5: Organelle + rDNA detection (parallel in cluster mode) ---
    organelle_calls = OrganelleCalls()
    rdna_contigs: Set[str] = set()
    rdna_hits: Dict = {}
    rdna_hit_intervals: Dict[str, list] = {}  # Raw BLAST intervals for consensus building

    rdna_on_all = _rdna_blast_all_contigs(blast_query_fasta, qry)
    rdna_query_fasta = qry if rdna_on_all else blast_query_fasta
    rdna_query_lengths = qry_lengths if rdna_on_all else blast_query_lengths

    if use_cluster:
        from dnadis.utils.resource_estimation import estimate_blast_resources
        blast_spec = estimate_blast_resources(blast_query_fasta, cluster_config, job_name="blast")
        rdna_spec = (estimate_blast_resources(rdna_query_fasta, cluster_config, job_name="blast_rdna")
                     if rdna_on_all else blast_spec)
    else:
        blast_spec = ResourceSpec()
        rdna_spec = blast_spec

    organelle_future = None
    rdna_future = None

    # Submit organelle detection
    if not args.skip_organelles:
        logger.phase("Phase 4: Organelle detection")
        if ref_ctx.chrC_ref or ref_ctx.chrM_ref:
            organelle_future = executor.submit(
                detect_organelles,
                query_fasta=blast_query_fasta,
                query_lengths=blast_query_lengths,
                chrC_ref=ref_ctx.chrC_ref,
                chrM_ref=ref_ctx.chrM_ref,
                work_dir=work_dir / "organelles",
                threads=_job_threads(blast_spec),
                thresholds=organelle_thresholds_from_args(args),
                circular_contigs=circular_contigs if circular_known else None,
                resource_spec=blast_spec if use_cluster else None,
            )
    else:
        logger.info("Phase 4: Skipping organelle detection (--skip-organelles)")

    # In cluster mode, submit rDNA in parallel with organelle (exclude_contigs=set()),
    # then reconcile after both finish.  In local mode, wait for organelle first
    # so rDNA can use accurate exclude_contigs.
    if use_cluster and not args.skip_rdna and ref_ctx.rdna_ref:
        logger.phase("Phase 5: rDNA detection")
        rdna_future = executor.submit(
            detect_rdna_contigs,
            query_fasta=rdna_query_fasta,
            query_lengths=rdna_query_lengths,
            rdna_ref=ref_ctx.rdna_ref,
            work_dir=work_dir / "rdna",
            threads=_job_threads(rdna_spec),
            min_coverage=args.rdna_min_cov,
            exclude_contigs=set(chromosome_contigs),  # organelles reconciled below
            resource_spec=rdna_spec,
        )

    # Collect organelle results
    if organelle_future is not None:
        organelle_calls = organelle_future.result()
    chrC_contig = organelle_calls.chrC_contig
    chrM_contig = organelle_calls.chrM_contig

    already_classified = organelle_calls.organelle_contigs()

    # In local mode, submit rDNA now with accurate exclude_contigs
    if not use_cluster and not args.skip_rdna and ref_ctx.rdna_ref:
        logger.phase("Phase 5: rDNA detection")
        rdna_future = executor.submit(
            detect_rdna_contigs,
            query_fasta=rdna_query_fasta,
            query_lengths=rdna_query_lengths,
            rdna_ref=ref_ctx.rdna_ref,
            work_dir=work_dir / "rdna",
            threads=_job_threads(rdna_spec),
            min_coverage=args.rdna_min_cov,
            exclude_contigs=already_classified | chromosome_contigs,
            resource_spec=None,
        )

    if args.skip_rdna:
        logger.info("Phase 5: Skipping rDNA detection (--skip-rdna)")

    # Collect rDNA results
    if rdna_future is not None:
        rdna_contigs, rdna_hits, rdna_hit_intervals = rdna_future.result()
        # Reconcile: if phases ran in parallel (cluster mode), remove any
        # organelle-classified contigs from rDNA results.  The classifier
        # already prioritises organelle over rDNA, but cleaning up here
        # keeps downstream counts consistent.
        if use_cluster and already_classified:
            rdna_contigs -= already_classified
            for c in already_classified:
                rdna_hits.pop(c, None)
                rdna_hit_intervals.pop(c, None)

    # --- Phase 6: Chromosome debris detection ---
    logger.phase("Phase 6: Chromosome debris detection")
    already_classified = already_classified | rdna_contigs

    chromosome_debris: Set[str] = set()
    chrom_debris_hits: Dict = {}
    redundancy_hits: Dict = {}
    if chromosome_contigs:
        if use_cluster:
            from dnadis.utils.resource_estimation import estimate_debris_resources
            debris_spec = estimate_debris_resources(qry, cluster_config)
        else:
            debris_spec = ResourceSpec()

        # With contig sets, a contig of a set is tested against the
        # chromosome contigs of its set (copies in another set are
        # expected), one job per set; contigs of no set against all.
        partitions = _copy_test_partitions(
            contig_sets, chromosome_contigs, set(qry_lengths) - chromosome_contigs)
        debris_futures = []
        redundancy_futures = []
        from dnadis.detection.redundancy import detect_redundancy
        for sub, chrs, cands in partitions:
            debris_futures.append(executor.submit(
                detect_chromosome_debris,
                query_fasta=qry,
                query_lengths=qry_lengths,
                chromosome_contigs=chrs,
                work_dir=work_dir / "chr_debris" / sub,
                threads=_job_threads(debris_spec),
                min_coverage=args.chr_debris_min_cov,
                min_identity=args.chr_debris_min_identity,
                exclude_contigs=already_classified | (set(qry_lengths) - chrs - cands),
                resource_spec=debris_spec if use_cluster else None,
            ))
            # Own-assembly copy evidence for the copy classes (phase 12):
            # permissive alignment of every non-chromosome-length contig to the
            # chromosome-length contigs.
            redundancy_futures.append(executor.submit(
                detect_redundancy,
                query_fasta=qry,
                chromosome_contigs=chrs,
                # rDNA calls stay in: a contig copying a chromosome's NOR array
                # is redundancy worth reporting.
                candidate_contigs=cands - organelle_calls.organelle_contigs(),
                work_dir=work_dir / "redundancy" / sub,
                threads=_job_threads(debris_spec),
                resource_spec=debris_spec if use_cluster else None,
            ))
        for future in debris_futures:
            found, hits = future.result()
            chromosome_debris |= found
            chrom_debris_hits.update(hits)
        already_classified = already_classified | chromosome_debris
        for future in redundancy_futures:
            redundancy_hits.update(future.result())

    _raise_if_failed(depth_future)

    # --- Phase 7: Cobiont detection ---
    cobionts: Dict[str, Tuple[int, str]] = {}

    if not args.skip_cobionts and args.centrifuger_idx:
        logger.phase("Phase 7: Cobiont detection")
        residual_contigs = set(qry_lengths.keys()) - already_classified - chromosome_contigs
        if residual_contigs:
            residual_fasta = work_dir / "residual_for_cobiont_screen.fa"
            write_filtered_fasta(qry, residual_fasta, residual_contigs)
            residual_lengths = {k: v for k, v in qry_lengths.items() if k in residual_contigs}

            if use_cluster:
                from dnadis.utils.resource_estimation import estimate_cobiont_resources
                cobiont_spec = estimate_cobiont_resources(args.centrifuger_idx, cluster_config)
            else:
                cobiont_spec = ResourceSpec()

            cobiont_future = executor.submit(
                detect_cobionts,
                query_fasta=residual_fasta,
                query_lengths=residual_lengths,
                centrifuger_idx=args.centrifuger_idx,
                work_dir=work_dir / "cobionts",
                threads=_job_threads(cobiont_spec),
                min_score=args.cobiont_min_score,
                exclude_contigs=set(),
                resource_spec=cobiont_spec if use_cluster else None,
            )
            cobionts = cobiont_future.result()
    else:
        logger.info("Phase 7: Skipping cobiont detection")

    # Filter cobionts by coverage threshold (low coverage hits may be false
    # positives: a tiny vector/adapter or conserved-gene match can earn a high
    # centrifuger score on an otherwise chromosomal contig). Filter BEFORE the
    # debris phase so low-coverage hits remain in remaining_contigs and get
    # reference-debris screened rather than dropping straight to unclassified.
    cobionts_filtered = {
        contig: hit for contig, hit in cobionts.items()
        if hit.coverage >= args.cobiont_min_coverage
    }
    if len(cobionts_filtered) < len(cobionts):
        n_filtered = len(cobionts) - len(cobionts_filtered)
        logger.info(
            f"Filtered {n_filtered} low-coverage cobiont hits "
            f"(coverage < {args.cobiont_min_coverage:.0%})"
        )

    # --- Phase 8: Reference homology of remaining contigs ---
    logger.phase("Phase 8: Reference homology of remaining contigs")

    already_classified = already_classified | set(cobionts_filtered.keys()) | chromosome_contigs
    remaining_contigs = _reference_homology_contigs(qry_lengths, already_classified, best_ref)
    other_debris: Set[str] = set()
    other_debris_hits: Dict = {}
    if remaining_contigs:
        remaining_bp = sum(qry_lengths[c] for c in remaining_contigs)
        logger.info(
            f"Reference homology: {len(remaining_contigs)} contigs ({remaining_bp:,} bp) "
            "without a synteny assignment"
        )
        if use_cluster:
            from dnadis.utils.resource_estimation import estimate_reference_homology_resources
            homology_spec = estimate_reference_homology_resources(
                ref, remaining_bp, cluster_config)
        else:
            homology_spec = ResourceSpec()
        homology_future = executor.submit(
            classify_debris_and_unclassified,
            remaining_contigs=remaining_contigs,
            query_fasta=qry,
            query_lengths={c: qry_lengths[c] for c in remaining_contigs},
            ref_fasta=ref,
            chrs_fasta=None,
            qr_gene_count={
                k: n for k, n in ev.qr_gene_count.items() if k[0] in remaining_contigs
            },
            work_dir=work_dir / "debris",
            threads=_job_threads(homology_spec),
            min_coverage=args.debris_min_cov,
            min_protein_hits=args.debris_min_protein_hits,
            resource_spec=homology_spec if use_cluster else None,
        )
        other_debris, _unclassified, other_debris_hits = _collect_reference_homology(
            homology_future)
        if use_cluster:
            logger.info(
                f"Reference homology: {len(other_debris)} debris, "
                f"{len(_unclassified)} unclassified"
            )

    # --- Phase 9: Gene count statistics ---
    logger.phase("Phase 9: Gene count statistics")
    if ref_gff3:
        ref_gene_counts = count_genes_per_ref_chrom(ref_gff3, ref_id_map=ref_orig_to_norm)
        compute_mean_gene_proportion(
            qr_gene_count=ev.qr_gene_count,
            chromosome_contigs=chromosome_contigs,
            best_ref=best_ref,
            ref_gene_counts=ref_gene_counts,
        )
    else:
        logger.info("No GFF3 available - skipping gene count statistics")
        ref_gene_counts = {}

    # --- Phase 10: Orientation determination ---
    logger.phase("Phase 10: Orientation determination")
    # Every contig with a reference assignment: chromosome fragments too,
    # which phase 12 classifies (orientations of other classes are dropped
    # before scaffolding, _chromosomal_orientations()).
    contig_orientations = determine_contig_orientations(
        macro_block_rows=ev.macro_block_rows,
        best_ref=best_ref,
        chromosome_contigs={c for c, r in best_ref.items() if r},
        query_lengths=qry_lengths,
    )
    # Sister-placed contigs have few or no reference blocks to vote on
    # orientation; use the agreeing sisters' orientation instead.
    for contig in sister_applied & set(contig_orientations):
        if sister_calls[contig].reversed is not None:
            contig_orientations[contig] = sister_calls[contig].reversed

    # --- Phase 11: Telomere detection (optional) ---
    telomere_results = None
    if not args.skip_telomeres:
        logger.phase("Phase 11: Telomere detection")
        from dnadis.detection.telomere import detect_telomeres
        # Every contig with a reference assignment, including those shorter
        # than chr_like_minlen that can become chromosome fragments.
        telomere_results = detect_telomeres(
            query_fasta=qry,
            contig_names={c for c, r in best_ref.items() if r},
            motif=ref_ctx.telomere_motif,
            window_size=args.telomere_window,
            min_repeats=args.telomere_min_repeats,
            min_bp=args.telomere_min_bp,
            max_offset=args.telomere_max_offset,
            caller=ref_ctx.telomere_caller,
            work_dir=work_dir / "telomeres",
            # The assembly's own end repeat may beat a distant reference's
            discover=not args.telomere_motif,
        )
    else:
        logger.info("Phase 11: Skipping telomere detection (--skip-telomeres)")

    # --- Phase 12: Classification ---
    logger.phase("Phase 12: Classifying all contigs")

    from dnadis.models import DepthStats
    depth_stats: Dict[str, DepthStats] = {}
    depth_baseline: Optional[float] = None
    if depth_future is not None:
        depth_stats = depth_future.result()
        if depth_stats:
            logger.done(f"Depth analysis complete for {len(depth_stats)} contigs")

    # GC for deviations (and the assembly baseline) leaves rDNA and satellite
    # arrays out.
    # The unit range is read only with hits: with --skip-rdna it was never
    # validated (rdna_setup_error()).
    from dnadis.detection.rdna import rdna_period_bounds
    rdna_max_gap = (
        rdna_period_bounds(ref_ctx.rdna_ref, getattr(args, "rdna_unit_range", None))[1]
        if rdna_hit_intervals else 0
    )
    satellite_bed = Path(str(outprefix) + ".satellites.bed")
    if not getattr(args, "gc_satellite_mask", True):
        # An earlier run's spans would read as this run's
        for stale in (satellite_bed, Path(str(satellite_bed) + ".json")):
            stale.unlink(missing_ok=True)
    asm_gc = _gc_without_rdna_arrays(
        qry=qry,
        qry_gc=qry_gc,
        qry_lengths=qry_lengths,
        rdna_hit_intervals=rdna_hit_intervals,
        # Reference-assigned contigs and every chromosome-length contig
        # (chrom_unassigned included)
        contigs={c for c, r in best_ref.items() if r}
        | {c for c, n in qry_lengths.items() if n >= chr_like_minlen},
        chromosome_contigs=chromosome_contigs,
        max_gap=rdna_max_gap,
        fallback_mean=ref_gc_mean,
        fallback_std=ref_gc_std,
        satellite_cache=satellite_bed if getattr(args, "gc_satellite_mask", True) else None,
        threads=args.threads,
        fallback_whole_mean=ref_gc_mean_whole,
        fallback_whole_std=ref_gc_std_whole,
    )
    qry_gc_ex_rdna, asm_gc_mean, asm_gc_std = asm_gc.gc_ex, asm_gc.mean, asm_gc.std

    # cobionts_filtered (coverage >= threshold) was computed before the debris
    # phase so low-coverage hits could be debris-screened; reuse it here.

    classifications = classify_all_contigs(
        query_fasta=qry,
        query_lengths=qry_lengths,
        best_ref=best_ref,
        chr_like_minlen=chr_like_minlen,
        ev=ev,
        ref_gene_counts=ref_gene_counts,
        chrC_contig=chrC_contig,
        chrM_contig=chrM_contig,
        organelle_debris=organelle_calls.debris,
        organelle_partial=organelle_calls.partial,
        rdna_contigs=rdna_contigs,
        cobionts=cobionts_filtered,
        chromosome_debris=chromosome_debris,
        other_debris=other_debris,
        add_subgenome_suffix=args.add_subgenome_suffix,
        ref_norm_to_orig=ref_norm_to_orig,
        query_gc=qry_gc,
        query_gc_ex_rdna=qry_gc_ex_rdna,
        ref_gc_mean=ref_gc_mean,
        ref_gc_std=ref_gc_std,
        ref_gc_mean_whole=ref_gc_mean_whole,
        ref_gc_std_whole=ref_gc_std_whole,
        asm_gc_mean=asm_gc_mean,
        asm_gc_std=asm_gc_std,
        gc_satellite_masked=asm_gc.sat_masked,
        asm_gc_mean_whole=asm_gc.whole_mean,
        asm_gc_std_whole=asm_gc.whole_std,
        organelle_hits=organelle_calls.hits,
        rdna_hits=rdna_hits,
        chrom_debris_hits=chrom_debris_hits,
        other_debris_hits=other_debris_hits,
        # Chromosome-scale and subgenome inference parameters
        ref_lengths=ref_lengths,
        telomere_results=telomere_results,
        chr_scale_threshold=args.chr_scale_ref_coverage,
        subgenome_k=args.subgenome_k,
        rearrangement_threshold=args.rearrangement_threshold,
        rearrangement_density_frac=args.rearrangement_density_frac,
        synteny_mode=args.synteny_mode,
        # A sub-threshold contig is reclassified from chrom_fragment to
        # chrom_debris only when its reference footprint is largely contained
        # within a longer placed contig AND its chain identity to the
        # reference reaches this floor.
        fragment_debris_min_identity=args.fragment_debris_min_identity,
        circular_contigs=circular_contigs,
        circular_known=circular_known,
        contig_sets=contig_sets.of if contig_sets else None,
        contig_set_labels=contig_sets.labels if contig_sets else None,
    )

    for clf in classifications:
        clf.reversed = contig_orientations.get(clf.original_name, False)
        telo = telomere_results.get(clf.original_name) if telomere_results else None
        if telo is not None:
            clf.telomere_5p_status = telo.telomere_5p_status or None
            clf.telomere_3p_status = telo.telomere_3p_status or None
        runs = qry_gaps.get(clf.original_name, ())
        clf.n_gaps = len(runs)
        clf.gap_bp = sum(e - s for s, e in runs)
        call = sister_calls.get(clf.original_name) if sister_calls else None
        if call is not None:
            clf.sister_decision = call.decision
            clf.sister_ref_id = call.ref_id or None
            clf.sister_votes = call.votes_str or None
            clf.sister_identity = call.identity

    if depth_stats:
        # Attach depth stats to classifications
        for clf in classifications:
            ds = depth_stats.get(clf.original_name)
            if ds:
                clf.depth_mean = ds.mean_depth
                clf.depth_median = ds.median_depth
                clf.depth_std = ds.std_depth
                clf.depth_breadth_1x = ds.breadth_1x
                clf.depth_breadth_10x = ds.breadth_10x

        # Relative depth over single-copy depth, and collapsed copies
        # (analysis/copy_number.py).
        from dnadis.analysis.copy_number import annotate_copy_number
        depth_baseline = annotate_copy_number(
            classifications, work_dir / "read_depth" / "depth.regions.bed.gz")

        # Organelle candidates from more than one genome (another species'
        # organelles in the sample): the one with the most read bases wins.
        if organelle_calls.complete_candidates:
            swaps = repick_by_read_depth(
                organelle_calls,
                {c.original_name: c.depth_median for c in classifications if c.depth_median},
                qry_lengths,
            )
            if swaps:
                chrC_contig = organelle_calls.chrC_contig
                chrM_contig = organelle_calls.chrM_contig
                apply_organelle_swaps(classifications, swaps, organelle_hits=organelle_calls.hits)
                assign_contig_names(
                    classifications,
                    qry_lengths,
                    args.add_subgenome_suffix,
                    ref_norm_to_orig=ref_norm_to_orig,
                    overwrite=True,
                )

    if redundancy_hits:
        from dnadis.detection.redundancy import best_hit, region_depth_median
        new_names = {c.original_name: c.new_name or c.original_name for c in classifications}
        best = {
            c.original_name: best_hit(redundancy_hits[c.original_name])
            for c in classifications if c.original_name in redundancy_hits
        }
        region_depth: Dict = {}
        regions_bed = work_dir / "read_depth" / "depth.regions.bed.gz"
        if depth_baseline and regions_bed.exists():
            regions: Dict[str, list] = defaultdict(list)
            for h in best.values():
                regions[h.target].append((h.target_start, h.target_end))
            region_depth = region_depth_median(regions_bed, regions)
        for clf in classifications:
            h = best.get(clf.original_name)
            if h is None:
                continue
            clf.redundancy_target = new_names.get(h.target, h.target)
            clf.redundancy_region = f"{h.target_start + 1}-{h.target_end}"
            clf.redundancy_cov = h.coverage
            clf.redundancy_identity = h.identity
            d = region_depth.get((h.target, h.target_start, h.target_end))
            if d is not None:
                clf.target_depth_ratio = d / depth_baseline

    # Copy classes: contigs left as chrom_debris/debris/unclassified (and
    # chrom_fragments that copy an assembled chromosome) are sorted by their
    # copy evidence, read depth and the reads at the bases where the copies
    # differ.
    from dnadis.analysis.read_depth import (
        depth_alignment, haplotype_alignment, mark_read_tests_done, reads_split_by_haplotype,
        remove_depth_alignment,
    )
    from dnadis.classification.copies import (
        apply_copy_classes, COPY_CLASSES, host_depth_ratios,
    )
    from dnadis.detection.redundancy import (
        FALSE_DUPLICATION_MAX_DEPTH_RATIO, HAPLOTIG_MAX_DEPTH_RATIO,
        COPY_MIN_COV, COPY_MIN_IDENTITY, pair_site_support,
    )
    depth_dir = work_dir / "read_depth"
    alignment = depth_alignment(reads, depth_dir) if reads else None
    depth_bam = alignment if depth_baseline else None
    hap_bam = haplotype_alignment(depth_dir) if reads and hap_groups else None
    # Heterozygosity of an assembly holding both haplotypes: on the haplotype
    # with the most chrom_assigned bp, from reads aligned to each haplotype
    # (that haplotype gets the reads of both: depth_scale 2).  The
    # whole-assembly alignment splits the reads by haplotype there.
    het_contigs = [c.original_name for c in classifications if c.classification == "chrom_assigned"]
    het_bam, het_scale = depth_bam, 1.0
    if hap_groups:
        from dnadis.analysis.heterozygosity import haplotype_for_heterozygosity
        het_bam, het_scale = (hap_bam if depth_baseline else None), 2.0
        het_group, het_contigs = haplotype_for_heterozygosity(het_contigs, hap_groups, qry_lengths)
        if het_bam is not None and het_contigs:
            logger.info(f"Heterozygosity counted on haplotype {het_group} "
                        f"({len(het_contigs)} chrom_assigned contigs)")
        elif het_bam is None and depth_bam is not None:
            why = no_haplotype_alignment_reason(
                hap_mode, reads_split_by_haplotype(depth_dir))
            logger.warning(
                f"No heterozygosity estimate: the assembly holds both haplotypes (contig "
                f"names), reads aligned to both at once split by haplotype, and there is "
                f"no per-haplotype alignment ({why})")
    if use_cluster:
        from dnadis.utils.resource_estimation import estimate_read_test_resources
        read_test_spec = estimate_read_test_resources(cluster_config)
    else:
        read_test_spec = None
    het_spec, het_threads = heterozygosity_job(use_cluster, cluster_config, args.threads)

    # Heterozygosity reads chrom_assigned contigs only, which the copy classes
    # do not change: submitted first, beside the copy read test.
    heterozygosity_future = None
    if het_bam is not None and het_contigs:
        from dnadis.analysis.heterozygosity import estimate_heterozygosity_cached
        heterozygosity_future = executor.submit(
            estimate_heterozygosity_cached,
            het_bam,
            depth_dir / "depth.regions.bed.gz",
            het_contigs,
            depth_baseline,
            cache_path=depth_dir / "heterozygosity.json",
            reference=qry,
            depth_scale=het_scale,
            haplotypes=bool(hap_groups),
            threads=het_threads,
            resource_spec=het_spec,
        )

    site_support_by_contig: Dict = {}
    if redundancy_hits and depth_baseline:
        # Only pairs whose class the reads can decide: a copy with the contig
        # at haplotype depth.
        to_test = {}
        host_depth = host_depth_ratios(classifications)
        for clf in classifications:
            h = best.get(clf.original_name)
            # Relative to the matched chromosome contig when it holds
            # collapsed copies (classify_copy)
            scaled = (None if clf.depth_ratio is None else
                      clf.depth_ratio / max(1.0, host_depth.get(clf.original_name) or 1.0))
            if (h is not None and h.sites
                    and clf.classification in ("chrom_debris", "debris", "unclassified", "chrom_fragment")
                    and (clf.redundancy_cov or 0) >= COPY_MIN_COV
                    and (clf.redundancy_identity or 0) >= COPY_MIN_IDENTITY
                    and scaled is not None
                    and FALSE_DUPLICATION_MAX_DEPTH_RATIO <= scaled <= HAPLOTIG_MAX_DEPTH_RATIO):
                to_test[clf.original_name] = h
        if to_test:
            try:
                site_support_by_contig = executor.submit(
                    pair_site_support,
                    to_test, depth_bam, depth_dir / "copy_sites.json", reference=qry,
                    resource_spec=read_test_spec,
                ).result()
            except Exception as e:  # optional evidence: classes fall back to depth
                logger.warning(f"Copy read test failed: {e}")
            logger.done(
                f"Copy pairs tested with reads: {len(site_support_by_contig)}/{len(to_test)}"
            )
    moves = apply_copy_classes(
        classifications,
        support=site_support_by_contig,
        has_depth=depth_baseline is not None,
        min_identity=args.haplotig_min_identity,
        max_depth_sum=args.haplotig_max_depth_sum,
    )
    new_counts: Counter = Counter()
    for (src, new), n in moves.items():
        if new != src:
            new_counts[new] += n
    if new_counts:
        logger.info("Copy classes: " + ", ".join(
            f"{cls} {new_counts[cls]}" for cls in (*COPY_CLASSES, "unplaced") if new_counts.get(cls)
        ))
    if any(src == "chrom_fragment" and new != src for src, new in moves):
        assign_contig_names(
            classifications, qry_lengths, args.add_subgenome_suffix,
            ref_norm_to_orig=ref_norm_to_orig, overwrite=True,
        )

    heterozygosity = None
    if heterozygosity_future is not None:
        try:
            heterozygosity = heterozygosity_future.result()
        except Exception as e:  # optional estimate
            logger.warning(f"Heterozygosity estimate failed: {e}")
        else:
            if heterozygosity is None:
                # The reason is in the job's log with --cluster.
                logger.info("No heterozygosity estimate (no qualifying window or "
                            "unreadable alignment)")
    elif depth_baseline and (depth_bam is None if not hap_groups
                             else hap_bam is None and hap_mode != "off"):
        from dnadis.analysis.heterozygosity import cached_heterozygosity
        heterozygosity = cached_heterozygosity(depth_dir / "heterozygosity.json",
                                               haplotypes=bool(hap_groups))
    if heterozygosity is not None:
        by_name = {c.original_name: c for c in classifications}
        for name, (sites, n_bp) in heterozygosity.per_contig.items():
            clf = by_name.get(name)
            if clf is not None and n_bp:
                clf.heterozygosity = sites / n_bp
                clf.het_callable_bp = n_bp
    if heterozygosity is not None and heterozygosity.rate is not None:
        logger.done(
            f"Heterozygosity: {heterozygosity.rate * 1000:.2f} sites/kb over "
            f"{heterozygosity.callable_bp:,} single-copy bp "
            f"({heterozygosity.strand_biased:,} two-base sites left out: both bases not "
            f"on reads of both strands alike)"
        )
    # chrM master circle: built from every chrM contig, with the reads on
    # them while the depth alignment still exists
    if getattr(args, "chrM_master_circle", "off") == "auto" and ref_ctx.chrM_ref:
        circle_bam, reads_expected = _master_circle_reads(reads, args.skip_depth, alignment)
        _attach_master_circle(
            args, organelle_calls, classifications, qry, ref_ctx, work_dir, outprefix,
            circular_contigs if circular_known else set(),
            circle_bam, reads_expected, executor,
            _organelle_graph_spec(cluster_config) if use_cluster else None,
        )
        # a partial set may now be a complete chrM (build_assembly_result())
        chrM_contig = organelle_calls.chrM_contig
        assign_contig_names(
            classifications, qry_lengths, args.add_subgenome_suffix,
            ref_norm_to_orig=ref_norm_to_orig, overwrite=True,
        )

    if alignment is not None or hap_bam is not None:
        # A rerun reuses this depth output (and the cached test results)
        # without the alignment; without this record it realigns the reads.
        # Also without a single-copy baseline, when there was nothing to test.
        mark_read_tests_done(depth_dir)
        if not args.keep_depth_bam:
            remove_depth_alignment(depth_dir)

    # --- Phase 13: Rearrangement detection ---
    logger.phase("Phase 13: Rearrangement detection")
    from dnadis.detection.rearrangements import detect_rearrangements
    from dnadis.output.tsv_output import write_rearrangements_tsv

    rearrangement_calls = detect_rearrangements(
        macro_block_rows=ev.macro_block_rows,
        best_ref=best_ref,
        ref_lengths=ref_lengths,
        query_lengths=qry_lengths,
        classifications=classifications,
        synteny_mode=args.synteny_mode,
    )
    rearrangements_tsv: Optional[Path] = None
    rearrangements_path = Path(str(outprefix) + ".rearrangements.tsv")
    if rearrangement_calls:
        rearrangements_tsv = rearrangements_path
        write_rearrangements_tsv(rearrangements_tsv, rearrangement_calls)
        logger.done(f"Rearrangements:    {rearrangements_tsv}")
    elif rearrangements_path.exists():
        # No calls: a file left by an earlier run at this prefix would be
        # read as this run's calls.
        rearrangements_path.unlink()
        logger.info(f"No rearrangement calls; removed {rearrangements_path} "
                    "from an earlier run")

    # --- Phase 14: rDNA consensus building (optional) ---
    # A contig rerouted to rDNA is compared to the assembly baseline with its
    # whole-contig GC, as rDNA contigs are in phase 12 (not to the reference,
    # as chromosome fragments).  Its seed spans may cover under half of it and
    # be masked in qry_gc_ex_rdna, which would leave only its flank.
    def _rdna_gc_deviation(contig: str) -> Optional[float]:
        return gc_deviation(qry_gc.get(contig), asm_gc.whole_mean, asm_gc.whole_std)

    rdna_consensus_obj = None
    rdna_loci = []
    rdna_arrays = []
    rdna_annotations_tsv = None
    rdna_arrays_tsv_path = None
    rdna_ref = ref_ctx.rdna_ref
    rdna_rerouted = False
    # Whether rdna_arrays lists every array: no seed hits means no arrays
    rdna_arrays_known = (not args.skip_rdna_consensus and not args.skip_rdna
                         and not rdna_hit_intervals)
    if not args.skip_rdna_consensus and not args.skip_rdna and rdna_hit_intervals:
        logger.phase("Phase 14: Building rDNA consensus from query assembly")
        from dnadis.detection.rdna import rdna_features_path, rdna_period_bounds
        from dnadis.detection.rdna_consensus import build_rdna_consensus

        # Build classification lookup for annotation
        clf_lookup = {clf.original_name: clf.classification for clf in classifications}

        rdna_ref_features = rdna_features_path(rdna_ref, getattr(args, 'rdna_ref_features', None))

        rdna_consensus_obj, rdna_loci, rdna_arrays = build_rdna_consensus(
            query_fasta=qry,
            query_lengths=qry_lengths,
            rdna_hit_intervals=rdna_hit_intervals,
            seed_ref_path=rdna_ref,
            work_dir=work_dir / "rdna_consensus",
            threads=args.threads,
            rdna_ref_features_path=rdna_ref_features,
            classifications=clf_lookup,
            period_bounds=rdna_period_bounds(rdna_ref, getattr(args, "rdna_unit_range", None)),
        )
        rdna_arrays_known = rdna_consensus_obj is not None

        if rdna_consensus_obj:
            # Write consensus FASTA
            consensus_fasta_out = Path(str(outprefix) + ".rdna_consensus.fasta")
            from dnadis.utils.sequence_utils import write_fasta
            write_fasta({"rdna_consensus": rdna_consensus_obj.sequence}, consensus_fasta_out)
            logger.done(f"rDNA consensus:    {consensus_fasta_out} ({rdna_consensus_obj.length:,} bp, method={rdna_consensus_obj.method})")

            # Reclassify contigs using consensus-based rDNA coverage
            # Only reclassify contigs that are not already chromosomes or organelles
            # Without rRNA gene positions on the consensus, loci are not
            # limited to ones with gene sequence (an IGS-only hit can be a
            # genome-wide repeat), so contigs are not rerouted from them; the
            # seed-hit fallback below still reroutes rDNA-rich fragments.
            if rdna_loci and rdna_consensus_obj and rdna_consensus_obj.sub_features:
                from dnadis.detection.rdna_consensus import identify_rdna_contigs_from_loci
                exclude_from_reclass = chromosome_contigs | organelle_calls.organelle_contigs()

                # Array spans bridge hit-free stretches up to one repeat unit
                # (e.g. IGS not aligned by the probe) and split at longer ones.
                new_rdna_contigs, rdna_coverage_map = identify_rdna_contigs_from_loci(
                    loci=rdna_loci,
                    query_lengths=qry_lengths,
                    min_coverage=args.rdna_min_cov,
                    exclude_contigs=exclude_from_reclass,
                    max_gap=rdna_consensus_obj.repeat_period,
                )
                rdna_rerouted = True

                # Update classifications for newly identified rDNA contigs
                n_reclassified = 0
                rerouted_from: Counter = Counter()
                for clf in classifications:
                    if clf.original_name in new_rdna_contigs and clf.classification not in (
                        "chrom_assigned", "organelle_complete", "organelle_partial",
                        "organelle_fragment", "rDNA",
                    ):
                        old_class = clf.classification
                        clf.classification = "rDNA"
                        clf.classification_confidence = "medium"
                        clf.gc_deviation = _rdna_gc_deviation(clf.original_name)
                        cov = rdna_coverage_map.get(clf.original_name, 0.0)
                        logger.info(
                            f"Reclassified {clf.original_name} from {old_class} -> rDNA "
                            f"(rDNA span coverage={cov:.2f})"
                        )
                        n_reclassified += 1
                        rerouted_from[old_class] += 1
                        rdna_contigs.add(clf.original_name)

                if n_reclassified:
                    # The phase-12 copy-class counts are before this reroute.
                    logger.done(
                        f"Reclassified {n_reclassified} contigs as rDNA using consensus probe ("
                        + ", ".join(f"{n} {c}" for c, n in rerouted_from.most_common()) + ")"
                    )
                    # A rerouted chrom_fragment would otherwise keep its
                    # chromosome-style name; its reference association stays
                    # in assigned_ref_id.
                    assign_contig_names(
                        classifications,
                        qry_lengths,
                        args.add_subgenome_suffix,
                        ref_norm_to_orig=ref_norm_to_orig,
                        overwrite=True,
                    )

                # Update clf_lookup after reclassification
                clf_lookup = {clf.original_name: clf.classification for clf in classifications}

                # Write annotations TSV (with updated classifications)
                rdna_annotations_tsv = Path(str(outprefix) + ".rdna_annotations.tsv")
                write_rdna_annotations_tsv(
                    output_path=rdna_annotations_tsv,
                    loci=rdna_loci,
                    classifications=clf_lookup,
                )
                logger.done(f"rDNA annotations:  {rdna_annotations_tsv} ({len(rdna_loci)} loci)")

                # Write rDNA arrays summary TSV
                if rdna_arrays:
                    rdna_arrays_tsv_path = Path(str(outprefix) + ".rdna_arrays.tsv")
                    write_rdna_arrays_tsv(
                        output_path=rdna_arrays_tsv_path,
                        arrays=rdna_arrays,
                        classifications=clf_lookup,
                    )
                    logger.done(f"rDNA arrays:       {rdna_arrays_tsv_path} ({len(rdna_arrays)} arrays)")

                # Write GFF3 annotations (with sub-feature coordinates and array parents)
                rdna_annotations_gff3 = Path(str(outprefix) + ".rdna_annotations.gff3")
                write_rdna_annotations_gff3(
                    output_path=rdna_annotations_gff3,
                    loci=rdna_loci,
                    query_lengths=qry_lengths,
                    classifications=clf_lookup,
                    arrays=rdna_arrays,
                )
                logger.done(f"rDNA GFF3:         {rdna_annotations_gff3}")
        else:
            logger.warning("rDNA consensus building did not produce a result")
    elif not args.skip_rdna_consensus and args.skip_rdna:
        logger.info("Phase 14: Skipping rDNA consensus (--skip-rdna)")

    # Without consensus-based rerouting, fall back to the seed BLAST hits so
    # chromosome fragments made up mostly of rDNA are still moved to rDNA.
    if not rdna_rerouted and rdna_hit_intervals:
        from dnadis.detection.rdna import rdna_period_bounds
        from dnadis.detection.rdna_consensus import detect_rdna_repeat_period, rdna_span_coverage
        frag_intervals = {
            clf.original_name: rdna_hit_intervals[clf.original_name]
            for clf in classifications
            if clf.classification == "chrom_fragment" and clf.original_name in rdna_hit_intervals
        }
        if frag_intervals:
            rdna_period = detect_rdna_repeat_period(
                qry, rdna_hit_intervals, qry_lengths, work_dir / "rdna_period",
                period_bounds=rdna_period_bounds(ref_ctx.rdna_ref, getattr(args, "rdna_unit_range", None)),
            )
            seed_cov = rdna_span_coverage(frag_intervals, qry_lengths, rdna_period)
            n_reclassified = 0
            for clf in classifications:
                cov = seed_cov.get(clf.original_name)
                if cov is not None and cov >= args.rdna_min_cov:
                    clf.classification = "rDNA"
                    clf.classification_confidence = "low"
                    clf.gc_deviation = _rdna_gc_deviation(clf.original_name)
                    rdna_contigs.add(clf.original_name)
                    logger.info(
                        f"Reclassified {clf.original_name} from chrom_fragment -> rDNA "
                        f"(seed rDNA span coverage={cov:.2f})"
                    )
                    n_reclassified += 1
            if n_reclassified:
                logger.done(f"Reclassified {n_reclassified} chromosome fragments as rDNA from seed hits")
                assign_contig_names(
                    classifications,
                    qry_lengths,
                    args.add_subgenome_suffix,
                    ref_norm_to_orig=ref_norm_to_orig,
                    overwrite=True,
                )

    # --- Phase 15: Compleasm (BUSCO) evaluation ---
    compleasm_full_result = None
    compleasm_chrs_result = None
    compleasm_non_chrs_result = None

    can_compleasm = args.compleasm_lineage and not args.skip_compleasm
    if can_compleasm:
        logger.phase("Phase 15: Compleasm (BUSCO completeness) evaluation")

        # Run compleasm once on the full assembly; the chrs/non_chrs results
        # choose each split's hits again from its own contigs' alignments
        # (compleasm analyze), without aligning again.
        compleasm_threads = args.threads
        if use_cluster:
            from dnadis.utils.resource_estimation import estimate_compleasm_resources
            compleasm_spec = estimate_compleasm_resources(qry, cluster_config)
            compleasm_threads = _job_threads(compleasm_spec)
        else:
            compleasm_spec = ResourceSpec()

        # BUSCO completeness is annotation: a failed compleasm job (a SLURM
        # time or memory limit, an unreadable table) must not cost the
        # classified outputs written in the next phases.
        try:
            from dnadis.detection.compleasm import chromosome_length_split, run_compleasm_split
            compleasm_future = executor.submit(
                run_compleasm_split,
                chromosome_length_split(classifications),
                work_dir / "compleasm_chrs",
                work_dir / "compleasm_non_chrs",
                fasta=qry,
                output_dir=work_dir / "compleasm_full",
                lineage=args.compleasm_lineage,
                threads=compleasm_threads,
                library_path=args.compleasm_library,
                compleasm_exe=args.compleasm_path,
                resource_spec=compleasm_spec if use_cluster else None,
            )
            (compleasm_full_result, compleasm_chrs_result,
             compleasm_non_chrs_result) = compleasm_future.result()

            if compleasm_full_result is not None:
                logger.done(f"Compleasm full:     {compleasm_full_result.summary_line()}")
                if compleasm_chrs_result:
                    logger.done(f"Compleasm chrs:     {compleasm_chrs_result.summary_line()}")
                if compleasm_non_chrs_result:
                    logger.done(f"Compleasm non-chrs: {compleasm_non_chrs_result.summary_line()}")
                if any(r is not None and r.from_run_table
                       for r in (compleasm_chrs_result, compleasm_non_chrs_result)):
                    logger.warning(
                        "BUSCO hits of chromosome-length and other contigs taken from the "
                        "whole-assembly table (its alignments removed, or compleasm analyze "
                        "failed): a BUSCO whose best copy lies in the other set counts as "
                        "missing")
        except Exception as e:
            logger.warning(f"Compleasm failed; continuing without BUSCO results: {e}")
            compleasm_chrs_result = compleasm_non_chrs_result = None
    else:
        if args.compleasm_lineage:
            logger.info("Phase 15: Skipping compleasm (--skip-compleasm)")
        else:
            logger.info("Phase 15: Skipping compleasm (no --compleasm-lineage specified)")

    # Only chromosome contigs (fragments included) are written on the
    # reference's strand; contigs of the other classes stay as assembled.
    _chromosomal_orientations(classifications, contig_orientations)

    # --- Phase 16: Scaffolding (optional) ---
    scaffolded_seqs: Dict[str, str] = {}
    scaffold_confidences: Optional[Dict[str, tuple]] = None
    agp_path = Path(str(outprefix) + ".chrs.scaffolds.agp")
    if args.scaffold:
        logger.phase("Phase 16: Reference-guided scaffolding")
        from dnadis.output.scaffolding import scaffold_chromosomes, write_agp, orientations_from_agp

        # Hi-C and curator edits of the assembly (dnadis scaffold: from the
        # assessment's --hic / --assembly-agp); joins are scored with them.
        scaffold_hic = None
        try:
            from dnadis.hic.scaffold_joins import prepare_scaffold_hic
            scaffold_hic = prepare_scaffold_hic(
                assembly_name, qry, args, work_dir / "scaffolding",
                executor=executor, cluster_config=cluster_config,
            )
        except Exception as e:
            logger.warning(f"Hi-C and AGP evidence unavailable for scaffolding; joins "
                           f"rest on the reference alone: {e}")
            scaffold_hic = None

        scaffolded_seqs, agp_lines, scaffold_confidences = scaffold_chromosomes(
            query_fasta=qry,
            classifications=classifications,
            contig_orientations=contig_orientations,
            qr_ref_ranges=ev.qr_ref_ranges or {},
            ref_fasta=ref,
            ref_lengths=ref_lengths,
            best_ref=best_ref,
            contig_refs=ev.contig_refs,
            work_dir=work_dir / "scaffolding",
            threads=args.threads,
            gap_size=args.scaffold_gap_size,
            ref_norm_to_orig=ref_norm_to_orig,
            qr_best_chain_ident=ev.qr_best_chain_ident or {},
            include_rdna=args.scaffold_rdna_contigs,
            no_join=sister_applied,
            query_gaps=qry_gaps,
            macro_block_rows=ev.macro_block_rows,
            hic=scaffold_hic,
        )
        from dnadis.hic.scaffold_joins import write_scaffold_joins
        joins_tsv = Path(str(outprefix) + ".scaffold_joins.tsv")
        n = write_scaffold_joins(scaffold_hic, joins_tsv)
        if n is not None:
            logger.done(f"Scaffold joins:    {joins_tsv} ({n} scored with Hi-C or the AGP)")

        if scaffolded_seqs:
            write_agp(agp_lines, agp_path)
            logger.done(f"Scaffolded AGP:    {agp_path}")

            # Reconcile contig orientations with scaffold AGP —
            # the AGP is authoritative for scaffolded contigs.
            agp_orients = orientations_from_agp(agp_lines)
            contig_orientations.update(agp_orients)
            for clf in classifications:
                if clf.original_name in agp_orients:
                    clf.reversed = agp_orients[clf.original_name]
    else:
        logger.info("Phase 16: Skipping scaffolding (use --scaffold to enable)")

    # --- Phase 17: Write FASTA outputs ---
    logger.phase("Phase 17: Writing FASTA outputs")
    compress_fasta = not args.uncompressed_fasta
    fasta_paths = write_classified_fastas(
        query_fasta=qry,
        classifications=classifications,
        contig_orientations=contig_orientations,
        output_prefix=outprefix,
        scaffolded_seqs=scaffolded_seqs if args.scaffold else None,
        compress=compress_fasta,
        threads=args.threads,
        constructed={
            getattr(organelle_calls, f"{org}_contig"): circle.sequence
            for org, circle in organelle_calls.circles.items()
            if getattr(organelle_calls, f"{org}_contig", None)
        },
    )

    # Per-subgenome splits (for polyploid pairwise synteny).  Pairwise synteny
    # runs on the scaffolds when present: the comparison report lays out its
    # pills from the AGP.
    written_outputs = list(fasta_paths.values())
    per_sg_chrs = write_per_subgenome_chrs_fastas(
        fasta_paths["chrs"], outprefix, threads=args.threads,
    )
    written_outputs.extend(per_sg_chrs.values())
    pairwise_fasta = fasta_paths["chrs"]
    if "chrs_scaffolds" in fasta_paths:
        pairwise_fasta = fasta_paths["chrs_scaffolds"]
        per_sg_chrs = write_per_subgenome_chrs_fastas(
            pairwise_fasta, outprefix, kind="chrs.scaffolds", threads=args.threads,
        )
        written_outputs.extend(per_sg_chrs.values())
        written_outputs.append(agp_path)

    stale = find_stale_outputs(outprefix, written_outputs)
    if stale:
        logger.warning(
            f"{len(stale)} FASTA/AGP file(s) at this output prefix were not written by "
            f"this run (earlier run with other settings or older dnadis file names): "
            + ", ".join(p.name for p in stale)
        )

    # --- Phase 18: Write summary TSV ---
    logger.phase("Phase 18: Writing summary TSV")
    summary_tsv = Path(str(outprefix) + ".contig_summary.tsv")

    write_contig_summary_tsv(
        output_path=summary_tsv,
        classifications=classifications,
        contig_orientations=contig_orientations,
        all_contig_lengths=qry_lengths,
        contig_total=ev.contig_total,
        contig_refs=ev.contig_refs,
        qlens_from_paf=ev.qlens_from_paf,
        qr_union_bp=ev.qr_union_bp,
        qr_matches=ev.qr_matches,
        qr_alnlen=ev.qr_alnlen,
        qr_ident=ev.qr_ident,
        qr_gene_count=ev.qr_gene_count,
        best_ref=best_ref,
        best_score=best_score,
        best_bp=best_bp,
        second_ref=second_ref,
        second_score=second_score,
        second_bp=second_bp,
        chr_like_minlen=chr_like_minlen,
        chimera_primary_frac=args.chimera_primary_frac,
        chimera_secondary_frac=args.chimera_secondary_frac,
        assign_min_frac=args.assign_min_frac,
        assign_min_ratio=args.assign_min_ratio,
        ref_norm_to_orig=ref_norm_to_orig,
        scaffold_confidences=scaffold_confidences if args.scaffold else None,
    )

    logger.done(f"Summary:           {summary_tsv}")
    logger.done(f"Ref lengths:       {ref_lengths_tsv}")

    # Write cobiont summary TSV with taxonomic lineage (for alluvial plot)
    # Use filtered cobionts (coverage >= threshold) for consistency with classification
    cobionts_tsv = Path(str(outprefix) + ".cobionts.tsv")
    if cobionts_filtered:
        write_cobiont_summary_tsv(
            output_path=cobionts_tsv,
            cobionts=cobionts_filtered,
            query_lengths=qry_lengths,
            depth_stats=depth_stats if depth_stats else None,
        )
        logger.done(f"Cobionts:      {cobionts_tsv}")

    clf_counts: Dict[str, int] = defaultdict(int)
    for clf in classifications:
        clf_counts[clf.classification] += 1
    logger.done("Classification summary:")
    for cat, count in sorted(clf_counts.items()):
        logger.info(f"       {cat}: {count}")

    # Build assembly result for cross-assembly comparison
    from dnadis.output.comparison import build_assembly_result
    result = build_assembly_result(
        assembly_name=assembly_name,
        assembly_path=qry,
        outprefix=outprefix,
        classifications=classifications,
        qry_lengths=qry_lengths,
        ref_lengths_norm=ref_ctx.ref_lengths_norm,
        ev=ev,
        cobionts_filtered=cobionts_filtered,
        chrC_contig=chrC_contig,
        chrM_contig=chrM_contig,
        # None leaves the array spans unknown: the consensus step did not run
        # (skipped, or it built no consensus from the seed hits)
        rdna_arrays=rdna_arrays if rdna_arrays_known else None,
        depth_stats=depth_stats,
        chimera_primary_frac=args.chimera_primary_frac,
        chimera_secondary_frac=args.chimera_secondary_frac,
        summary_tsv=summary_tsv,
        segments_tsv=segments_tsv,
        evidence_tsv=chain_summary_tsv,
        macro_blocks_tsv=macro_blocks_tsv,
        cobionts_tsv_path=cobionts_tsv if cobionts_filtered else None,
        rdna_annotations_tsv=rdna_annotations_tsv,
        rdna_arrays_tsv=rdna_arrays_tsv_path,
        agp_tsv=agp_path if args.scaffold and scaffolded_seqs else None,
        chrs_fasta=pairwise_fasta,
        per_subgenome_chrs=per_sg_chrs,
        compleasm_full=compleasm_full_result,
        compleasm_chrs=compleasm_chrs_result,
        compleasm_non_chrs=compleasm_non_chrs_result,
        synteny_mode=args.synteny_mode,
        qry_gaps=qry_gaps,
        organelle_ref_cov=organelle_calls.set_ref_coverage,
        organelle_ref_name=organelle_calls.ref_name,
        single_copy_depth=depth_baseline,
        heterozygosity=heterozygosity.rate if heterozygosity is not None else None,
    )
    result.rearrangements = rearrangement_calls
    result.rearrangements_tsv = rearrangements_tsv
    if depth_stats:
        regions_bed = work_dir / "read_depth" / "depth.regions.bed.gz"
        result.depth_regions_bed = regions_bed if regions_bed.exists() else None

    if not args.skip_plot:
        agp_tsv = result.agp_tsv
        cobiont_tsv_arg = cobionts_tsv if cobionts_filtered else None

        # Resolve compleasm summary paths for the report
        compleasm_chrs_sum = compleasm_chrs_result.summary_path if compleasm_chrs_result else None
        compleasm_non_sum = compleasm_non_chrs_result.summary_path if compleasm_non_chrs_result else None

        if not run_assembly_report(
            summary_tsv,
            ref_lengths_tsv,
            segments_tsv,
            chain_summary_tsv,
            macro_blocks_tsv,
            outprefix,
            chr_like_minlen,
            plot_suffix,
            args.synteny_mode,
            assembly_name=assembly_name,
            reference_name=args.reference_name,
            rdna_annotations_tsv=rdna_annotations_tsv,
            rdna_arrays_tsv=rdna_arrays_tsv_path,
            cobionts_tsv=cobiont_tsv_arg,
            agp_tsv=agp_tsv,
            gaps_bed=gaps_bed,
            compleasm_chrs_summary=compleasm_chrs_sum,
            compleasm_non_chrs_summary=compleasm_non_sum,
            reference_compleasm_tsv=(
                ref_ctx.compleasm.tsv() if ref_ctx.compleasm else None
            ),
            rearrangements_tsv=rearrangements_tsv,
            self_contained=not args.no_self_contained_html,
            heterozygosity=heterozygosity.rate if heterozygosity is not None else None,
        ):
            logger.error(
                "--plot failed: unified report could not be generated. "
                "Ensure Rscript, rmarkdown, and pandoc are installed."
            )

    end_phase_timing()
    logger.done(
        f"Pipeline wall-clock time: "
        f"{timedelta(seconds=round(time.monotonic() - pipeline_start))}"
    )
    return result


def run_outgroup_assembly(
    args,
    ref_ctx: "ReferenceContext",
    qry: Path,
    assembly_name: str,
    outprefix: Path,
    executor=None,
    cluster_config=None,
) -> "OutgroupAssembly":
    """Run the minimal pipeline for a phylogeny-only outgroup assembly.

    Only compleasm is run (on the full assembly) — no synteny, detection,
    classification, depth, scaffolding, or output files.  The result feeds the
    species tree via :func:`phylogeny.busco_extraction.build_outgroup_only_leaves`
    and is never added to the ``results`` list, so the outgroup stays out of
    comparison TSVs, pairwise synteny, and the HTML report.
    """
    from dnadis.models import OutgroupAssembly
    from dnadis.utils.distributed import LocalExecutor, ResourceSpec
    from dnadis.utils.logging_config import get_logger, set_assembly_context
    logger = get_logger("cli")
    set_assembly_context(assembly_name)
    pipeline_start = time.monotonic()
    logger.phase(f"Outgroup (phylogeny-only): compleasm for {assembly_name}")

    out_dir = outprefix.parent
    out_dir.mkdir(parents=True, exist_ok=True)

    if executor is None:
        executor = LocalExecutor()
    use_cluster = cluster_config is not None and cluster_config.enabled

    compleasm_threads = args.threads
    compleasm_spec = ResourceSpec()
    if use_cluster:
        from dnadis.utils.resource_estimation import estimate_compleasm_resources
        compleasm_spec = estimate_compleasm_resources(qry, cluster_config)
        compleasm_threads = compleasm_spec.cores

    compleasm_result = executor.submit(
        run_compleasm,
        fasta=qry,
        output_dir=out_dir / "compleasm",
        lineage=args.compleasm_lineage,
        threads=compleasm_threads,
        library_path=args.compleasm_library,
        compleasm_exe=args.compleasm_path,
        resource_spec=compleasm_spec if use_cluster else None,
    ).result()

    if compleasm_result is not None:
        logger.done(f"Compleasm (outgroup): {compleasm_result.summary_line()}")
    else:
        logger.warning(f"Outgroup {assembly_name!r}: compleasm produced no result")

    logger.done(
        f"Pipeline wall-clock time: "
        f"{timedelta(seconds=round(time.monotonic() - pipeline_start))}"
    )
    return OutgroupAssembly(
        assembly_name=assembly_name,
        assembly_path=qry,
        compleasm=compleasm_result,
    )


def _run_sister_pass(
    args,
    ref_ctx: ReferenceContext,
    results: list,
    assemblies: list,
    output_dir: Path,
    executor,
    cluster_config,
) -> list:
    """Run sister-assembly anchoring and rerun assemblies whose assignments change.

    Returns *results* with the rerun assemblies' results substituted; an
    assembly whose rerun fails keeps its first-pass result.
    """
    from dnadis.alignment.sister_anchoring import run_sister_anchoring
    from dnadis.utils.logging_config import clear_assembly_context, get_logger
    logger = get_logger("cli")
    clear_assembly_context()
    logger.phase("Sister-assembly anchoring (second pass)")

    calls = run_sister_anchoring(
        results,
        output_dir / "sister_anchoring",
        min_len=args.sister_min_len,
        max_ref_frac=args.sister_max_ref_frac,
        min_identity=args.sister_min_identity,
        min_aln=args.sister_min_aln,
        min_cov=args.sister_min_cov,
        min_agree=args.sister_min_agree,
        min_votes=args.sister_min_votes,
        min_ref_bp=args.sister_min_ref_bp,
        threads=args.threads,
        executor=executor,
        cluster_config=cluster_config,
    )
    rerun = [
        r for r in results
        if any(c.applies for c in calls.get(r.assembly_name, {}).values())
    ]
    if not rerun:
        logger.info("Sister anchoring: no assignments changed; no assemblies rerun")
        return results
    logger.info(
        f"Sister anchoring: rerunning {len(rerun)} assemblies with sister "
        f"assignments: {', '.join(r.assembly_name for r in rerun)}"
    )

    inputs = {name: (path, name, reads) for path, name, reads in assemblies}

    def _rerun(name: str):
        path, _name, reads = inputs[name]
        logger.phase(f"=== Assembly: {name} (sister-anchoring rerun) ===")
        return run_assembly(
            args, ref_ctx, path, name, reads, output_dir / name / name,
            executor=executor, cluster_config=cluster_config,
            sister_calls=calls[name],
        )

    replaced = {}
    names = [r.assembly_name for r in rerun]
    if cluster_config.enabled and len(names) > 1:
        from concurrent.futures import ThreadPoolExecutor as _ThreadPoolExecutor
        with _ThreadPoolExecutor(max_workers=len(names)) as pool:
            futs = {name: pool.submit(_rerun, name) for name in names}
        for name, fut in futs.items():
            try:
                replaced[name] = fut.result()
            except Exception as e:
                logger.error(
                    f"Sister-anchoring rerun of '{name}' failed; keeping first-pass "
                    f"result: {e}\n{traceback.format_exc()}"
                )
    else:
        for name in names:
            try:
                replaced[name] = _rerun(name)
            except Exception as e:
                logger.error(
                    f"Sister-anchoring rerun of '{name}' failed; keeping first-pass result: {e}"
                )
    return [replaced.get(r.assembly_name, r) for r in results]


def _run_fusion_misjoin_check(
    args,
    results: list,
    assemblies: list,
    output_dir: Path,
    executor,
    cluster_config,
    telomere_motif: Optional[str] = None,
    run_paths: Optional[Dict[str, Path]] = None,
) -> None:
    """Fill the ``misjoin_*`` columns of the fusion rows of each rearrangements.tsv.

    Runs ``dnadis misjoin identify`` on the contigs with a fusion call, with
    every other assembly of the run as a sister, and the reads of
    ``assess.evidence_bams()``; with the ``--misjoin-*`` settings of the
    assessment where *args* has them (``dnadis scaffold``: identify parameters,
    ``--misjoin-derived``, ``--misjoin-same-run-sisters``,
    ``--misjoin-exclude-sister``).  ``dnadis assess`` calls every contig instead
    (``assess.run_misjoin_calls()``); this check serves the bare command and
    ``dnadis scaffold``.  A failure is logged and leaves the columns empty.
    """
    from dnadis.assess import evidence_bams
    from dnadis.misjoin import sisters as sis
    from dnadis.misjoin.fusion_check import run_fusion_misjoin_check
    from dnadis.misjoin.identify import IdentifyParams
    from dnadis.utils.logging_config import clear_assembly_context, get_logger
    logger = get_logger("cli")
    clear_assembly_context()
    logger.phase("Misjoin check of fusion calls (sister assemblies)")

    inputs = {name: Path(path) for path, name, _ in assemblies}
    outputs, rearr, fastas = {}, {}, {}
    for r in results:
        name = r.assembly_name
        outputs[name] = sis.AssemblyOutputs(name, Path(r.outprefix).parent)
        if r.rearrangements_tsv:
            rearr[name] = Path(r.rearrangements_tsv)
        if name in inputs:
            fastas[name] = inputs[name]
    bams = evidence_bams(results, assemblies, args.keep_depth_bam)
    motif = telomere_motif if telomere_motif is not None else IdentifyParams().telomere_motif
    try:
        pairs, same_run_sisters, excluded = [], False, []
        if hasattr(args, "misjoin_min_block_bp"):
            # dnadis scaffold: the misjoin settings of the assessment
            from dnadis.misjoin.cli import identify_params_from_args, parse_derived
            params = identify_params_from_args(args, motif, prefix="misjoin-")
            pairs = parse_derived(args.misjoin_derived, flag="--misjoin-derived")
            same_run_sisters = args.misjoin_same_run_sisters
            excluded = list(args.misjoin_exclude_sister)
        else:
            params = IdentifyParams(telomere_motif=motif)
        run_fusion_misjoin_check(
            outputs, rearr, output_dir / "misjoin_work", fastas=fastas, bams=bams,
            params=params,
            threads=args.threads, executor=executor, cluster_config=cluster_config,
            run_paths=run_paths, derived_pairs=pairs, same_run_sisters=same_run_sisters,
            exclude_sisters=excluded,
        )
    except (Exception, SystemExit) as e:
        logger.error(f"Misjoin check of fusion calls failed; misjoin_* columns left "
                     f"empty: {e}\n{traceback.format_exc()}")


# ---------------------------------------------------------------------------
# Pipeline parser, argument checks, run
# ---------------------------------------------------------------------------
def build_pipeline_parser(command: str = "dnadis") -> argparse.ArgumentParser:
    """Parser of the pipeline options.

    ``command`` is ``assess``, ``scaffold`` or ``dnadis`` (the bare command,
    deprecated): ``assess`` has no scaffolding options and adds the misjoin
    step's, ``scaffold`` takes its inputs from an assessment's results folder.
    """
    descriptions = {
        "assess": (
            "Classify the contigs of one or more assemblies against a reference "
            "(synteny, organelles, rDNA, cobionts, read depth, telomeres), call misjoins "
            "with the other assemblies and the reads, and with --break split the contigs "
            "at the confirmed ones. The run record RESULTS/dnadis_run.json is what "
            "'dnadis scaffold RESULTS' reads."
        ),
        "scaffold": (
            "Scaffold the chromosome contigs of an assessed results folder against the "
            "reference, in RESULTS/scaffold/: the pipeline runs again with the "
            "assessment's settings, on each assembly's broken FASTA (assess --break or "
            "misjoin break --results) where it has one, else on its input FASTA. "
            "Pipeline options given here override the recorded ones."
        ),
        "dnadis": (
            "Genome assembly comprehension and curation tool for contig classification "
            "using synteny evidence (protein-anchored or nucleotide whole-genome "
            "alignment). Running it without a subcommand is deprecated: use "
            "'dnadis assess' (and 'dnadis scaffold' instead of --scaffold)."
        ),
    }
    p = argparse.ArgumentParser(
        prog=None if command == "dnadis" else f"dnadis {command}",
        description=descriptions[command],
        epilog=(
            "Subcommands:\n"
            "  dnadis.py assess -r REF (-q FASTA | --fofn TSV) -o RESULTS  classify contigs, call misjoins\n"
            "  dnadis.py scaffold RESULTS                    scaffold the assessed assemblies (RESULTS/scaffold/)\n"
            "  dnadis.py misjoin identify RESULTS            call misjoins in a results folder\n"
            "  dnadis.py misjoin break --results RESULTS -a NAME  split contigs at the called breaks\n"
            "  dnadis.py cleanup RESULTS                     remove bulky intermediates after a run"
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )

    # =========================================================================
    # Required arguments (single-assembly mode)
    # =========================================================================
    req = p.add_argument_group("Required arguments")
    req.add_argument("-r", "--ref", type=_validate_input_path, required=True, help="Reference assembly FASTA (plain or gzipped; chrNA/chrNP/etc.)")
    req.add_argument("-q", "--query", type=_validate_input_path, default=None, help="Query assembly FASTA (single-assembly mode; plain or gzipped)")
    req.add_argument("-o", "--output-dir", type=str, required=True, help="Output directory (reference/ and per-assembly subdirectories created inside)")
    req.add_argument(
        "--ref-gff3",
        type=_validate_input_path,
        required=False,  # Only required for --synteny-mode protein
        help="Reference GFF3 with protein-coding gene annotations. "
        "Required for --synteny-mode protein. "
        "Used to extract proteins (gffread) and run protein-anchor synteny blocks (miniprot).",
    )

    # =========================================================================
    # Multi-assembly mode
    # =========================================================================
    multi = p.add_argument_group("Multi-assembly mode")
    multi.add_argument(
        "--fofn", type=_validate_input_path, default=None,
        help="File-of-filenames: TSV with optional header (column [path] required, [name]/[reads] optional). Without a header, columns are read positionally as path, name, reads.",
    )
    multi.add_argument(
        "--assembly-dir", type=_validate_input_dir, default=None,
        help="Directory of FASTA files to process as multiple assemblies",
    )
    multi.add_argument(
        "--skip-fusion-misjoin-check", action="store_true",
        help="Skip the misjoin check of fusion calls against the other assemblies "
             "(dnadis misjoin identify on contigs with a fusion call; fills the misjoin_* "
             "columns of rearrangements.tsv). Runs by default in multi-assembly mode.",
    )

    sister = p.add_argument_group(
        "Sister-assembly anchoring (multi-assembly second pass)",
        "Contigs with few reference anchors (e.g. transposon-dense sequence the "
        "reference lacks) are aligned to the confidently assigned contigs of the "
        "other assemblies, which vote for their chromosome. A vote outside the "
        "chromosomes the reference supports for the contig is reported as a "
        "conflict and not applied. Assemblies whose assignments change are rerun.",
    )
    sister.add_argument(
        "--sister-anchoring", action="store_true",
        help="Run the sister-assembly anchoring pass (multi-assembly mode only). Off by default.",
    )
    sister.add_argument(
        "--sister-min-len", type=int, default=100_000,
        help="Minimum contig length to revisit [100000]",
    )
    sister.add_argument(
        "--sister-max-ref-frac", type=float, default=0.25,
        help="Contigs with less than this fraction of their length aligned to the reference "
             "are revisited; chromosome contigs at or above it serve as anchors [0.25]",
    )
    sister.add_argument(
        "--sister-min-identity", type=float, default=0.98,
        help="Minimum gap-compressed identity of a sister alignment [0.98]",
    )
    sister.add_argument(
        "--sister-min-aln", type=int, default=10_000,
        help="Minimum sister alignment block length (bp) [10000]",
    )
    sister.add_argument(
        "--sister-min-cov", type=float, default=0.20,
        help="Minimum fraction of the contig a sister's hits must cover to vote [0.20]",
    )
    sister.add_argument(
        "--sister-min-agree", type=float, default=0.75,
        help="Minimum fraction of voting sisters that must agree [0.75]",
    )
    sister.add_argument(
        "--sister-min-votes", type=int, default=2,
        help="Minimum number of agreeing sister assemblies for a call [2]",
    )
    sister.add_argument(
        "--sister-min-ref-bp", type=int, default=10_000,
        help="Chained reference alignment (bp) that makes a chromosome one of the contig's "
             "reference candidates; sister calls must fall on one of them [10000]",
    )

    # =========================================================================
    # Common options
    # =========================================================================
    common = p.add_argument_group("Common options")
    common.add_argument("-t", "--threads", type=_positive_int, default=8, help="Threads for minimap2/miniprot [8]")
    common.add_argument("--skip-plot", action="store_true", help="Skip unified HTML report generation")
    common.add_argument(
        "--uncompressed-fasta", action="store_true",
        help="Write classified FASTA outputs uncompressed (*.fasta). "
             "Default: bgzip-compressed (*.fasta.gz), indexable with samtools faidx.",
    )
    common.add_argument("--no-self-contained-html", action="store_true",
                        help="Produce non-self-contained HTML reports (HTML + companion _files/ directory). "
                             "Default: self-contained (all resources embedded in a single portable file).")
    common.add_argument("--assembly-name", type=str, default="", metavar="NAME", help="Assembly name for plot subtitles (default: omitted)")
    common.add_argument("--reference-name", type=str, default="", metavar="NAME", help="Reference name for plot subtitles (default: derived from reference filename)")
    common.add_argument("--comparison-name", type=str, default="comparison", metavar="NAME", help="Prefix for multi-assembly comparison output files (default: comparison)")
    common.add_argument(
        "--assembly-sort-order",
        choices=["input", "identity"],
        default="identity",
        help="Assembly ordering in comparison report: 'identity' (default) sorts by descending identity-weighted reference coverage (per nuclear reference chromosome, the share of it covered by its best copy among the chrom_assigned contigs, capped at 1, times their identity; averaged over chromosomes weighted by length, so missing chromosomes count 0, except a sex chromosome the assembly lacks while holding another; in protein mode this metric is undefined and the sort falls back to mean identity); 'input' preserves FOFN/directory order",
    )
    common.add_argument("-v", "--verbose", action="store_true", help="Enable verbose (DEBUG level) logging")
    common.add_argument("--quiet", action="store_true", help="Suppress INFO messages (only show warnings and errors)")
    common.add_argument("--log-file", type=str, default=None, metavar="PATH", help="Also write logs to this file")
    common.add_argument("--config", type=Path, default=None, metavar="TOML", help="Load configuration from TOML file (CLI args override)")
    common.add_argument("--dump-config", action="store_true", help="Print TOML config template and exit")
    common.add_argument(
        "-C", "--chr-like-minlen", type=int, default=None,
        help="Minimum contig length (bp) to be considered chromosome-like. Default: 25%% of smallest nuclear ref chromosome.",
    )
    common.add_argument(
        "--add-subgenome-suffix", type=str, default=None,
        help="Add this suffix to contig names when reference has no subgenome identifiers (e.g., 'A' -> chr5A)",
    )
    common.add_argument(
        "--ref-id-pattern",
        action="append",
        default=None,
        help=(
            "Regex for reference IDs with named group 'chrom' and optional 'sg'. "
            "May be provided multiple times; tried in order. "
            "Example: --ref-id-pattern '^(?P<chrom>chr\\d+)(?P<sg>[AB])$' for chr1A/chr1B style. "
            "If unset, presets handle chrN[A-Z], chrN(At|Dt), chrN, and chrX/Y/Z/W patterns (chrU/V when both are present; none in chrI, chrII... references)."
        ),
    )

    # =========================================================================
    # Read depth analysis
    # =========================================================================
    depth_grp = p.add_argument_group("Read depth analysis")
    depth_grp.add_argument(
        "--reads", type=_validate_input_path, default=None,
        help="Reads for depth analysis (FASTQ/BAM/CRAM). Auto-detects format and alignment status.",
    )
    depth_grp.add_argument(
        "--reads-type", choices=["lrhq", "r9", "sr"], default="lrhq",
        help="Read type for mapping: lrhq (HiFi/ONT Q20+: lr:hqae; see --depth-fast-chaining), "
             "r9 (map-ont), sr (sr) [lrhq]",
    )
    depth_grp.add_argument(
        "--skip-depth", action="store_true",
        help="Skip depth analysis even if --reads provided.",
    )
    depth_grp.add_argument(
        "--depth-window-size", type=int, default=1000,
        help="Window size for depth calculation [1000]",
    )
    depth_grp.add_argument(
        "--depth-fast-chaining", action=argparse.BooleanOptionalAction, default=True,
        help="With lrhq reads, align with plain DP chaining and a lower "
             "minimizer occurrence cap (lr:hqae --rmq=no -U50,200): 2-2.75x less mapping CPU in "
             "maize, same depth, ~25%% fewer supplementary alignments in the BAM. "
             "--no-depth-fast-chaining uses lr:hqae unchanged [on]",
    )
    depth_grp.add_argument(
        "--depth-target-coverage", type=float, default=0,
        help="Sample reads to this coverage of the assembly (e.g. 20) while streaming them to "
             "the mapper (0: all reads) [0]",
    )
    depth_grp.add_argument(
        "--depth-sampling", choices=["bernoulli", "head"], default="bernoulli",
        help="How --depth-target-coverage samples: bernoulli keeps each read with a fixed "
             "probability (seeded; reads the whole file), head takes reads from the start of "
             "the file (reads less, but biased when the file joins runs or samples that differ, "
             "and wrong for reads in genome order; a head sample that covers under half of the "
             "large contigs is redone with bernoulli) [bernoulli]",
    )
    depth_grp.add_argument(
        "--keep-depth-bam",
        action="store_true",
        help="Keep the read alignments after depth analysis (the alignment to the "
             "assembly and, with --haplotype-alignment, the per-haplotype one); "
             "default: removed once the copy read test and heterozygosity have run",
    )
    depth_grp.add_argument(
        "--haplotype-alignment", choices=["auto", "on", "off"], default="auto",
        help="For an assembly holding both haplotypes in one FASTA (contig names "
             "matching --haplotype-pattern give two or more haplotypes, each with "
             ">= 10%% of the bp), also align the reads to each haplotype's contigs "
             "separately and merge them (each read once per haplotype): reads that "
             "align with MAPQ 0 where the haplotypes are nearly identical then place "
             "uniquely. That alignment gives the read evidence for misjoin calls and "
             "heterozygosity; depth comes from the alignment to the whole assembly. "
             "Each haplotype is another alignment pass over the reads. auto: when "
             "haplotypes are found and under half of the reads in the alignment to "
             "the whole assembly place at MAPQ >= 20 (an assembly that kept one copy "
             "of each region carries the names, but its reads place); on: required "
             "(error without them); off: never. Without it, heterozygosity of such an "
             "assembly is left empty [auto]",
    )
    depth_grp.add_argument(
        "--haplotype-pattern", default=DEFAULT_HAPLOTYPE_PATTERN, metavar="REGEX",
        help="Regex searched in contig names whose one capture group is the haplotype "
             f"(hifiasm h1tg.../h2tg...) [{DEFAULT_HAPLOTYPE_PATTERN}]",
    )

    # =========================================================================
    # Synteny mode selection
    # =========================================================================
    synteny = p.add_argument_group("Synteny mode")
    synteny.add_argument(
        "--synteny-mode",
        choices=["protein", "nucleotide"],
        default="nucleotide",
        help="Synteny evidence source for classification. "
        "nucleotide: Use minimap2 whole-genome nucleotide alignment with permissive chaining "
        "for chromosome-scale structural composition analysis. Creates megabase-scale blocks "
        "by chaining through repetitive regions. Suitable for both within-species and cross-species comparisons. "
        "protein: Use miniprot protein-anchored synteny (requires --ref-gff3); "
        "rearrangement calls are coarse and do not separate homeologs. "
        "[nucleotide]",
    )

    # =========================================================================
    # Pipeline phase toggles
    # =========================================================================
    toggles = p.add_argument_group("Pipeline phase toggles")
    toggles.add_argument("--skip-organelles", action="store_true", help="Skip organelle detection.")
    toggles.add_argument("--skip-rdna", action="store_true", help="Skip rDNA detection.")
    toggles.add_argument(
        "--gc-satellite-mask", action=argparse.BooleanOptionalAction, default=True,
        help="Leave satellite arrays (tandem repeats such as maize knobs and centromeric "
             "arrays, found from 15-mer repetition in 10 kb windows) out of the GC behind "
             "gc_deviation and the GC baselines, as rDNA arrays are; gc_content stays "
             "whole-contig [on]",
    )
    toggles.add_argument("--skip-cobionts", action="store_true", help="Skip cobiont detection.")

    # =========================================================================
    # External tool paths
    # =========================================================================
    tools = p.add_argument_group("External tool paths")
    tools.add_argument("--miniprot", default="miniprot", help="miniprot executable [miniprot]")
    tools.add_argument("--miniprot-args", default="", help='Extra args for miniprot (e.g. "-G 200k" to increase max intron size for plants with large introns) [none]')

    # =========================================================================
    # Reference inputs for classification
    # =========================================================================
    refs = p.add_argument_group("Reference inputs for classification")
    refs.add_argument(
        "--chrC-ref", type=str, default=None,
        help="Chloroplast reference FASTA. Default: extract chrC from --ref if present.",
    )
    refs.add_argument(
        "--chrM-ref", type=str, default=None,
        help="Mitochondrion reference FASTA. Default: extract chrM from --ref if present.",
    )
    refs.add_argument(
        "--rdna-ref", type=str, default=None,
        help="rDNA reference FASTA, or a bundled 45S rDNA unit: 'arabidopsis' (the default) "
        "or 'human'.",
    )
    refs.add_argument(
        "--centrifuger-idx", type=str, default=None,
        help="Path prefix to centrifuger index for cobiont screening.",
    )

    # =========================================================================
    # Thresholds: Chromosome assignment
    # =========================================================================
    chr_thresh = p.add_argument_group("Thresholds: Chromosome assignment")
    chr_thresh.add_argument(
        "--assign-min-frac", type=float, default=0.10,
        help="Min union-bp/contig_len to accept assignment [0.10]",
    )
    chr_thresh.add_argument(
        "--assign-min-ratio", type=float, default=1.25,
        help="Min best/second score ratio for unambiguous assignment [1.25]",
    )
    chr_thresh.add_argument(
        "-P", "--chimera-primary-frac", type=float, default=0.8,
        help="Primary fraction threshold for chimera detection [0.8]",
    )
    chr_thresh.add_argument(
        "-S", "--chimera-secondary-frac", type=float, default=0.2,
        help="Secondary fraction threshold for chimera detection [0.2]",
    )
    chr_thresh.add_argument(
        "--low-ref-span-threshold", type=float, default=0.75,
        help="Fraction of ref chrom that must be spanned by syntenic blocks [0.75]",
    )

    # =========================================================================
    # Thresholds: Synteny block building
    # =========================================================================
    block_thresh = p.add_argument_group("Thresholds: Synteny block building")
    block_thresh.add_argument(
        "--assign-minlen", type=int, default=10_000,
        help="Min alignment span for nucleotide synteny block building [10000]",
    )
    block_thresh.add_argument(
        "--assign-minlen-protein", type=int, default=150,
        help="Min target span for protein-anchor synteny block building [150]",
    )
    block_thresh.add_argument(
        "--assign-minmapq", type=int, default=0,
        help="Min MAPQ for block building [0]",
    )
    block_thresh.add_argument(
        "--assign-min-ident", type=float, default=0.0,
        help="Min chain identity (gap-compressed in nucleotide mode, matches/aln_len in protein mode) [0.0]",
    )
    block_thresh.add_argument(
        "--assign-tp", choices=["P", "PI", "ALL"], default="PI",
        help="(nt-synteny) Which tp tags: P=primary, PI=primary+supp, ALL=all [PI]",
    )

    # =========================================================================
    # Thresholds: Chain scoring
    # =========================================================================
    chain_thresh = p.add_argument_group("Thresholds: Chain scoring")
    chain_thresh.add_argument(
        "--chain-q-gap", type=int, default=200_000,
        help="Max query gap between blocks in chain [200000]",
    )
    chain_thresh.add_argument(
        "--chain-r-gap", type=int, default=400_000,
        help="Max ref gap between blocks in chain [400000]",
    )
    chain_thresh.add_argument(
        "--chain-diag-slop", type=int, default=150_000,
        help="Max diagonal drift in chain [150000]",
    )
    chain_thresh.add_argument(
        "--assign-chain-min-bp", type=int, default=0,
        help="Min chain union-bp to keep [0]",
    )
    chain_thresh.add_argument(
        "--assign-chain-score", choices=["matches", "qbp_ident", "matches_ident"], default="matches",
        help="How to score each chain [matches]",
    )
    chain_thresh.add_argument(
        "--assign-chain-topk", type=int, default=3,
        help="Sum top-K chain scores per contig/ref [3]",
    )
    chain_thresh.add_argument(
        "--assign-ref-score", choices=["topk", "all"], default="all",
        help="Score per ref: topk or all kept chains [all]",
    )

    # =========================================================================
    # Thresholds: Protein-anchor (miniprot) gates
    # =========================================================================
    prot_thresh = p.add_argument_group("Thresholds: Protein-anchor (miniprot) gates")
    prot_thresh.add_argument(
        "--miniprot-min-genes", type=int, default=3,
        help="Min unique genes for best ref assignment [3]",
    )
    prot_thresh.add_argument(
        "--miniprot-min-segments", type=int, default=5,
        help="Min number of synteny segments in protein mode (nucleotide mode uses ≥1) [5]",
    )
    prot_thresh.add_argument(
        "--min-span-frac", type=float, default=0.20,
        help="Min span fraction of contig for chromosome assignment (both modes) [0.20]",
    )
    prot_thresh.add_argument(
        "--min-synteny-span", type=int, default=50_000,
        help="Min synteny-block span in bp for chromosome assignment gates "
             "(both modes); also the minimum span of a rearrangement call "
             "(protein-mode calls also need >= 3 genes) [50000]",
    )

    # =========================================================================
    # Thresholds: Organelle detection
    # =========================================================================
    org_thresh = p.add_argument_group("Thresholds: Organelle detection")
    org_thresh.add_argument(
        "--organelle-min-ref-cov", type=float, default=0.95,
        help="Min fraction of the chrC/chrM reference covered by one contig for "
             "organelle_complete; for chrC each contig position counts once, so "
             "an inverted-repeat copy covers one reference copy [0.95]",
    )
    org_thresh.add_argument(
        "--organelle-min-cov", type=float, default=0.90,
        help="Min fraction of a contig aligned to the organelle reference for "
             "organelle_complete and organelle_partial [0.90]",
    )
    org_thresh.add_argument(
        "--organelle-set-min-ref-cov", type=float, default=0.90,
        help="When no single contig passes, min combined reference coverage of "
             "the fewest contigs that together cover the organelle; they are "
             "called organelle_partial [0.90]",
    )
    org_thresh.add_argument(
        "--chrC-min-len-ratio", type=float, default=0.90,
        help="Min contig/reference length ratio for a complete chrC [0.90]",
    )
    org_thresh.add_argument(
        "--chrC-max-len-ratio", type=float, default=1.50,
        help="Max contig/reference length ratio for a complete chrC; longer "
             "contigs are concatemers [1.50]",
    )
    org_thresh.add_argument(
        "--chrC-max-end-gap", type=int, default=1000,
        help="Max reference bp between the two ends of a chrC contig (linear or "
             "marked circular by the assembler) "
             "for a complete chrC; contigs whose ends overlap are trimmed to "
             "one copy [1000]",
    )
    org_thresh.add_argument(
        "--organelle-layout", choices=("refseq", "reference", "assembled"), default="refseq",
        help="How complete organelles are written. refseq: a circular plastome "
             "starts at the first base of its large single-copy region, at the end "
             "next to psbA, and reads into it (psbA on the minus strand), as RefSeq "
             "plastomes do, from its own inverted repeats and psbA (found with "
             "miniprot); the plastome reference is put in that layout too; other "
             "circular organelles take the reference's strand and start, linear "
             "contigs its strand. reference: the reference's strand and start "
             "(linear contigs: its strand), reference used as given. assembled: "
             "as the assembler wrote them. The small single-copy region is never "
             "inverted [refseq]",
    )
    org_thresh.add_argument(
        "--chrM-min-len-ratio", type=float, default=0.50,
        help="Min contig/reference length ratio for a complete chrM. Low "
             "because a mitochondrial reference can carry repeat copies that "
             "the assembly collapses [0.50]",
    )
    org_thresh.add_argument(
        "--chrM-max-len-ratio", type=float, default=3.00,
        help="Max contig/reference length ratio for a complete chrM. High "
             "because mitogenome size varies within a species and an assembly "
             "can walk its repeat-mediated recombination graph [3.00]",
    )
    org_thresh.add_argument(
        "--organelle-same-genome-identity", type=float, default=0.99,
        help="Min identity at which complete organelle candidates "
             "count as one genome. When candidates come from more than one "
             "genome (e.g. a second species' plastome in the sample), the one "
             "with the most read bases is used with --reads; without reads, "
             "the one with at least twice the assembled sequence of the next, "
             "else all are ranked together [0.99]",
    )
    org_thresh.add_argument(
        "--chrM-master-circle", choices=("auto", "off"), default="off",
        help="auto: replace the chrM call with one circle built from every "
             "contig assigned to chrM (a repeat-collapsed de Bruijn graph, the "
             "shortest closed walk through it; with --reads, read depth sets "
             "repeat copy numbers and drops unsupported sequence), when the "
             "call is a partial set or its contig is longer than "
             "--chrM-circle-min-ratio x the reference; the chrM contig is "
             "written whole to the organelle_fragments FASTA as chrM_walk. "
             "Needs scipy. off: the chosen contig(s) as assembled [off]",
    )
    org_thresh.add_argument(
        "--chrM-circle-min-ratio", type=float, default=1.2,
        help="With --chrM-master-circle auto: min length ratio of a complete "
             "chrM contig to the reference for building the circle [1.2]",
    )
    org_thresh.add_argument(
        "--chrM-circle-max-input-ratio", type=float, default=4.0,
        help="With --chrM-master-circle auto: no circle when the chrM contigs "
             "total more than this x the reference (more than one mitogenome "
             "assigned, e.g. nuclear copies) [4.0]",
    )
    org_thresh.add_argument(
        "--organelle-graph-k", type=int, default=1001,
        help="k (odd) of the chrM graph: repeats of at least k bp collapse into "
             "one node [1001]",
    )
    org_thresh.add_argument(
        "--organelle-repeat-max-div", type=float, default=0.01,
        help="Repeat copies in the chrM graph that differ by at most this "
             "fraction are made identical (the copy with more input copies "
             "is kept) [0.01]",
    )
    for removed in ("--chrC-len-tolerance", "--chrM-len-tolerance"):
        org_thresh.add_argument(  # replaced by the min/max length ratios
            removed, action=_RemovedOrganelleTolerance, default=argparse.SUPPRESS,
            help=argparse.SUPPRESS,
        )

    # =========================================================================
    # Thresholds: rDNA detection
    # =========================================================================
    rdna_thresh = p.add_argument_group("Thresholds: rDNA detection")
    rdna_thresh.add_argument(
        "--rdna-min-cov", type=float, default=0.50,
        help="Min query coverage for rDNA classification [0.50]",
    )
    rdna_thresh.add_argument(
        "--skip-rdna-consensus", action="store_true",
        help="Skip building a consensus 45S rDNA and annotating rDNA loci.",
    )
    rdna_thresh.add_argument(
        "--rdna-ref-features", type=str, default=None, metavar="TSV",
        help="Sub-feature coordinate TSV for the rDNA reference (columns: feature, start, end; "
        "1-based inclusive). Used to place the rRNA genes on the rDNA consensus when Infernal "
        "is unavailable. Default: the bundled TSV of a bundled --rdna-ref.",
    )
    rdna_thresh.add_argument(
        "--rdna-unit-range", type=str, default=None, metavar="MIN-MAX",
        help="Length range of the species' whole rDNA repeat unit (transcribed region + IGS) "
        "in bp, e.g. 30000-60000; bounds repeat period detection and array joining. "
        "Default: the bundled reference's range (arabidopsis 5000-25000, human 30000-60000), "
        "5000-25000 for a FASTA.",
    )

    # =========================================================================
    # Thresholds: Chromosome debris detection
    # =========================================================================
    chr_debris_thresh = p.add_argument_group("Thresholds: Chromosome debris detection")
    chr_debris_thresh.add_argument(
        "--chr-debris-min-cov", type=float, default=0.80,
        help="Min query coverage for detecting duplicates of assembled chromosomes [0.80]",
    )
    chr_debris_thresh.add_argument(
        "--chr-debris-min-identity", type=float, default=0.98,
        help="Min gap-compressed identity (primary alignments) vs assembled chromosomes [0.98]",
    )
    chr_debris_thresh.add_argument(
        "--fragment-debris-min-identity", type=float, default=None,
        help="Min chain identity vs the reference for a sub-chromosome-length contig whose "
             "reference footprint lies within a longer placed contig's to become chrom_debris "
             "instead of chrom_fragment [0.98 gap-compressed in nucleotide mode, "
             "0.90 amino-acid in protein mode]",
    )
    chr_debris_thresh.add_argument(
        "--haplotig-min-identity", type=float, default=0.97,
        help="Min gap-compressed identity between a contig and the chromosome region it "
             "copies for haplotypic_duplication; below it a half-depth copy is extra_copy "
             "(lower it for haplotypes of a divergent hybrid) [0.97]",
    )
    chr_debris_thresh.add_argument(
        "--haplotig-max-depth-sum", type=float, default=1.30,
        help="Max depth of a contig plus the chromosome region it copies, relative to "
             "single-copy depth, for haplotypic_duplication (an allelic pair carries one "
             "chromosomal depth between its copies; a higher sum is a third copy, "
             "extra_copy) [1.30]",
    )

    # =========================================================================
    # Circular elements (extrachromosomal circular DNA candidates)
    # =========================================================================
    circular_grp = p.add_argument_group("Circular elements")
    circular_src = circular_grp.add_mutually_exclusive_group()
    circular_src.add_argument(
        "--circular-fasta", type=str, default="", metavar="FASTA",
        help="FASTA of circular contigs (e.g. hifiasm *.p_ctg.circ.fasta.gz); "
             "its sequence names mark the circular set. Auto-detected as a "
             "*.circ.fasta* sibling of the query if not given.",
    )
    circular_src.add_argument(
        "--circular-list", type=str, default="", metavar="FILE",
        help="Text file of circular contig names, one per line.",
    )

    # =========================================================================
    # Thresholds: Cobiont detection
    # =========================================================================
    cobiont_thresh = p.add_argument_group("Thresholds: Cobiont detection")
    cobiont_thresh.add_argument(
        "--cobiont-min-score", type=int, default=1000,
        help="Min centrifuger score for cobiont classification (~1kb matching sequence with k=31) [1000]",
    )
    cobiont_thresh.add_argument(
        "--cobiont-min-coverage", type=float, default=0.50,
        help="Min query coverage for cobiont classification (low coverage may indicate conserved genes rather than a true cobiont) [0.50]",
    )

    # =========================================================================
    # Thresholds: Reference-based debris detection
    # =========================================================================
    debris_thresh = p.add_argument_group("Thresholds: Reference-based debris detection")
    debris_thresh.add_argument(
        "--debris-min-cov", type=float, default=0.50,
        help="Min alignment coverage vs reference for reference-based debris detection [0.50]",
    )
    debris_thresh.add_argument(
        "--debris-min-protein-hits", type=int, default=2,
        help="Min miniprot protein hits for debris [2]",
    )

    # =========================================================================
    # Minimap2 tuning (for --synteny-mode nucleotide)
    # =========================================================================
    mm2_tune = p.add_argument_group("Minimap2 tuning (for --synteny-mode nucleotide)")
    mm2_tune.add_argument("-x", "--preset", default="asm20", help="minimap2 preset [asm20]")
    mm2_tune.add_argument("-k", "--kmer", type=int, default=None, help="minimap2 k-mer size")
    mm2_tune.add_argument("-w", "--window", type=int, default=None, help="minimap2 minimizer window size")

    # =========================================================================
    # Chromosome-scale detection and subgenome inference
    # =========================================================================
    fl_grp = p.add_argument_group("Chromosome-scale detection and subgenome inference")
    fl_grp.add_argument(
        "--chr-scale-ref-coverage", type=float, default=0.70,
        help="Reference span coverage at which a chrom_assigned contig without "
             "telomeres at both ends counts as chromosome-scale (named without "
             "an _f suffix) [0.70]",
    )
    fl_grp.add_argument(  # earlier name
        "--full-length-ref-coverage", dest="chr_scale_ref_coverage", type=float,
        default=argparse.SUPPRESS, help=argparse.SUPPRESS,
    )
    fl_grp.add_argument(
        "--skip-telomeres", action="store_true",
        help="Skip telomere detection (enabled by default)",
    )
    fl_grp.add_argument(
        "--telomere-motif", type=str, default=None,
        help="Telomere repeat unit, any rotation or strand (TTTAGGG for most plants, "
             "TTAGGG for vertebrates). Default: found from the reference sequence "
             "ends with tidk (TTTAGGG without tidk)",
    )
    fl_grp.add_argument(
        "--telomere-caller", choices=("auto", "tidk", "builtin"), default="auto",
        help="Telomere caller: tidk ends (error-tolerant; tidk >= 0.5.0), the "
             "built-in caller (exact repeat runs, same end rules), or auto (tidk "
             "when installed) [auto]",
    )
    fl_grp.add_argument(
        "--telomere-max-offset", type=_nonneg_int, default=1000,
        help="Telomere arrays beginning further than this from the contig end "
             "are reported as not_terminal in contig_summary.tsv (still "
             "telomeres; the sequence beyond is usually an assembly tail) [1000]",
    )
    fl_grp.add_argument(
        "--telomere-window", type=_positive_int, default=10000,
        help="Window size at contig ends to search for telomeres [10000]",
    )
    fl_grp.add_argument(
        "--telomere-min-repeats", type=int, default=3,
        help="Minimum consecutive telomere repeats counted as a run (built-in "
             "caller) [3]",
    )
    fl_grp.add_argument(
        "--telomere-min-bp", type=int, default=200,
        help="Minimum bp of a telomere array within the end window to call a "
             "telomere [200]",
    )
    fl_grp.add_argument(
        "--subgenome-k", type=float, default=1.0,
        help="Multiplier for std_dev-based query subgenome clustering threshold [1.0]",
    )
    fl_grp.add_argument(
        "--contig-sets", action="append", default=[], metavar="[NAME=]FILE|haplotypes",
        help="Sets of contigs that hold one copy each of the reference chromosomes "
             "(lineage sets, haplotypes), when one FASTA holds close copies that "
             "subgenome inference does not split. FILE: TSV of contig and set label "
             "(a header line naming 'contig' and 'set' columns selects them; an empty "
             "label, '.', NA, none or unassigned is no set); haplotypes: the haplotypes of the contig names "
             "(--haplotype-pattern). The sets replace inferred subgenome sets (_s1, _s2 "
             "in set order, per reference subgenome where two or more sets lie on at "
             "least half its chromosomes; with one such set it stays unsuffixed), copy tests "
             "(chromosome debris, copy classes, redundant fragments) compare a contig "
             "only with chromosome contigs of its set, and scaffolds are built per set; "
             "chromosome contigs of no set are not joined. Names are those of the input "
             "FASTA (dnadis scaffold carries them through a break AGP). A bare value "
             "applies to every assembly; NAME=... to one (repeatable)",
    )
    fl_grp.add_argument(
        "--rearrangement-threshold", type=float, default=0.10,
        help="Minimum off-target span fraction to flag as rearrangement candidate [0.10]",
    )
    fl_grp.add_argument(
        "--rearrangement-density-frac", type=float, default=0.10,
        help="Protein mode: minimum fraction of median on-target gene density "
             "required for off-target clusters.  Lower values detect gene-poor "
             "rearrangements (e.g. pericentromeric); higher values are more "
             "conservative.  Ignored in nucleotide mode. [0.10]",
    )

    # =========================================================================
    # Distributed computing (SLURM cluster)
    # =========================================================================
    dist_grp = p.add_argument_group("Distributed computing (SLURM cluster)")
    dist_grp.add_argument(
        "--cluster", action="store_true",
        help="Enable distributed execution via executorlib (submits phases as SLURM jobs). "
             "Requires: conda install -c conda-forge executorlib pysqa h5py",
    )
    dist_grp.add_argument(
        "--max-threads-dist", type=int, default=64,
        help="Max threads per distributed job [64]",
    )
    dist_grp.add_argument(
        "--max-mem-dist", type=float, default=128.0,
        help="Max memory (GB) per distributed job [128]",
    )
    dist_grp.add_argument(
        "--max-time-dist", type=int, default=720,
        help="Max wall time (minutes) per distributed job [720]",
    )
    dist_grp.add_argument(
        "--partition", type=str, default="cpuq",
        help="SLURM partition for distributed jobs [cpuq]",
    )
    dist_grp.add_argument(
        "--qos", type=str, default="",
        help="SLURM QOS for distributed jobs [unset — use cluster default]",
    )
    dist_grp.add_argument(
        "--keep-executor-cache", action="store_true",
        help="Retain the per-run executorlib cache directory "
             "(default: removed on clean exit)",
    )

    # =========================================================================
    # Scaffolding options
    # =========================================================================
    scaffold_grp = p.add_argument_group("Scaffolding options")
    scaffold_grp.add_argument(
        "--scaffold", action="store_true",
        help="Produce reference-guided scaffolded chromosome sequences (uses RagTag if available, otherwise built-in scaffolder)",
    )
    scaffold_grp.add_argument(
        "--scaffold-gap-size", type=int, default=100,
        help="Number of Ns between contigs in scaffolded output [100]",
    )
    scaffold_grp.add_argument(
        "--scaffold-rdna-contigs", action="store_true",
        help="Also scaffold rDNA contigs that passed the synteny gate for a reference "
             "chromosome (assigned_ref_id set). Their placement rests on rDNA similarity, "
             "which is shared between NORs, so they can be put on the wrong chromosome or "
             "end. Off by default.",
    )

    # =========================================================================
    # Compleasm (BUSCO completeness) options
    # =========================================================================
    compleasm_grp = p.add_argument_group("Compleasm (BUSCO) options")
    compleasm_grp.add_argument(
        "--compleasm-lineage", type=str, default=None,
        help="BUSCO lineage for compleasm evaluation (e.g., eukaryota, viridiplantae, embryophyta). Required for compleasm to run.",
    )
    compleasm_grp.add_argument(
        "--compleasm-library", type=str, default=None,
        help="Path to pre-downloaded compleasm lineage files [auto-download]",
    )
    compleasm_grp.add_argument(
        "--compleasm-path", type=str, default=None,
        help="Path to compleasm executable (e.g., from a separate conda env). If not set, uses compleasm from PATH.",
    )
    compleasm_grp.add_argument(
        "--skip-compleasm", action="store_true",
        help="Skip compleasm even if --compleasm-lineage is specified",
    )

    # =========================================================================
    # Phylogeny (species tree from BUSCOs) options
    # =========================================================================
    phylo_grp = p.add_argument_group("Phylogeny (species tree) options")
    phylo_grp.add_argument(
        "--skip-phylogeny", action="store_true",
        help="Skip species-tree construction from compleasm single-copy BUSCOs",
    )
    phylo_grp.add_argument(
        "--phylo-min-busco-completeness", type=float, default=50.0, metavar="PCT",
        help="Drop a query subgenome from phylogeny if its single-copy BUSCO percentage is below this. [50.0]",
    )
    phylo_grp.add_argument(
        "--phylo-outgroup", type=str, default="none", metavar="NAME",
        help="Outgroup for tree rooting: 'none' (unrooted, default), 'reference', a query assembly name, or 'auto' (most-divergent taxon; not biologically conclusive).",
    )
    phylo_grp.add_argument(
        "--phylo-outgroup-only", action="append", default=[], metavar="NAME",
        help="Designate a query assembly as a phylogeny-only outgroup: it runs only "
             "compleasm (no synteny/detection/classification), is excluded from comparison "
             "TSVs, pairwise synteny, and reporting, and contributes to & auto-roots the "
             "species tree. Repeatable, and each value may be a comma-separated list. "
             "Subgenomes are split from the outgroup's own contig-name suffixes. "
             "Requires multi-assembly mode and --compleasm-lineage. Supersedes --phylo-outgroup.",
    )
    phylo_grp.add_argument(
        "--phylo-skip-reference", action="store_true",
        help="Exclude the reference genome as a leaf in the species tree (by default it is included).",
    )
    phylo_grp.add_argument(
        "--phylo-outgroup-min-ref-assignment", type=float, default=0.5, metavar="FRAC",
        help="When --phylo-outgroup names a polyploid query assembly (c>=2 inferred from BUSCO hit-count distribution), keep only its reference subgenomes for which at least this fraction of ref chromosomes received >=1 outgroup contig assignment. Default 0.5. If no subgenome meets the threshold the outgroup is dropped. Ignored for haploid outgroups (c=1), which pool BUSCOs regardless of assignment.",
    )
    phylo_grp.add_argument(
        "--phylo-max-mem-gb", type=int, default=8, metavar="GB",
        help="Memory cap (GB) for IQ-TREE (passed to --mem) and SLURM request when --cluster. The supermatrix step is small in RAM (sub-GB in typical runs); bump for >1000 taxa or >1M columns. [8]",
    )
    phylo_grp.add_argument(
        "--phylo-bootstrap-reps", type=int, default=1000, metavar="N",
        help="IQ-TREE ultrafast bootstrap replicates (-B). 0 disables. [1000]",
    )
    phylo_grp.add_argument(
        "--phylo-alrt-reps", type=int, default=1000, metavar="N",
        help="IQ-TREE SH-aLRT replicates (--alrt). 0 disables. [1000]",
    )
    phylo_grp.add_argument(
        "--phylo-models", type=str, default="LG,WAG,JTT", metavar="MODELS",
        help="Comma-separated protein models for IQ-TREE --mset (ModelFinder). Not used with --phylo-model. [LG,WAG,JTT]",
    )
    phylo_grp.add_argument(
        "--phylo-model", type=str, default=None, metavar="MODEL",
        help="For test runs: fix the IQ-TREE substitution model (-m, e.g. JTT+F+I+R5, as chosen by an earlier run's "
             "ModelFinder; see species_tree.iqtree) instead of selecting it with ModelFinder. "
             "[off: ModelFinder over --phylo-models]",
    )
    phylo_grp.add_argument(
        "--phylo-fast", action="store_true",
        help="For test runs: IQ-TREE fast tree search (--fast: two starting trees, NNI only, similar to FastTree). "
             "IQ-TREE does not run ultrafast bootstrap with --fast, so --phylo-bootstrap-reps is not used and branch "
             "supports are SH-aLRT only. ModelFinder still runs unless --phylo-model is given. [off]",
    )
    phylo_grp.add_argument(
        "--phylo-msa-chunk-size", type=int, default=256, metavar="N",
        help="In --cluster mode, group per-gene MAFFT/trimAl jobs into chunks of this size; one SLURM job per chunk. Larger chunks reduce SLURM submission pressure (helps when QOSMaxJobsPerUserLimit triggers); smaller chunks parallelize better when the queue is empty. [256]",
    )
    phylo_grp.add_argument(
        "--phylo-msa-inner-threads", type=int, default=4, metavar="N",
        help="In --cluster mode, cores allocated to each per-gene MSA chunk job; this many genes run concurrently inside one chunk. [4]",
    )
    phylo_grp.add_argument(
        "--phylo-iqtree-threads", type=int, default=16, metavar="N",
        help="Threads for IQ-TREE (-T). In --cluster mode this is also the SLURM --cpus-per-task request. [16]",
    )
    phylo_grp.add_argument(
        "--phylo-iqtree-time-minutes", type=int, default=720, metavar="MIN",
        help="In --cluster mode, SLURM --time request for the IQ-TREE job. IQ-TREE with -B 1000 on a large supermatrix can run for hours. [720]",
    )
    _command_arguments(p, command)
    return p


# Pipeline inputs: a scaffold run takes them from the assessment's run record.
RECORDED_INPUT_DESTS = frozenset({
    "ref", "query", "output_dir", "ref_gff3", "fofn", "assembly_dir", "reads",
    "assembly_name",
})
SCAFFOLD_OPTION_DESTS = frozenset({"scaffold", "scaffold_gap_size", "scaffold_rdna_contigs"})


def _drop_arguments(p: argparse.ArgumentParser, dests) -> None:
    """Remove the options with these dests from *p* (and groups left empty)."""
    for action in [a for a in p._actions if a.dest in dests]:
        p._remove_action(action)
        for opt in action.option_strings:
            p._option_string_actions.pop(opt, None)
        for group in p._action_groups:
            if action in group._group_actions:
                group._group_actions.remove(action)
    p._action_groups = [g for g in p._action_groups
                        if g._group_actions or g.title in ("positional arguments", "options")]


def _group(p: argparse.ArgumentParser, title: str):
    return next(g for g in p._action_groups if g.title == title)


def _command_arguments(p: argparse.ArgumentParser, command: str) -> None:
    """Options of ``dnadis assess`` / ``dnadis scaffold`` beyond the shared ones."""
    if command == "dnadis":
        return
    drop = {"scaffold", "keep_depth_bam"}
    drop |= SCAFFOLD_OPTION_DESTS if command == "assess" else RECORDED_INPUT_DESTS
    drop.add("skip_fusion_misjoin_check")
    _drop_arguments(p, drop)
    _group(p, "Read depth analysis").add_argument(
        "--keep-depth-bam", action=argparse.BooleanOptionalAction, default=True,
        help="Keep the read alignments in <name>_classification/read_depth/ (the "
             "per-haplotype one too, when made): the misjoin calls read them, and "
             "dnadis scaffold reuses them; dnadis cleanup removes them [on]",
    )
    if command == "assess":
        from dnadis.misjoin.breaker import DEFAULT_MIN_CONFIDENCE
        from dnadis.misjoin.cli import (
            add_hic_input_arguments, add_identify_parameter_arguments,
            add_sister_source_arguments,
        )
        g = p.add_argument_group(
            "Misjoin calls",
            "After the per-assembly pipeline, dnadis misjoin identify runs on every "
            "assembly, with the other assemblies as sisters and its reads where they "
            "were aligned, and writes <name>/<name>.misjoins.tsv; the fusion rows of "
            "rearrangements.tsv get the verdicts of their junctions.",
        )
        g.add_argument("--skip-misjoin", action="store_true",
                       help="Do not call misjoins (the misjoin_* columns of "
                            "rearrangements.tsv stay empty)")
        g.add_argument("--skip-fusion-misjoin-check", action="store_true",
                       help="Old name of --skip-misjoin")
        g.add_argument("--break", dest="break_misjoins", action="store_true",
                       help="Split each assembly's contigs at its accepted breaks into "
                            "<name>/<name>.broken.fasta.gz (with an AGP to the input "
                            "contigs), which dnadis scaffold uses")
        g.add_argument("--break-min-confidence", choices=["high", "medium", "low", "any"],
                       default=DEFAULT_MIN_CONFIDENCE,
                       help="Apply break rows of this confidence or higher with --break: "
                            "'high' breaks are confirmed by reads, 'medium' adds breaks "
                            "that rest on sister assemblies alone [%(default)s]")
        add_sister_source_arguments(g, prefix="misjoin-")
        add_hic_input_arguments(p)
        add_identify_parameter_arguments(p, prefix="misjoin-", telomere_motif=False)
    else:
        p.add_argument("results_dir", type=_validate_input_dir, metavar="RESULTS",
                       help="Results folder of dnadis assess (-o of that run)")
        g = p.add_argument_group("Scaffold inputs")
        g.add_argument("--fasta", action="append", default=[], metavar="NAME=PATH",
                       help="Scaffold this FASTA for assembly NAME, e.g. one broken by hand "
                            "(repeatable; give its AGP to the input contigs with --agp so "
                            "the read alignments can be carried over)")
        g.add_argument("--agp", action="append", default=[], metavar="NAME=PATH",
                       help="AGP of a --fasta FASTA to the assembly's input contigs (repeatable)")
        g.add_argument("--no-breaks", action="store_true",
                       help="Scaffold the input FASTAs, not the broken ones")
        g.add_argument("--no-hic", action="store_true",
                       help="Do not score joins with the Hi-C and assembly AGPs of the "
                            "assessment (--hic, --assembly-agp): joins rest on the reference "
                            "alone, as without them")
        p.add_argument_group("Misjoin check of fusion calls").add_argument(
            "--skip-fusion-misjoin-check", action=argparse.BooleanOptionalAction,
            default=False,
            help="Skip the misjoin check of fusion calls against the other assemblies "
                 "(fills the misjoin_* columns of rearrangements.tsv; multi-assembly runs). "
                 "Recorded as on by assess --skip-misjoin; "
                 "--no-skip-fusion-misjoin-check runs it anyway [off]")


def _fill_pipeline_defaults(args) -> None:
    """Give *args* every pipeline option it lacks, at its default, so the
    pipeline code reads the same namespace for every command."""
    for a in build_pipeline_parser("dnadis")._actions:
        if a.dest != argparse.SUPPRESS and not hasattr(args, a.dest):
            setattr(args, a.dest, a.default)


def finish_assess_args(args) -> None:
    """``dnadis assess`` options after parsing: the old flag name, no
    scaffolding; exits on misjoin settings the misjoin step would refuse, so
    the run stops before the pipeline rather than after it."""
    args.skip_misjoin = args.skip_misjoin or args.skip_fusion_misjoin_check
    args.skip_fusion_misjoin_check = args.skip_misjoin   # recorded: scaffold skips it too
    _fill_pipeline_defaults(args)
    args.scaffold = False
    if not args.skip_misjoin:
        from dnadis.misjoin.cli import (identify_params_from_args, parse_derived,
                                        sister_results_assemblies)
        from dnadis.misjoin.identify import IdentifyParams
        identify_params_from_args(args, IdentifyParams().telomere_motif, prefix="misjoin-")
        parse_derived(args.misjoin_derived, flag="--misjoin-derived")
        sister_results_assemblies(args.misjoin_sister_results, flag="--misjoin-sister-results")


def _parse_pipeline_argv(p: argparse.ArgumentParser, argv: List[str]):
    """Parse *argv* with *p* and merge ``--config`` (command line > config > default).

    ``--dump-config`` prints the template and exits.  Returns the namespace, the
    dests set on the command line or in the config file, and the actions that
    are required (checked by ``_check_pipeline_args()``, since they may come
    from the config file).
    """
    # --dump-config prints the parser's defaults before parse_args() enforces
    # the required arguments.
    if '--dump-config' in argv:
        from dnadis.utils.config import dump_config_template
        defaults = argparse.Namespace(**{
            a.dest: a.default for a in p._actions if a.dest != argparse.SUPPRESS
        })
        print(dump_config_template(defaults))
        sys.exit(0)

    # Required options may come from --config, so they are checked after the
    # config file is merged.
    # Required options may come from --config; positionals may not.
    required = [a for a in p._actions if a.required and a.option_strings]
    for action in required:
        action.required = False
    args = p.parse_args(argv)

    from dnadis.utils.config import command_line_dests
    explicit = command_line_dests(p, argv)
    # Load config file if provided (command line > config file > default)
    if args.config:
        from dnadis.utils.config import (
            check_config_choices, load_config, merge_config_with_args,
        )
        try:
            config = load_config(args.config)
        except Exception as e:
            sys.exit(f"[error] Failed to load config file: {e}")
        given = set(explicit)
        list_dests = {
            a.dest for a in p._actions
            if isinstance(a, argparse._AppendAction) or a.nargs in ("*", "+")
        }
        merge_config_with_args(config, args, given=given, list_dests=list_dests)
        try:
            check_config_choices(p, args, config, given=given)
        except ValueError as e:
            sys.exit(f"[error] Invalid value in config file {args.config}: {e}")
        explicit |= {k for k in config if hasattr(args, k)}

    return args, explicit, required


def _check_pipeline_args(p: argparse.ArgumentParser, args, required) -> bool:
    """Check the merged options; exits on an error.  Returns whether this is
    multi-assembly mode."""
    missing = [
        "/".join(a.option_strings) for a in required
        if getattr(args, a.dest, None) is None
    ]
    if missing:
        p.error(
            "the following arguments are required (on the command line or "
            f"in --config): {', '.join(missing)}"
        )
    # --- Mode detection and validation ---
    is_multi = bool(getattr(args, 'fofn', None) or getattr(args, 'assembly_dir', None))

    if is_multi:
        if args.fofn and args.assembly_dir:
            sys.exit("[error] --fofn and --assembly-dir are mutually exclusive")
        if args.query:
            sys.exit("[error] -q/--query cannot be used with --fofn/--assembly-dir")
    else:
        if not args.query:
            sys.exit("[error] -q/--query is required in single-assembly mode")

    if args.synteny_mode == "protein" and not args.ref_gff3:
        sys.exit("[error] --ref-gff3 is required when using --synteny-mode protein")

    if getattr(args, "chrM_master_circle", "off") == "auto":
        if args.organelle_graph_k < 31 or args.organelle_graph_k % 2 == 0:
            sys.exit("[error] --organelle-graph-k must be odd and at least 31")
        if not 0.0 <= args.organelle_repeat_max_div < 0.1:
            sys.exit("[error] --organelle-repeat-max-div must be in [0, 0.1)")
        try:
            import scipy.optimize  # noqa: F401
        except ImportError:
            sys.exit("[error] --chrM-master-circle auto needs scipy (conda install scipy)")

    if args.sister_anchoring and not is_multi:
        sys.exit("[error] --sister-anchoring requires multi-assembly mode (--fofn or --assembly-dir)")
    for flag, val in (("--sister-max-ref-frac", args.sister_max_ref_frac),
                      ("--sister-min-identity", args.sister_min_identity),
                      ("--sister-min-cov", args.sister_min_cov),
                      ("--sister-min-agree", args.sister_min_agree)):
        if not 0.0 <= val <= 1.0:
            sys.exit(f"[error] {flag} must be between 0.0 and 1.0, got {val}")
    if args.sister_min_votes < 1:
        sys.exit(f"[error] --sister-min-votes must be at least 1, got {args.sister_min_votes}")

    if not 0.0 <= args.cobiont_min_coverage <= 1.0:
        sys.exit(f"[error] --cobiont-min-coverage must be between 0.0 and 1.0, got {args.cobiont_min_coverage}")
    try:
        compile_haplotype_pattern(args.haplotype_pattern)
    except ValueError as e:
        sys.exit(f"[error] --haplotype-pattern: {e}")
    if getattr(args, "contig_sets", None):
        from dnadis.utils.contig_sets import check_option
        try:
            check_option(args.contig_sets)
        except ValueError as e:
            sys.exit(f"[error] {e}")

    if args.phylo_skip_reference and args.phylo_outgroup == "reference":
        sys.exit(
            "[error] --phylo-outgroup=reference is incompatible with --phylo-skip-reference; "
            "the reference cannot be the outgroup if it is excluded from the tree."
        )
    if not 0.0 <= args.phylo_min_busco_completeness <= 100.0:
        sys.exit(
            f"[error] --phylo-min-busco-completeness must be between 0 and 100, "
            f"got {args.phylo_min_busco_completeness}"
        )
    # Checked here rather than at the IQ-TREE step, which runs after the
    # per-gene alignments; an empty value (config template) means ModelFinder.
    if args.phylo_model is not None and not args.phylo_model.strip():
        args.phylo_model = None
    if args.phylo_model is not None:
        try:
            args.phylo_model = validate_iqtree_model(args.phylo_model)
        except ValueError as e:
            sys.exit(f"[error] --phylo-model: {e}")

    # Parse --phylo-outgroup-only (repeatable + comma-separated) into an
    # ordered unique list; name-matching against the assembly list happens
    # once the assemblies are resolved.
    phylo_outgroup_only: list[str] = []
    for entry in (args.phylo_outgroup_only or []):
        for name in str(entry).split(","):
            name = name.strip()
            if name and name not in phylo_outgroup_only:
                phylo_outgroup_only.append(name)
    args.phylo_outgroup_only = phylo_outgroup_only
    if phylo_outgroup_only:
        if not is_multi:
            sys.exit(
                "[error] --phylo-outgroup-only requires multi-assembly mode "
                "(--fofn or --assembly-dir)"
            )
        if args.skip_phylogeny:
            sys.exit("[error] --phylo-outgroup-only is incompatible with --skip-phylogeny")
        if not args.compleasm_lineage or args.skip_compleasm:
            sys.exit(
                "[error] --phylo-outgroup-only requires --compleasm-lineage "
                "(and not --skip-compleasm); the outgroup is used only for the species tree"
            )
    return is_multi


def run_pipeline(args, is_multi: bool, command: str = "dnadis", assemblies: Optional[list] = None,
                 run_paths: Optional[Dict[str, Path]] = None) -> None:
    """Run the pipeline on checked options.

    ``assemblies``: (FASTA, name, reads) per assembly; by default resolved from
    ``-q``/``--fofn``/``--assembly-dir``.  ``run_paths``: assembly -> the FASTA
    path that tells its hifiasm run, where it is not its FASTA (``dnadis
    scaffold``: the input FASTA of a broken assembly).
    """
    # --- Logging setup ---
    output_dir = Path(args.output_dir).resolve()
    log_file = args.log_file
    if not log_file:
        log_file = str(output_dir / "dnadis.log")

    from dnadis.utils.logging_config import setup_logging, get_logger
    setup_logging(verbose=args.verbose, quiet=args.quiet, log_file=log_file)
    logger = get_logger("cli")
    if not args.log_file:
        logger.info(f"Logging to: {log_file}")

    import shlex
    logger.info(f"Command: {shlex.join(sys.argv)}")
    if command == "dnadis":
        logger.warning(
            "Running dnadis without a subcommand is deprecated and will be removed: use "
            "'dnadis assess' with the same options (misjoin calls included), then "
            "'dnadis scaffold RESULTS' for scaffolds"
        )
        if args.scaffold:
            logger.warning(
                "--scaffold is deprecated and will be removed: run 'dnadis assess', then "
                "'dnadis scaffold RESULTS', which scaffolds the broken FASTAs and reuses "
                "the assessment's alignments"
            )
    if args.chr_debris_min_identity < 0.98:
        # Config files written by --dump-config before the gate measured
        # gap-compressed identity pin the old 0.90 BLAST-identity floor.
        logger.warning(
            f"--chr-debris-min-identity {args.chr_debris_min_identity} is below the "
            "default 0.98: the chromosome debris gate measures gap-compressed identity, "
            "which is higher than the matches / block length identity older versions "
            "used, so a floor carried over from them admits more contigs. The fragment "
            "containment rule now has its own --fragment-debris-min-identity."
        )
    if args.synteny_mode == "nucleotide":
        from dnadis.classification.classifier import (
            FRAGMENT_DEBRIS_MIN_IDENTITY, fragment_debris_min_identity_for,
        )
        frag_floor = fragment_debris_min_identity_for(
            "nucleotide", args.fragment_debris_min_identity)
        if frag_floor < FRAGMENT_DEBRIS_MIN_IDENTITY["nucleotide"]:
            # Config files written by --dump-config before chain identity was
            # gap-compressed pin the old 0.90 matches / aln_len floor.
            logger.warning(
                f"--fragment-debris-min-identity {frag_floor} is below the nucleotide-mode "
                f"default {FRAGMENT_DEBRIS_MIN_IDENTITY['nucleotide']}: chain identity is "
                "gap-compressed, which is higher than the matches / aln_len identity older "
                "versions used, so a floor carried over from them moves contained fragments "
                "of another homeolog or haplotype to chrom_debris."
            )

    # Wall-clock tracking: monotonic for the elapsed measurement (immune to
    # system clock adjustments), datetime for the human-readable start stamp.
    run_start = time.monotonic()
    logger.info(f"Run started: {datetime.now().isoformat(timespec='seconds')}")

    # Tee stderr to a file so that unlogged output (thread tracebacks, external
    # tool messages, etc.) is preserved alongside the structured log.
    stderr_log = output_dir / "dnadis.stderr.log"
    try:
        _stderr_fh = open(stderr_log, "a")  # noqa: SIM115
        _orig_stderr = sys.stderr
        sys.stderr = _TeeWriter(_orig_stderr, _stderr_fh)
    except OSError:
        pass  # non-critical — don't fail if we can't open the file

    if args.ref_id_pattern:
        set_ref_id_patterns(compile_ref_id_patterns(args.ref_id_pattern))

    # --- Validate compleasm setup up front ---
    # Catches a missing library / placement marker before the pipeline starts,
    # rather than letting compleasm crash inside its downloader at phase 15.
    if args.compleasm_lineage and not args.skip_compleasm:
        from dnadis.detection.compleasm import validate_compleasm_setup
        fatal, comp_warnings = validate_compleasm_setup(
            lineage=args.compleasm_lineage,
            library_path=args.compleasm_library,
            compleasm_exe=args.compleasm_path,
        )
        for w in comp_warnings:
            logger.warning(w)
        if fatal:
            sys.exit(f"[error] {fatal}")

    # --- Build cluster config ---
    from dnadis.utils.distributed import ClusterConfig, create_executor

    cluster_config = ClusterConfig(
        enabled=args.cluster,
        max_threads=args.max_threads_dist,
        max_mem_gb=args.max_mem_dist,
        max_time_minutes=args.max_time_dist,
        partition=args.partition,
        qos=args.qos,
        keep_cache=args.keep_executor_cache,
    )

    # --- Resolve assembly list (single-assembly is a 1-element list) ---
    if assemblies is None and is_multi:
        from dnadis.utils.multi_assembly import resolve_assemblies
        assemblies = resolve_assemblies(args)
    elif assemblies is None:
        from dnadis.utils.multi_assembly import _strip_fasta_extension
        name = args.assembly_name if args.assembly_name else _strip_fasta_extension(args.query.name)
        assemblies = [(args.query, name, args.reads)]
    all_assemblies = list(assemblies)    # outgroups are partitioned off below
    if getattr(args, "contig_sets", None):
        from dnadis.utils.contig_sets import check_option
        try:
            check_option(args.contig_sets, [a[1] for a in all_assemblies])
        except ValueError as e:
            sys.exit(f"[error] {e}")
    if command == "assess":
        from dnadis.utils.run_record import write_run_record
        write_run_record(output_dir, args, all_assemblies, status="running")

    # --- Partition off phylogeny-only outgroups ---
    # Outgroup-only assemblies run a minimal compleasm-only path and are kept
    # out of `results`, so they never reach comparison/pairwise/reporting.
    outgroup_assemblies: list = []
    if args.phylo_outgroup_only:
        asm_names = {a[1] for a in assemblies}
        unknown = [n for n in args.phylo_outgroup_only if n not in asm_names]
        if unknown:
            sys.exit(
                f"[error] --phylo-outgroup-only names not found among assemblies "
                f"{sorted(asm_names)}: {unknown}"
            )
        outgroup_set = set(args.phylo_outgroup_only)
        outgroup_assemblies = [a for a in assemblies if a[1] in outgroup_set]
        assemblies = [a for a in assemblies if a[1] not in outgroup_set]
        if not assemblies:
            sys.exit(
                "[error] all assemblies were designated --phylo-outgroup-only; "
                "at least one non-outgroup assembly is required"
            )
        if (args.phylo_outgroup or "none").strip().lower() != "none":
            logger.warning(
                f"--phylo-outgroup={args.phylo_outgroup!r} is superseded by "
                f"--phylo-outgroup-only {args.phylo_outgroup_only}; rooting on the outgroup-only clade"
            )
        logger.info(
            f"Phylogeny-only outgroup(s): {args.phylo_outgroup_only} "
            f"(excluded from comparison/pairwise/reporting; compleasm only)"
        )

    # --- Default reference name from FASTA filename if not provided ---
    if not args.reference_name:
        from dnadis.utils.multi_assembly import _strip_fasta_extension
        args.reference_name = _strip_fasta_extension(args.ref.name)

    # --- Shared reference preparation ---
    ref_outprefix = output_dir / "reference" / "reference"
    ref_ctx = prepare_reference(args, ref_outprefix)

    # --- Run assemblies ---
    n_total = len(assemblies)
    n_ok = 0
    failures = []
    results = []
    # Phylogeny-only outgroups (--phylo-outgroup-only): minimal compleasm-only
    # runs, kept out of `results` so they never reach comparison/pairwise/report.
    outgroup_results: list = []

    # --- Per-assembly pipeline (executor scope) ---
    # The executor context is kept as narrow as possible: it covers only
    # the per-assembly runs and pairwise synteny (which submit SLURM jobs).
    # TSV writing and comparison report rendering happen *after* the
    # executor shuts down, so an executorlib shutdown hang cannot block
    # the final outputs.
    pairwise_pairs: list[tuple[str, Path]] = []

    with create_executor(cluster_config, output_dir=output_dir) as executor:
        # Reference compleasm: the BUSCO baseline in every report and the
        # reference leaf of the species tree.  With --cluster it is submitted
        # now, beside the per-assembly pipelines, so it is not a straggler
        # that starts only after every assembly's own compleasm.
        from dnadis.detection.compleasm import submit_reference_compleasm
        ref_ctx.compleasm = submit_reference_compleasm(
            args, ref_ctx, output_dir, executor, cluster_config,
        )

        if cluster_config.enabled and n_total > 1:
            # Run assemblies concurrently — each run_assembly() is mostly
            # I/O-bound (waiting on SLURM futures), so threads work well.
            from concurrent.futures import (
                ThreadPoolExecutor as _ThreadPoolExecutor,
                as_completed as _as_completed,
            )

            logger.info(f"Cluster mode: running {n_total} assemblies concurrently")

            def _run_one(i_asm):
                i, (asm_path, asm_name, asm_reads) = i_asm
                logger.phase(f"=== Assembly: {asm_name} ({i + 1}/{n_total}) ===")
                asm_outprefix = output_dir / asm_name / asm_name
                return run_assembly(
                    args, ref_ctx, asm_path, asm_name, asm_reads,
                    asm_outprefix, executor=executor, cluster_config=cluster_config,
                )

            with _ThreadPoolExecutor(max_workers=n_total) as pool:
                # Map future → (FOFN index, name) so results can be ordered
                # by input order rather than non-deterministic completion order.
                futs = {
                    pool.submit(_run_one, (i, asm)): (i, asm[1])
                    for i, asm in enumerate(assemblies)
                }
                indexed_results: list[tuple[int, "AssemblyResult"]] = []
                for fut in _as_completed(futs):
                    idx, name = futs[fut]
                    try:
                        indexed_results.append((idx, fut.result()))
                        n_ok += 1
                    except Exception as e:
                        logger.error(f"Assembly '{name}' failed: {e}\n{traceback.format_exc()}")
                        failures.append((name, str(e)))
                indexed_results.sort(key=lambda x: x[0])
                results.extend(r for _, r in indexed_results)
        else:
            for i, (asm_path, asm_name, asm_reads) in enumerate(assemblies):
                logger.phase(f"=== Assembly: {asm_name} ({i + 1}/{n_total}) ===")
                asm_outprefix = output_dir / asm_name / asm_name
                try:
                    result = run_assembly(
                        args, ref_ctx, asm_path, asm_name, asm_reads,
                        asm_outprefix, executor=executor, cluster_config=cluster_config,
                    )
                    results.append(result)
                    n_ok += 1
                except Exception as e:
                    logger.error(f"Assembly '{asm_name}' failed: {e}")
                    failures.append((asm_name, str(e)))

        # --- Phylogeny-only outgroups (minimal compleasm-only path) ---
        # Kept separate from `results` so they never reach the comparison,
        # pairwise-synteny, or report code below.
        for asm_path, asm_name, _asm_reads in outgroup_assemblies:
            og_outprefix = output_dir / asm_name / asm_name
            try:
                outgroup_results.append(
                    run_outgroup_assembly(
                        args, ref_ctx, asm_path, asm_name,
                        og_outprefix, executor=executor, cluster_config=cluster_config,
                    )
                )
            except Exception as e:
                logger.error(f"Outgroup '{asm_name}' failed: {e}")
                failures.append((asm_name, str(e)))

        # --- Sister-assembly anchoring (second pass) ---
        # Needs every assembly's first-pass outputs, so it runs after the
        # per-assembly loop; assemblies whose assignments change are rerun.
        if args.sister_anchoring and len(results) >= 2:
            results = _run_sister_pass(
                args, ref_ctx, results, assemblies, output_dir,
                executor, cluster_config,
            )

        # --- Misjoin calls (assess) / misjoin check of fusion calls ---
        # Needs every assembly's outputs as sisters; after sister anchoring,
        # whose reruns rewrite rearrangements.tsv.
        if command == "assess" and not args.skip_misjoin and results:
            from dnadis.assess import break_assemblies, run_misjoin_calls
            misjoin_tsvs = run_misjoin_calls(
                args, results, assemblies, output_dir, executor, cluster_config,
                telomere_motif=ref_ctx.telomere_motif,
            )
            if args.break_misjoins:
                break_assemblies(args, results, assemblies, misjoin_tsvs, output_dir)
        elif command == "assess" and args.break_misjoins:
            logger.warning("--break: no misjoin calls (--skip-misjoin), nothing broken")
        elif command != "assess" and not args.skip_fusion_misjoin_check and len(results) >= 2:
            _run_fusion_misjoin_check(
                args, results, assemblies, output_dir, executor, cluster_config,
                telomere_motif=ref_ctx.telomere_motif, run_paths=run_paths,
            )

        # Sort `results` by AssemblyResult.ref_coverage_identity (descending)
        # when the user asked for identity ordering, matching the report's
        # sort key so FOFN-adjacent pairs computed below match the
        # identity-adjacent rows the riparian plot draws ribbons between.
        # Assemblies with no chrom_assigned identities are pushed to the end.
        # ref_coverage_identity is None in protein mode, so fall back to
        # mean_identity to keep a usable identity ordering.
        if args.assembly_sort_order == "identity" and len(results) >= 2:
            sort_keys = {
                id(r): (r.ref_coverage_identity
                        if r.ref_coverage_identity is not None
                        else r.mean_identity)
                for r in results
            }
            results.sort(
                key=lambda r: (
                    sort_keys[id(r)] is None,
                    -(sort_keys[id(r)] if sort_keys[id(r)] is not None else 0.0),
                )
            )

        # Pairwise assembly-vs-assembly synteny via minimap2 (nucleotide
        # mode) or miniprot-derived shared-protein anchors (protein mode)
        # on each pair's chrs.fasta.  Runs regardless of --synteny-mode:
        # nucleotide alignment between divergent assemblies degrades
        # gracefully (sparse ribbons) and protein-mode pairwise reuses the
        # shared-protein-anchor philosophy of the per-assembly phase.
        # Runs inside executor context because it submits SLURM jobs.
        if n_total > 1 and results and len(results) >= 2:
            from dnadis.alignment.pairwise import (
                compute_pairwise_synteny,
                pairwise_cache_is_current,
                pairwise_minimap2_options,
            )
            from dnadis.utils.resource_estimation import estimate_pairwise_resources

            # Build chain-parsing kwargs once (all plain types, serializable)
            # Pairwise synteny uses the same synteny_mode as the main run.
            # In protein mode, anchors come from reference proteins shared
            # between the two assemblies' miniprot PAFs, so individual
            # blocks are short (sub-kb to a few kb).  Lower assign_minlen so
            # those anchors are not dropped at the block-level gate; the
            # downstream chain min_bp gate still enforces meaningful
            # cumulative span.
            pairwise_assign_minlen = (
                100 if args.synteny_mode == "protein" else args.assign_minlen
            )
            chain_kwargs = dict(
                synteny_mode=args.synteny_mode,
                proteins_faa=ref_ctx.proteins_faa
                if args.synteny_mode == "protein" else None,
                miniprot_exe=args.miniprot,
                miniprot_args=args.miniprot_args,
                preset=args.preset,
                kmer=args.kmer,
                window=args.window,
                assign_minlen=pairwise_assign_minlen,
                assign_minmapq=args.assign_minmapq,
                assign_tp=args.assign_tp,
                chain_q_gap=args.chain_q_gap,
                chain_r_gap=args.chain_r_gap,
                chain_diag_slop=args.chain_diag_slop,
                assign_min_ident=args.assign_min_ident,
                assign_chain_topk=args.assign_chain_topk,
                assign_chain_score=args.assign_chain_score,
                assign_chain_min_bp=args.assign_chain_min_bp,
                assign_ref_score=args.assign_ref_score,
            )

            use_cluster_pw = cluster_config.enabled
            pw_paf_options = (
                pairwise_minimap2_options(args.preset, args.kmer, args.window)
                if args.synteny_mode == "nucleotide" else None
            )
            pw_protein = args.synteny_mode == "protein"
            any_has_sg = any(r.per_subgenome_chrs for r in results)
            pairwise_futures = []  # (pair_name, future)

            if any_has_sg:
                from collections import defaultdict as _defaultdict

                pairwise_dir = output_dir / "pairwise"
                pairwise_dir.mkdir(exist_ok=True)

                sg_assemblies = _defaultdict(list)
                for result in results:
                    for sg in result.per_subgenome_chrs:
                        sg_assemblies[sg].append(result)

                n_pw_total = sum(
                    max(0, len(v) - 1)
                    for v in sg_assemblies.values() if len(v) >= 2
                )
                logger.phase(
                    f"Per-subgenome pairwise synteny (minimap2): "
                    f"{n_pw_total} pairs across {len(sg_assemblies)} subgenome(s)"
                )

                for sg in sorted(sg_assemblies):
                    sg_results = sg_assemblies[sg]
                    if len(sg_results) < 2:
                        continue
                    sg_dir = pairwise_dir / sg
                    sg_dir.mkdir(exist_ok=True)
                    for i in range(len(sg_results) - 1):
                        left, right = sg_results[i], sg_results[i + 1]
                        pair_name = f"{left.assembly_name}_vs_{right.assembly_name}"
                        pair_prefix = sg_dir / pair_name
                        left_fasta = left.per_subgenome_chrs[sg]
                        right_fasta = right.per_subgenome_chrs[sg]
                        macro_tsv = Path(str(pair_prefix) + ".macro_blocks.tsv")
                        if pairwise_cache_is_current(
                            macro_tsv, left_fasta, right_fasta, pw_paf_options,
                            protein=pw_protein,
                        ):
                            logger.info(f"Reusing cached pairwise: {macro_tsv}")
                            pairwise_pairs.append((pair_name, macro_tsv))
                        else:
                            res_spec = estimate_pairwise_resources(
                                left_fasta, right_fasta, cluster_config, protein=pw_protein,
                            )
                            pw_threads = res_spec.cores if use_cluster_pw else args.threads
                            fut = executor.submit(
                                compute_pairwise_synteny,
                                left_fasta=left_fasta,
                                right_fasta=right_fasta,
                                left_name=left.assembly_name,
                                right_name=right.assembly_name,
                                outprefix=pair_prefix,
                                threads=pw_threads,
                                resource_spec=res_spec if use_cluster_pw else None,
                                **chain_kwargs,
                            )
                            pairwise_futures.append((pair_name, fut))
            else:
                logger.phase(
                    f"Pairwise assembly synteny (minimap2): "
                    f"{len(results) - 1} pairs"
                )
                pairwise_dir = output_dir / "pairwise"
                pairwise_dir.mkdir(exist_ok=True)
                for i in range(len(results) - 1):
                    left, right = results[i], results[i + 1]
                    pair_name = f"{left.assembly_name}_vs_{right.assembly_name}"
                    pair_prefix = pairwise_dir / pair_name
                    left_fasta = left.chrs_fasta
                    right_fasta = right.chrs_fasta
                    macro_tsv = Path(str(pair_prefix) + ".macro_blocks.tsv")
                    if pairwise_cache_is_current(
                        macro_tsv, left_fasta, right_fasta, pw_paf_options,
                        protein=pw_protein,
                    ):
                        logger.info(f"Reusing cached pairwise: {macro_tsv}")
                        pairwise_pairs.append((pair_name, macro_tsv))
                    else:
                        res_spec = estimate_pairwise_resources(
                            left_fasta, right_fasta, cluster_config, protein=pw_protein,
                        )
                        pw_threads = res_spec.cores if use_cluster_pw else args.threads
                        fut = executor.submit(
                            compute_pairwise_synteny,
                            left_fasta=left_fasta,
                            right_fasta=right_fasta,
                            left_name=left.assembly_name,
                            right_name=right.assembly_name,
                            outprefix=pair_prefix,
                            threads=pw_threads,
                            resource_spec=res_spec if use_cluster_pw else None,
                            **chain_kwargs,
                        )
                        pairwise_futures.append((pair_name, fut))

            # --- Non-adjacent pairwise alignments ---
            # When an intermediate assembly lacks a chromosome that its
            # neighbors share, no adjacent ribbon can be drawn.  Non-adjacent
            # alignments bridge the gap.  These are submitted alongside the
            # adjacent pairs so all pairwise jobs run concurrently.

            def _submit_nonadj_pairs(ordered_results, nonadj_dir, get_fasta, log_suffix="", subgenome_filter=None):
                """Detect and submit non-adjacent pairwise alignments.

                Args:
                    subgenome_filter: If set, only consider ref_ids belonging to
                        this reference subgenome when detecting gaps.  Prevents
                        chromosomes from other subgenomes triggering spurious
                        pairs in the current chain.
                """
                asm_chroms = {}
                for r in ordered_results:
                    chroms = set()
                    for cc in r.classifications:
                        if cc.classification == "chrom_assigned" and cc.assigned_ref_id:
                            if subgenome_filter is not None:
                                _, ref_sg = split_chrom_subgenome(cc.assigned_ref_id)
                                if ref_sg != subgenome_filter:
                                    continue
                            chroms.add(cc.assigned_ref_id)
                    asm_chroms[r.assembly_name] = chroms
                needed: set[tuple[int, int]] = set()
                for i in range(len(ordered_results)):
                    for ref_id in asm_chroms.get(ordered_results[i].assembly_name, ()):
                        if i > 0 and ref_id not in asm_chroms.get(ordered_results[i - 1].assembly_name, ()):
                            for j in range(i - 2, -1, -1):
                                if ref_id in asm_chroms.get(ordered_results[j].assembly_name, ()):
                                    needed.add((j, i))
                                    break
                if not needed:
                    return
                nonadj_dir.mkdir(parents=True, exist_ok=True)
                n_submitted = 0
                for j, i in sorted(needed):
                    left, right = ordered_results[j], ordered_results[i]
                    pair_name = f"{left.assembly_name}_vs_{right.assembly_name}"
                    pair_prefix = nonadj_dir / pair_name
                    left_fasta, right_fasta = get_fasta(left), get_fasta(right)
                    macro_tsv = Path(str(pair_prefix) + ".macro_blocks.tsv")
                    if pairwise_cache_is_current(
                        macro_tsv, left_fasta, right_fasta, pw_paf_options,
                        protein=pw_protein,
                    ):
                        logger.info(f"Reusing cached pairwise: {macro_tsv}")
                        pairwise_pairs.append((pair_name, macro_tsv))
                    else:
                        res_spec = estimate_pairwise_resources(
                            left_fasta, right_fasta, cluster_config, protein=pw_protein,
                        )
                        pw_threads = res_spec.cores if use_cluster_pw else args.threads
                        fut = executor.submit(
                            compute_pairwise_synteny,
                            left_fasta=left_fasta,
                            right_fasta=right_fasta,
                            left_name=left.assembly_name,
                            right_name=right.assembly_name,
                            outprefix=pair_prefix,
                            threads=pw_threads,
                            resource_spec=res_spec if use_cluster_pw else None,
                            **chain_kwargs,
                        )
                        pairwise_futures.append((pair_name, fut))
                        n_submitted += 1
                if n_submitted > 0:
                    logger.info(f"Submitted {n_submitted} non-adjacent pairwise alignment(s){log_suffix}")

            if any_has_sg:
                for sg in sorted(sg_assemblies):
                    sg_results = sg_assemblies[sg]
                    if len(sg_results) >= 3:
                        _submit_nonadj_pairs(
                            sg_results,
                            pairwise_dir / sg / "nonadj",
                            get_fasta=lambda r, _sg=sg: r.per_subgenome_chrs[_sg],
                            log_suffix=f" for subgenome {sg}",
                            subgenome_filter=sg,
                        )
            else:
                if len(results) >= 3:
                    _submit_nonadj_pairs(
                        results,
                        pairwise_dir / "nonadj",
                        get_fasta=lambda r: r.chrs_fasta,
                    )

            # Collect all pairwise results (adjacent + non-adjacent)
            for pair_name, fut in pairwise_futures:
                try:
                    macro_tsv = fut.result()
                    if macro_tsv:
                        pairwise_pairs.append((pair_name, macro_tsv))
                except Exception as e:
                    logger.error(f"Pairwise '{pair_name}' failed: {e}")

        # --- Cross-assembly phylogeny (still inside executor scope) ---
        # Runs after all per-assembly compleasm results are available.
        # Submits the IQ-TREE job through the executor so SLURM submission
        # works in --cluster mode; the reference leaf comes from the
        # reference compleasm run started above.
        phylogeny_result = None
        # Outgroup-only assemblies are excluded from `results` but still count
        # toward the leaf total, so gate on regular + outgroup runs combined.
        n_phylo_taxa = len(results) + len(outgroup_results)
        if (
            n_phylo_taxa >= 2
            and not args.skip_phylogeny
            and args.compleasm_lineage
            and not args.skip_compleasm
            and results
        ):
            from dnadis.phylogeny.pipeline import run_phylogeny
            try:
                phylogeny_result = run_phylogeny(
                    args=args,
                    ref_ctx=ref_ctx,
                    results=results,
                    output_dir=output_dir,
                    executor=executor,
                    cluster_config=cluster_config,
                    reference_name=args.reference_name or Path(args.ref).stem,
                    ref_compleasm_future=(
                        None if args.phylo_skip_reference else ref_ctx.compleasm
                    ),
                    outgroup_results=outgroup_results,
                )
            except Exception as e:
                logger.error(f"Phylogeny pipeline failed: {e}")
        elif n_phylo_taxa >= 2 and not args.skip_phylogeny and not args.compleasm_lineage:
            logger.info("Phylogeny skipped (no --compleasm-lineage)")

        # Collect the reference compleasm job before the executor closes (it
        # cancels jobs nobody waited for) and write its TSV, also when no
        # report or tree read it (--skip-plot, one assembly).
        ref_compleasm_tsv = ref_ctx.compleasm.tsv() if ref_ctx.compleasm else None

    # --- executor is now closed ---

    # --- Cross-assembly comparison (only with ≥2 assemblies) ---
    # Runs outside the executor context: TSV writing and Rmd rendering
    # are local operations that don't need SLURM.
    if n_total > 1 and results:
        from dnadis.output.comparison import (
            write_comparison_summary_tsv,
            write_chromosome_completeness_tsv,
            write_chromosome_depth_hist_tsv,
        )
        from dnadis.utils.io_utils import sanitize_filename_component

        # The original comparison name may contain whitespace/punctuation
        # that downstream tools (notably rmarkdown::render) mishandle in
        # filenames — they silently emit output to a normalized path in
        # the cwd, breaking the dnadis output layout.  Use a sanitized
        # form for files; pass the original through to the report so it
        # appears verbatim in the header.
        cmp_name_display = args.comparison_name
        cmp_name = sanitize_filename_component(cmp_name_display)
        if cmp_name != cmp_name_display:
            logger.info(
                f"Sanitized comparison filename: '{cmp_name_display}' -> '{cmp_name}'"
            )
        comparison_tsv = output_dir / f"{cmp_name}_summary.tsv"
        completeness_tsv = output_dir / f"{cmp_name}_chromosome_completeness.tsv"
        write_comparison_summary_tsv(comparison_tsv, results)
        write_chromosome_completeness_tsv(completeness_tsv, results, ref_ctx.ref_lengths_norm,
                                          ref_ctx.ref_norm_to_orig)
        logger.done(f"Comparison summary: {comparison_tsv}")
        logger.done(f"Chromosome completeness: {completeness_tsv}")
        depth_hist_tsv: Optional[Path] = output_dir / f"{cmp_name}_chromosome_depth_hist.tsv"
        if write_chromosome_depth_hist_tsv(depth_hist_tsv, results):
            logger.done(f"Chromosome window-depth histogram: {depth_hist_tsv}")
        else:
            depth_hist_tsv = None

        if not args.skip_plot:
            from dnadis.output.plotting import run_comparison_report
            if not run_comparison_report(
                comparison_tsv=comparison_tsv,
                completeness_tsv=completeness_tsv,
                ref_lengths_tsv=ref_ctx.ref_lengths_tsv,
                depth_hist_tsv=depth_hist_tsv,
                assembly_results=results,
                outprefix=output_dir / cmp_name,
                chr_like_minlen=ref_ctx.chr_like_minlen,
                synteny_mode=args.synteny_mode,
                reference_name=args.reference_name,
                comparison_name=cmp_name_display,
                pairwise_pairs=pairwise_pairs,
                self_contained=not args.no_self_contained_html,
                assembly_sort_order=args.assembly_sort_order,
                phylogeny_treefile=(phylogeny_result.treefile if phylogeny_result else None),
                phylogeny_outgroup=(phylogeny_result.outgroup if phylogeny_result else None),
                reference_compleasm_tsv=ref_compleasm_tsv,
            ):
                logger.error("Comparison report generation failed.")

    # --- Summary ---
    # Count phylogeny-only outgroups (run via the minimal path) alongside the
    # regular assemblies so the tally reflects everything that ran.
    n_outgroup = len(outgroup_assemblies)
    if (n_total + n_outgroup) > 1:
        logger.phase("=== Multi-assembly summary ===")
        logger.done(
            f"{n_ok + len(outgroup_results)}/{n_total + n_outgroup} assemblies "
            f"completed successfully"
            + (f" ({n_outgroup} phylogeny-only outgroup(s))" if n_outgroup else "")
        )
        if failures:
            for name, err in failures:
                logger.error(f"  FAILED: {name} — {err}")

    # Report total wall-clock time for the whole pipeline.  Placed outside the
    # multi-assembly block so it fires for single-assembly runs too, and before
    # the failure exit so it is reported even when some assemblies failed.
    elapsed = timedelta(seconds=round(time.monotonic() - run_start))
    logger.done(
        f"Total wall-clock time: {elapsed} "
        f"(finished {datetime.now().isoformat(timespec='seconds')})"
    )

    if command == "assess":
        from dnadis.utils.run_record import write_run_record
        write_run_record(output_dir, args, all_assemblies,
                         status="failed" if failures else "complete",
                         failed=[name for name, _ in failures])

    if failures:
        sys.exit(1)


def main(argv: Optional[List[str]] = None):
    argv = sys.argv[1:] if argv is None else list(argv)
    # Subcommands are dispatched before the pipeline parser.
    if argv and argv[0] == "cleanup":
        from dnadis.cleanup import main as cleanup_main
        sys.exit(cleanup_main(argv[1:]))
    if argv and argv[0] == "misjoin":
        from dnadis.misjoin.cli import main as misjoin_main
        sys.exit(misjoin_main(argv[1:]))
    if argv and argv[0] == "assess":
        p = build_pipeline_parser("assess")
        args, _, required = _parse_pipeline_argv(p, argv[1:])
        finish_assess_args(args)
        run_pipeline(args, _check_pipeline_args(p, args, required), command="assess")
        return
    if argv and argv[0] == "scaffold":
        from dnadis.scaffold import main as scaffold_main
        sys.exit(scaffold_main(argv[1:]))

    p = build_pipeline_parser("dnadis")
    args, _, required = _parse_pipeline_argv(p, argv)
    run_pipeline(args, _check_pipeline_args(p, args, required), command="dnadis")




if __name__ == "__main__":
    main()
