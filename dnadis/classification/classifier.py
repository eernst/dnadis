#!/usr/bin/env python3
"""
Classification functions for dnadis.

Contains functions for:
- Contig orientation determination
- Gene counting and statistics
- Reference-based debris classification
- Contig naming
- Classification pipeline
"""
from __future__ import annotations

import hashlib
import json
import math
import statistics

from collections import defaultdict
from pathlib import Path
from typing import Dict, Iterable, List, Mapping, Optional, Set, Tuple, Union

from dnadis.alignment.external_tools import get_minimap2_exe, run_minimap2
from dnadis.detection.rearrangements import mark_fission_pieces
from dnadis.utils.logging_config import get_logger
from dnadis.models import (
    ChainEvidenceResult,
    CobiontHit,
    ContigClassification,
    DebrisHit,
    OrganelleCalls,
    OrganelleHit,
    RdnaHit,
    TelomereResult,
)
from dnadis.utils.io_utils import file_exists_and_valid, merge_intervals, open_maybe_gzip
from dnadis.utils.reference_utils import (
    is_nuclear_chromosome,
    normalize_ref_id,
    split_chrom_subgenome,
)
from dnadis.utils.sequence_utils import write_filtered_fasta

logger = get_logger("classifier")


# ----------------------------
# Orientation determination
# ----------------------------
def compute_orientation_votes(
    macro_block_rows: List[Tuple],
    contig: str,
    assigned_ref_id: str,
) -> Tuple[int, int]:
    """Compute forward/reverse orientation votes from macro blocks.

    Each macro block contributes its aligned bp (union_bp) as a weighted vote.
    Only blocks matching the assigned reference are counted (off-target blocks
    to other chromosomes are ignored).

    Returns (fwd_bp, rev_bp) — total aligned bp on each strand.
    """
    fwd_bp = 0
    rev_bp = 0

    for row in macro_block_rows:
        # Row format: (contig, contig_len, ref_id, chrom_id, subgenome, strand,
        #              chain_id, qstart, qend, qspan, union_bp, ...)
        if len(row) < 11:
            continue
        row_contig = row[0]
        row_ref_id = row[2]
        row_strand = row[5]
        union_bp = row[10]

        if row_contig != contig:
            continue
        if row_ref_id != assigned_ref_id:
            continue

        if row_strand == "+":
            fwd_bp += union_bp
        elif row_strand == "-":
            rev_bp += union_bp

    return fwd_bp, rev_bp


def determine_contig_orientations(
    macro_block_rows: List[Tuple],
    best_ref: Dict[str, str],
    chromosome_contigs: Set[str],
    query_lengths: Optional[Dict[str, int]] = None,
) -> Dict[str, bool]:
    """Determine which chromosome contigs need to be reverse-complemented.

    Only chromosome-assigned contigs are subject to reorientation based on synteny
    block strand votes. Non-chromosome contigs (debris, cobionts, unclassified)
    are left in their original orientation since they lack reliable synteny evidence.

    Returns:
        Dict[str, bool]: Mapping of contig name to orientation flag.
            True = contig should be reverse-complemented to match reference orientation.
            False = contig is already in correct orientation.
            Only chromosome contigs are included in the returned dict.
    """
    orientations: Dict[str, bool] = {}

    for contig in chromosome_contigs:
        assigned_ref = best_ref.get(contig, "")
        if not assigned_ref:
            orientations[contig] = False
            continue

        fwd_bp, rev_bp = compute_orientation_votes(macro_block_rows, contig, assigned_ref)

        # Reverse if more aligned bp on reverse strand than forward
        should_reverse = rev_bp > fwd_bp
        orientations[contig] = should_reverse

        if should_reverse:
            contig_len = query_lengths.get(contig, 0) if query_lengths else 0
            logger.info(f"Contig {contig} ({contig_len:,} bp) will be reverse-complemented (fwd={fwd_bp:,} bp, rev={rev_bp:,} bp)")

    return orientations


# ----------------------------
# Gene count statistics
# ----------------------------
def count_genes_per_ref_chrom(
    gff3_path: Path,
    ref_id_map: Optional[Dict[str, str]] = None,
) -> Dict[str, int]:
    """Count genes per reference chromosome from GFF3.

    Counts unique gene IDs per chromosome.

    Returns dict: ref_id -> gene_count
    """
    chrom_genes: Dict[str, Set[str]] = defaultdict(set)

    with open_maybe_gzip(gff3_path, "rt") as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) != 9:
                continue
            seqid, _src, ftype, _start, _end, _score, _strand, _phase, attrs = parts

            if ftype.lower() != "gene":
                continue

            # Parse gene ID from attributes
            gene_id = None
            for kv in attrs.split(";"):
                kv = kv.strip()
                if kv.startswith("ID="):
                    gene_id = kv[3:]
                    break

            if gene_id:
                ref_id = ref_id_map.get(seqid, normalize_ref_id(seqid)) if ref_id_map else seqid
                chrom_genes[ref_id].add(gene_id)

    return {chrom: len(genes) for chrom, genes in chrom_genes.items()}


def compute_mean_gene_proportion(
    qr_gene_count: Dict[Tuple[str, str], int],
    chromosome_contigs: Set[str],
    best_ref: Dict[str, str],
    ref_gene_counts: Dict[str, int],
) -> float:
    """Compute mean gene proportion across chromosome-assigned contigs.

    For each chromosome-assigned contig, computes the ratio:
        (genes mapped to contig) / (total genes in assigned reference chromosome)

    Returns the mean of these ratios across all chromosome-assigned contigs.
    """
    ratios = []

    for contig in chromosome_contigs:
        ref_id = best_ref.get(contig, "")
        if not ref_id:
            continue
        mapped_genes = qr_gene_count.get((contig, ref_id), 0)
        ref_genes = ref_gene_counts.get(ref_id, 0)

        if ref_genes > 0:
            ratio = mapped_genes / ref_genes
            ratios.append(ratio)

    if not ratios:
        return 0.0

    mean_ratio = sum(ratios) / len(ratios)
    logger.info(f"Mean gene proportion (mapped/ref): {mean_ratio:.3f} ({len(ratios)} chromosome contigs)")
    return mean_ratio


# ----------------------------
# Reference-based debris classification
# ----------------------------
# minimap2 settings of the reference homology alignment (in its reuse record)
_REFERENCE_HOMOLOGY_PRESET = "asm20"
_REFERENCE_HOMOLOGY_EXTRA_ARGS = ["-c"]  # CIGAR for identity


def _reference_homology_record(
    query_fasta: Path, ref_fasta: Path, contigs: Set[str],
) -> str:
    """What the reference homology alignment was made from: query and
    reference files, the contig set and the minimap2 settings."""
    record = {
        "preset": _REFERENCE_HOMOLOGY_PRESET,
        "extra_args": _REFERENCE_HOMOLOGY_EXTRA_ARGS,
    }
    for key, path in (("query", query_fasta), ("reference", ref_fasta)):
        st = Path(path).stat()
        record[key] = str(Path(path).resolve())
        record[f"{key}_size"] = st.st_size
        record[f"{key}_mtime_ns"] = st.st_mtime_ns
    record["contigs_sha256"] = hashlib.sha256("\n".join(sorted(contigs)).encode()).hexdigest()
    return json.dumps(record, sort_keys=True) + "\n"


def classify_debris_and_unclassified(
    remaining_contigs: Set[str],
    query_fasta: Path,
    query_lengths: Dict[str, int],
    ref_fasta: Path,
    chrs_fasta: Optional[Path],
    qr_gene_count: Dict[Tuple[str, str], int],
    work_dir: Path,
    threads: int,
    min_coverage: float,
    min_protein_hits: int,
) -> Tuple[Set[str], Set[str], Dict[str, DebrisHit]]:
    """Classify remaining contigs as debris or unclassified based on reference homology.

    MOTIVATION: After chromosome debris detection (which catches assembly artifacts that
    are near-identical to assembled chromosomes), some contigs may still have homology to
    the reference genome without being classified. These include:
    - Divergent haplotigs that don't align well at nucleotide level to assembled chromosomes
      but retain protein-coding content (detected via miniprot hits)
    - Sequences from genomic regions not represented in the primary chromosome contigs
      but present in the reference (detected via reference nucleotide alignment)

    This reference-based approach complements chromosome debris detection by catching
    sequences with ancestral/evolutionary homology rather than assembly-specific duplicates.

    Classification criteria:
    - Debris: contigs with 50%+ nucleotide alignment coverage to reference OR 2+ miniprot hits
    - Unclassified: everything else (potential novel sequences, cobionts missed by
      earlier screening, or highly divergent sequences)

    Args:
        remaining_contigs: Set of contigs not yet classified
        query_fasta: Path to query FASTA
        query_lengths: Dict of contig name -> length
        ref_fasta: Path to reference FASTA
        chrs_fasta: Optional path to assembled chromosome FASTA (currently unused)
        qr_gene_count: Dict of (contig, ref_id) -> gene count from miniprot
        work_dir: Working directory
        threads: Number of threads
        min_coverage: Min alignment coverage fraction for debris classification
        min_protein_hits: Min miniprot protein hits for debris classification

    Returns:
        Tuple of (debris_contigs, unclassified_contigs, debris_hits)
        where debris_hits maps contig name to DebrisHit with coverage and identity details
    """
    work_dir.mkdir(parents=True, exist_ok=True)

    debris_contigs: Set[str] = set()
    unclassified_contigs: Set[str] = set()
    debris_hits: Dict[str, DebrisHit] = {}

    # Check protein hits for each remaining contig
    contigs_with_protein_hits: Dict[str, int] = {}  # contig -> protein hit count
    for (contig, _), gene_count in qr_gene_count.items():
        if contig in remaining_contigs and gene_count >= min_protein_hits:
            # Track max hits across all ref chroms
            if contig not in contigs_with_protein_hits or gene_count > contigs_with_protein_hits[contig]:
                contigs_with_protein_hits[contig] = gene_count

    # For contigs without enough protein hits, check nucleotide alignment
    contigs_needing_alignment = remaining_contigs - set(contigs_with_protein_hits.keys())

    # Track coverage/identity from alignments
    contig_coverage: Dict[str, float] = {}
    contig_identity: Dict[str, float] = {}

    if contigs_needing_alignment:
        # The alignment is reused only while its record matches the query and
        # reference files and the contig set; the record survives `dnadis
        # cleanup`, which removes the subset FASTA.
        subset_fasta = work_dir / "debris_candidates.fa"
        paf_out = work_dir / "debris_vs_ref.paf"
        record_path = paf_out.with_name(paf_out.name + ".inputs")
        record = _reference_homology_record(query_fasta, ref_fasta, contigs_needing_alignment)
        current = (
            file_exists_and_valid(paf_out)
            and record_path.exists()
            and record_path.read_text() == record
        )
        if not current:
            paf_out.unlink(missing_ok=True)
            record_path.unlink(missing_ok=True)
            write_filtered_fasta(query_fasta, subset_fasta, contigs_needing_alignment)
        ok = current
        if not current and file_exists_and_valid(subset_fasta) and get_minimap2_exe():
            ok = run_minimap2(
                ref=ref_fasta,
                qry=subset_fasta,
                paf_out=paf_out,
                threads=threads,
                preset=_REFERENCE_HOMOLOGY_PRESET,
                extra_args=_REFERENCE_HOMOLOGY_EXTRA_ARGS,
            )
            if ok:
                record_path.write_text(record)
        # Parse PAF to get coverage and identity
        if ok and paf_out.exists():
            query_intervals: Dict[str, List[Tuple[int, int]]] = defaultdict(list)
            query_matches: Dict[str, int] = defaultdict(int)
            query_alnlen: Dict[str, int] = defaultdict(int)

            with paf_out.open("r") as fh:
                for line in fh:
                    fields = line.rstrip("\n").split("\t")
                    if len(fields) < 12:
                        continue
                    qname = fields[0]
                    try:
                        qs = int(fields[2])
                        qe = int(fields[3])
                        matches = int(fields[9])
                        aln_len = int(fields[10])
                    except ValueError:
                        continue
                    if qs > qe:
                        qs, qe = qe, qs
                    query_intervals[qname].append((qs, qe))
                    query_matches[qname] += matches
                    query_alnlen[qname] += aln_len

            for qname, intervals in query_intervals.items():
                _, total_bp = merge_intervals(intervals)
                qlen = query_lengths.get(qname, 0)
                coverage = (total_bp / qlen) if qlen > 0 else 0.0
                identity = (query_matches[qname] / query_alnlen[qname]) if query_alnlen[qname] > 0 else 0.0

                contig_coverage[qname] = coverage
                contig_identity[qname] = identity

                if coverage >= min_coverage:
                    debris_contigs.add(qname)
                    debris_hits[qname] = DebrisHit(
                        coverage=coverage,
                        identity=identity,
                        protein_hits=0,
                        source="reference",
                    )

    # Add contigs with protein hits to debris
    for contig, protein_hits in contigs_with_protein_hits.items():
        debris_contigs.add(contig)
        debris_hits[contig] = DebrisHit(
            coverage=contig_coverage.get(contig, 0.0),
            identity=contig_identity.get(contig, 0.0),
            protein_hits=protein_hits,
            source="reference",
        )

    # Everything else is unclassified
    unclassified_contigs = remaining_contigs - debris_contigs

    logger.info(f"Debris contigs: {len(debris_contigs)}")
    logger.info(f"Unclassified contigs: {len(unclassified_contigs)}")

    return debris_contigs, unclassified_contigs, debris_hits


# ----------------------------
# Chromosome-scale vs fragment classification
# ----------------------------
def classify_chromosome_scale(
    ref_coverage: float,
    has_5p_telomere: bool,
    has_3p_telomere: bool,
    chr_scale_threshold: float = 0.70,
    length_ratio: Optional[float] = None,
    length_ratio_threshold: float = 0.80,
) -> Tuple[bool, Optional[str]]:
    """Decide whether a contig is chromosome-scale, and on what evidence.

    A contig is chromosome-scale when (in priority order):

    1. it has telomeres at both ends (basis ``telomeres``);
    2. its length is at least ``length_ratio_threshold`` of the reference
       chromosome (basis ``length_ratio``).  This catches contigs whose
       alignment-based ``ref_coverage`` is low because the reference is
       divergent;
    3. its reference span coverage is at least ``chr_scale_threshold``
       (basis ``ref_span``).

    Only the first is evidence that the contig is the whole chromosome; the
    others allow for a missing arm or end, and :func:`demote_split_copies`
    later withdraws them from pieces of a chromosome assembled in parts.

    Args:
        ref_coverage: Fraction of reference chromosome spanned (0.0-1.0)
        has_5p_telomere: Telomere detected at 5' end
        has_3p_telomere: Telomere detected at 3' end
        chr_scale_threshold: Reference span coverage threshold (default 0.70)
        length_ratio: Contig length / reference chromosome length (optional)
        length_ratio_threshold: Length ratio threshold (default 0.80)

    Returns:
        Tuple of (is_chromosome_scale, basis); basis is None when the contig
        is not chromosome-scale.
    """
    if has_5p_telomere and has_3p_telomere:
        return True, "telomeres"
    if length_ratio is not None and length_ratio >= length_ratio_threshold:
        return True, "length_ratio"
    if ref_coverage >= chr_scale_threshold:
        return True, "ref_span"
    return False, None


# ----------------------------
# Rearrangement hypothesis detection
# ----------------------------
def compute_largest_cluster_metrics_per_ref(
    macro_block_rows: List[Tuple],
    max_gap: int = 500000,
) -> Dict[Tuple[str, str], Tuple[int, int, int]]:
    """Compute the largest cluster metrics for each (contig, ref_id) pair.

    Clusters chains to the same ref_id by proximity (ignoring intervening chains
    to other refs), then returns the span, aligned_bp, and gene count of the
    largest cluster.

    This approach:
    - Groups same-target chains that are close together (gap < max_gap)
    - Ignores what's between them (small chains to other targets don't matter)
    - Separates distant same-target chains into different clusters
    - Returns metrics for the largest cluster only

    Args:
        macro_block_rows: List of tuples from chain parsing:
            (contig, contig_len, ref_id, chrom_id, subgenome, strand, chain_id,
             qstart, qend, qspan_bp, union_bp, ..., gene_count_chain[16], ...)
        max_gap: Maximum gap (bp) between consecutive same-target chains to
            cluster them together. Default 500kb.

    Returns:
        Dict mapping (contig, ref_id) -> (span_bp, aligned_bp, gene_count)
        of largest cluster
    """
    # Group chains by (contig, ref_id)
    chains_by_key: Dict[Tuple[str, str], List[Tuple[int, int, int, int]]] = defaultdict(list)

    for row in macro_block_rows:
        if len(row) < 17:
            continue
        contig = row[0]
        ref_id = row[2]
        qstart = int(row[7])
        qend = int(row[8])
        union_bp = int(row[10])  # union_bp is index 10
        gene_count = int(row[16])  # gene_count_chain is index 16
        chains_by_key[(contig, ref_id)].append((qstart, qend, union_bp, gene_count))

    results: Dict[Tuple[str, str], Tuple[int, int, int]] = {}

    for key, chains in chains_by_key.items():
        if not chains:
            continue

        # Sort chains by qstart
        chains.sort(key=lambda x: x[0])

        # Cluster chains by gap between consecutive same-target chains
        clusters: List[List[Tuple[int, int, int, int]]] = []
        current_cluster = [chains[0]]

        for chain in chains[1:]:
            # Gap from end of current cluster to start of this chain
            cluster_end = max(c[1] for c in current_cluster)
            gap = chain[0] - cluster_end

            if gap <= max_gap:
                current_cluster.append(chain)
            else:
                clusters.append(current_cluster)
                current_cluster = [chain]

        clusters.append(current_cluster)

        # Find largest cluster by span
        best_span = 0
        best_aligned = 0
        best_genes = 0
        for cluster in clusters:
            cluster_start = min(c[0] for c in cluster)
            cluster_end = max(c[1] for c in cluster)
            span = cluster_end - cluster_start
            aligned = sum(c[2] for c in cluster)
            genes = sum(c[3] for c in cluster)
            if span > best_span:
                best_span = span
                best_aligned = aligned
                best_genes = genes

        results[key] = (best_span, best_aligned, best_genes)

    return results


def compute_reference_gene_density(
    qr_cluster_metrics: Dict[Tuple[str, str], Tuple[int, int, int]],
    best_ref: Dict[str, str],
) -> float:
    """Compute median on-target gene density (genes/Mb) across assigned contigs.

    For each contig with a best reference assignment, computes the gene density
    of its on-target cluster. Returns the median across all assigned contigs.

    This provides a genome-calibrated reference for evaluating off-target clusters
    in rearrangement detection.  Gene density varies across genomes (gene-rich vs
    gene-poor species) and within genomes (euchromatic arms vs pericentromeres),
    so an auto-calibrated threshold adapts better than a fixed gene count.

    Args:
        qr_cluster_metrics: Dict mapping (contig, ref_id) ->
            (span_bp, aligned_bp, gene_count) from compute_largest_cluster_metrics_per_ref
        best_ref: Dict of contig -> best reference chromosome assignment

    Returns:
        Median on-target gene density in genes per Mb.
        Returns 0.0 if no assigned contigs have cluster data.
    """
    densities: List[float] = []
    for contig, ref_id in best_ref.items():
        metrics = qr_cluster_metrics.get((contig, ref_id))
        if not metrics:
            continue
        span_bp, _, gene_count = metrics
        if span_bp > 0 and gene_count > 0:
            densities.append(gene_count / (span_bp / 1_000_000))

    if not densities:
        return 0.0

    densities.sort()
    n = len(densities)
    if n % 2 == 1:
        return densities[n // 2]
    return (densities[n // 2 - 1] + densities[n // 2]) / 2


def detect_rearrangement_candidates(
    contig: str,
    assigned_ref_id: str,
    contig_len: int,
    qr_cluster_metrics: Dict[Tuple[str, str], Tuple[int, int, int]],
    contig_refs: Set[str],
    threshold: float = 0.10,
    min_density: float = 0.15,
    synteny_mode: str = "protein",
    ref_gene_density: float = 0.0,
    density_frac: float = 0.10,
    min_genes_floor: int = 5,
) -> Optional[str]:
    """Detect potential chromosome rearrangements based on off-target alignment clusters.

    A contig is flagged for rearrangement if its largest cluster of alignments to an
    off-target chromosome has:
    - Span ≥ threshold fraction of the contig length
    - AND one of:
      - Nucleotide mode: density (aligned_bp / span) ≥ min_density
      - Protein mode: gene density ≥ density_frac × median on-target gene density,
        AND gene count ≥ min_genes_floor

    In protein mode, aligned_bp density is inherently low because it represents
    individual protein alignment footprints.  Instead, gene density (genes/Mb) is
    compared to the genome-wide median on-target density, scaled by density_frac.
    This auto-calibrates to the genome: gene-rich genomes get a higher threshold,
    gene-poor genomes get a lower one.  A low density_frac (default 10%) ensures
    that gene-poor regions (pericentromeres) are still detected, since even gene-poor
    chromosomal content has much higher density than scattered paralogous noise.

    Args:
        contig: Contig name
        assigned_ref_id: The reference chromosome this contig is assigned to
        contig_len: Length of the contig in bp
        qr_cluster_metrics: Dict mapping (contig, ref_id) ->
            (span_bp, aligned_bp, gene_count)
        contig_refs: Set of reference chromosomes this contig has alignments to
        threshold: Minimum span fraction to flag as rearrangement (default 0.10)
        min_density: Minimum alignment density within span for nucleotide mode
            (default 0.15)
        synteny_mode: "protein" or "nucleotide"
        ref_gene_density: Median on-target gene density in genes/Mb, from
            compute_reference_gene_density().  Used in protein mode.
        density_frac: Minimum fraction of ref_gene_density required for
            off-target clusters in protein mode (default 0.10 = 10%).
        min_genes_floor: Absolute minimum gene count to prevent single-hit
            artifacts in protein mode (default 5).

    Returns:
        Comma-separated list of off-target chromosomes meeting criteria,
        ordered by span fraction (highest first).
        Returns None if no rearrangements detected.
    """
    if not assigned_ref_id or contig_len <= 0:
        return None

    candidates = []
    for ref_id in contig_refs:
        if ref_id == assigned_ref_id:
            continue
        metrics = qr_cluster_metrics.get((contig, ref_id))
        if not metrics:
            continue
        span_bp, aligned_bp, gene_count = metrics
        if span_bp <= 0:
            continue

        span_fraction = span_bp / contig_len

        if span_fraction < threshold:
            continue

        if synteny_mode == "protein":
            # Auto-calibrated gene density threshold
            cluster_density = gene_count / (span_bp / 1_000_000)
            min_gene_density = ref_gene_density * density_frac
            if cluster_density >= min_gene_density and gene_count >= min_genes_floor:
                candidates.append((span_fraction, ref_id))
        else:
            # Nucleotide mode: use alignment density (blocks are dense)
            density = aligned_bp / span_bp
            if density >= min_density:
                candidates.append((span_fraction, ref_id))

    if not candidates:
        return None

    candidates.sort(key=lambda x: -x[0])
    return ",".join(ref_id for _, ref_id in candidates)


# ----------------------------
# 1D Gaussian Mixture Model
# ----------------------------
_SQRT_2PI = math.sqrt(2 * math.pi)


def _norm_pdf(x: float, mu: float, sigma: float) -> float:
    """Gaussian PDF with numerical guards for degenerate cases.

    Returns large/small sentinel values instead of inf/0 to keep
    downstream sum/log arithmetic well-behaved.
    """
    if sigma < 1e-12:
        return 1e300 if abs(x - mu) < 1e-12 else 1e-300
    return math.exp(-0.5 * ((x - mu) / sigma) ** 2) / (sigma * _SQRT_2PI)


def _gmm_1d_em(
    data: List[float],
    k: int,
    max_iter: int = 100,
    tol: float = 1e-6,
) -> Tuple[List[float], List[float], List[float], float]:
    """Fit a 1D Gaussian Mixture Model using Expectation-Maximisation.

    Args:
        data: List of observed values.
        k: Number of mixture components.
        max_iter: Maximum EM iterations.
        tol: Convergence tolerance on log-likelihood.

    Returns:
        (weights, means, stds, log_likelihood) for each component.
    """
    n = len(data)
    if n == 0 or k < 1:
        return [], [], [], float("-inf")

    sorted_data = sorted(data)

    # Initialise means by quantile-based seeding (deterministic)
    means = [sorted_data[int((i + 0.5) * n / k)] for i in range(k)]
    stds = [max(1e-8, (sorted_data[-1] - sorted_data[0]) / (2 * k))] * k
    weights = [1.0 / k] * k

    prev_ll = float("-inf")

    for _iteration in range(max_iter):
        # E-step: compute responsibilities
        resp = []
        log_likelihood = 0.0
        for x in data:
            probs = [weights[j] * _norm_pdf(x, means[j], stds[j]) for j in range(k)]
            total = sum(probs)
            if total < 1e-300:
                total = 1e-300
            log_likelihood += math.log(total)
            resp.append([p / total for p in probs])

        # Check convergence
        if abs(log_likelihood - prev_ll) < tol:
            break
        prev_ll = log_likelihood

        # M-step: update parameters
        for j in range(k):
            nj = sum(resp[i][j] for i in range(n))
            if nj < 1e-10:
                continue
            weights[j] = nj / n
            means[j] = sum(resp[i][j] * data[i] for i in range(n)) / nj
            var_j = sum(resp[i][j] * (data[i] - means[j]) ** 2 for i in range(n)) / nj
            stds[j] = max(1e-8, math.sqrt(var_j))

    return weights, means, stds, log_likelihood


def _gmm_1d_bic(
    data: List[float],
    max_k: int = 3,
) -> Tuple[int, List[float], List[float], List[float], List[int]]:
    """Select the best number of components for a 1D GMM using BIC.

    Tests k=1..max_k and returns the model with the lowest BIC.

    Args:
        data: List of observed values.
        max_k: Maximum number of components to try.

    Returns:
        (best_k, weights, means, stds, labels) where labels[i] is the
        cluster index (0-based) for data[i].
    """
    n = len(data)
    if n < 2:
        return 1, [1.0], [data[0] if data else 0.0], [1e-8], [0] * n

    best_bic = float("inf")
    best_result: Tuple[int, List[float], List[float], List[float]] = (
        1, [1.0], [0.0], [1.0]
    )

    for k in range(1, min(max_k, n) + 1):
        weights, means, stds, ll = _gmm_1d_em(data, k)
        if not weights:
            continue
        num_params = 3 * k - 1
        bic = -2 * ll + num_params * math.log(n)
        if bic < best_bic:
            best_bic = bic
            best_result = (k, weights, means, stds)

    best_k, weights, means, stds = best_result

    # Assign each data point to the most likely component
    labels = []
    for x in data:
        probs = [weights[j] * _norm_pdf(x, means[j], stds[j]) for j in range(best_k)]
        labels.append(max(range(best_k), key=lambda j: probs[j]))

    return best_k, weights, means, stds, labels


# Minimum overlap, as a fraction of the smaller reference footprint, for two
# contigs on the same reference chromosome to count as separate copies.
_COPY_MIN_REF_OVERLAP = 0.5


def _overlapping_copies(
    ref_clfs: List['ContigClassification'],
    ref_id: str,
    ref_footprints: Dict[Tuple[str, str], List[Tuple[int, int]]],
    min_overlap: float = _COPY_MIN_REF_OVERLAP,
) -> List['ContigClassification']:
    """Return the contigs that overlap another contig's reference footprint.

    Homeologous copies align to the same reference region.  Contigs that
    tile different parts of a reference chromosome are pieces of one copy,
    so they are not evidence of a subgenome split.  Two contigs overlap when
    the shared span is at least ``min_overlap`` of the smaller footprint.
    """
    fps = [ref_footprints.get((c.original_name, ref_id)) or [] for c in ref_clfs]
    keep = [False] * len(ref_clfs)
    for i in range(len(ref_clfs)):
        for j in range(i + 1, len(ref_clfs)):
            if not fps[i] or not fps[j]:
                continue
            if _footprint_overlap(fps[i], fps[j]) >= min_overlap:
                keep[i] = keep[j] = True
    return [c for c, k in zip(ref_clfs, keep) if k]


def _footprint_overlap(a: List[Tuple[int, int]], b: List[Tuple[int, int]]) -> float:
    """Shared reference span of two footprints, as a fraction of the smaller."""
    return max(_containment_fraction(a, b), _containment_fraction(b, a))


def _footprint_bp(
    clf: 'ContigClassification',
    ref_footprints: Optional[Dict[Tuple[str, str], List[Tuple[int, int]]]],
) -> int:
    """Reference span of a contig's footprint on its assigned reference."""
    fp = (ref_footprints or {}).get((clf.original_name, clf.assigned_ref_id)) or []
    return sum(e - s for s, e in fp)


def assign_ref_copies(
    classifications: List['ContigClassification'],
    ref_footprints: Dict[Tuple[str, str], List[Tuple[int, int]]],
    min_overlap: float = _COPY_MIN_REF_OVERLAP,
    contig_sets: Optional[Mapping[str, str]] = None,
) -> None:
    """Group each reference's chrom_assigned contigs into copies.

    Contigs whose reference footprints overlap are separate copies of the
    chromosome; contigs that tile it are pieces of one copy.  Contigs are
    taken largest footprint first.  Each joins a copy none of whose members
    it overlaps (the rule of :func:`_overlapping_copies`), choosing the copy
    it shares the least reference with, else starts a new copy.  Sets
    ``ref_copy`` (1 = the copy holding the largest footprint) on
    chrom_assigned contigs and clears it on all others.  A contig with no
    footprint on its reference (e.g. placed there by sister anchoring) cannot
    be placed in a copy and keeps ``ref_copy`` None.  With *contig_sets*
    (contig -> set label), a contig joins only a copy of its own set (or of
    no set, when it is in none): pieces of two sets that tile a reference
    are two copies.
    """
    by_ref: Dict[str, List[ContigClassification]] = defaultdict(list)
    for clf in classifications:
        clf.ref_copy = None
        if (
            clf.classification == "chrom_assigned"
            and clf.assigned_ref_id
            and ref_footprints.get((clf.original_name, clf.assigned_ref_id))
        ):
            by_ref[clf.assigned_ref_id].append(clf)

    for ref_id, clfs in by_ref.items():
        fps = {c.original_name: ref_footprints[(c.original_name, ref_id)] for c in clfs}
        clfs.sort(key=lambda c: (
            -_footprint_bp(c, ref_footprints), -c.contig_len, c.original_name,
        ))
        copies: List[List[ContigClassification]] = []
        sets = contig_sets or {}
        for clf in clfs:
            fp = fps[clf.original_name]
            best = None  # (overlap with the copy, copy index)
            for i, members in enumerate(copies):
                if sets.get(members[0].original_name) != sets.get(clf.original_name):
                    continue
                overlap = max(_footprint_overlap(fp, fps[m.original_name]) for m in members)
                if overlap < min_overlap and (best is None or overlap < best[0]):
                    best = (overlap, i)
            if best is None:
                copies.append([clf])
                clf.ref_copy = len(copies)
            else:
                copies[best[1]].append(clf)
                clf.ref_copy = best[1] + 1


def demote_split_copies(
    classifications: List['ContigClassification'],
    ref_footprints: Optional[Dict[Tuple[str, str], List[Tuple[int, int]]]] = None,
) -> int:
    """Withdraw chromosome-scale status from pieces of a split copy.

    Contigs that share a ``ref_copy`` (see :func:`assign_ref_copies`) tile
    one copy of the chromosome, so none of them is the whole copy, however
    long, and each is named as a fragment.  The exception is a piece with
    telomeres at both ends: a complete chromosome beside sequence placed on
    the same reference (e.g. a translocated segment).  A copy keeps at most
    one such piece, the one with the largest reference footprint, so that
    pieces of one copy are never named as separate copies; in a fission copy
    (``ref_piece`` set by ``rearrangements.mark_fission_pieces``) every
    piece is a complete chromosome and keeps its status.  Demoted pieces
    keep their ``chromosome_scale_basis``, the rule they passed on their own.

    Returns the number of contigs demoted.
    """
    copies: Dict[Tuple[str, int], List[ContigClassification]] = defaultdict(list)
    for clf in classifications:
        if clf.ref_copy is not None:
            copies[(clf.assigned_ref_id, clf.ref_copy)].append(clf)

    n_demoted = 0
    for (ref_id, _), pieces in copies.items():
        if len(pieces) < 2:
            continue
        t2t = [c for c in pieces if c.has_5p_telomere and c.has_3p_telomere]
        keep = max(t2t, key=lambda c: (_footprint_bp(c, ref_footprints), c.contig_len),
                   default=None)
        for clf in pieces:
            if clf is keep or clf.ref_piece is not None or not clf.is_chromosome_scale:
                continue
            clf.is_chromosome_scale = False
            n_demoted += 1
            others = ", ".join(c.original_name for c in pieces if c is not clf)
            logger.info(
                f"{clf.original_name}: piece of a split {ref_id} copy "
                f"(tiles {others}), not chromosome-scale"
            )
    return n_demoted


def _subgenome_copies(
    ref_clfs: List['ContigClassification'],
    ref_footprints: Optional[Dict[Tuple[str, str], List[Tuple[int, int]]]] = None,
) -> List['ContigClassification']:
    """Contigs that stand for the copies of one reference chromosome.

    Chromosome-scale contigs are copies.  A copy split into pieces, none of
    them chromosome-scale (see :func:`demote_split_copies`), is represented
    by its largest piece that passed the chromosome-scale rules on its own,
    so a split copy still counts as a homeolog.  A fission copy (pieces with
    ``ref_piece``) is represented by its piece with the largest footprint.
    ``is_chromosome_scale`` is None only when it was never computed (e.g.
    unit tests); such contigs are copies, as under the original
    ``len(ref_clfs)`` rule.
    """
    fission: Dict[int, List[ContigClassification]] = defaultdict(list)
    for c in ref_clfs:
        if c.ref_piece is not None and c.ref_copy is not None:
            fission[c.ref_copy].append(c)
    copies = [
        max(pieces, key=lambda c: (_footprint_bp(c, ref_footprints), c.contig_len))
        for pieces in fission.values()
    ]
    copies += [c for c in ref_clfs
               if c.is_chromosome_scale is not False and c.ref_copy not in fission]
    represented = {c.ref_copy for c in copies if c.ref_copy is not None}
    split: Dict[int, List[ContigClassification]] = defaultdict(list)
    for c in ref_clfs:
        if c.ref_copy is not None and c.ref_copy not in represented and c.chromosome_scale_basis:
            split[c.ref_copy].append(c)
    for pieces in split.values():
        copies.append(max(pieces, key=lambda c: (_footprint_bp(c, ref_footprints), c.contig_len)))
    return copies


# A copy "covers" a fragment's reference region when at least this fraction of
# the fragment's footprint lies within the copy's footprint, and "lacks" it
# below the second threshold.
_GAP_FILL_COVERED = 0.5
_GAP_FILL_LACKING = 0.2


def _copies_covering_fragment(
    fragment: 'ContigClassification',
    copies: List['ContigClassification'],
    ref_id: str,
    ref_footprints: Dict[Tuple[str, str], List[Tuple[int, int]]],
) -> Optional[List[int]]:
    """Indices of the chromosome-scale copies that cover a fragment's reference region.

    A copy covers the region when it contains at least ``_GAP_FILL_COVERED``
    of the fragment's footprint and lacks it below ``_GAP_FILL_LACKING``.
    Returns None when the fragment has no footprint, there are no copies, or
    any copy falls between the two thresholds.
    """
    frag_fp = ref_footprints.get((fragment.original_name, ref_id))
    if not frag_fp or not copies:
        return None
    covering = []
    for i, copy in enumerate(copies):
        copy_fp = ref_footprints.get((copy.original_name, ref_id)) or []
        frac = _containment_fraction(frag_fp, copy_fp) if copy_fp else 0.0
        if frac >= _GAP_FILL_COVERED:
            covering.append(i)
        elif frac >= _GAP_FILL_LACKING:
            return None
    return covering


# Smallest Ashman's D between adjacent clusters for a split into query
# subgenome sets.  D > 2 is the usual bound for two separate Gaussians
# (Ashman et al. 1994); a narrow cluster beside a wide low tail (one
# genome with leftover haplotigs and repeat-rich pieces) still fits two
# components at D 2.2-2.7, so the bound is set above that range.  Calibrated
# on gap-compressed identity (nucleotide mode).
_MIN_SUBGENOME_SEPARATION = 3.0
# The coverage-weighted score (protein mode) depends on how much of each
# contig aligns, so genuine sets overlap there (D 1.3-6.2), and paired
# validation alone has not split a single genome on that score.
_MIN_SUBGENOME_SEPARATION_COVERAGE_SCORE = 0.0
# Smallest cluster width used in the separation test.  A GMM component fitted
# to a few identical scores has a width near 0 (the EM floor is 1e-8), which
# would make D huge whatever the other cluster looks like; sets of real
# chromosomes have widths of 0.002 or more in gap-compressed identity.
_MIN_CLUSTER_STD = 0.002


def _cluster_separation(sorted_means: List[float], sorted_stds: List[float]) -> float:
    """Smallest Ashman's D between adjacent clusters (means sorted).

    D = sqrt(2) * |m1 - m2| / sqrt(s1^2 + s2^2).  It scales the gap between
    means by the clusters' widths, so two tight clusters a small identity gap
    apart are separated, and a narrow cluster beside a wide one with nearly
    the same mean is not.  Widths below ``_MIN_CLUSTER_STD`` count as that.
    """
    d_min = math.inf
    for (m1, s1), (m2, s2) in zip(zip(sorted_means, sorted_stds),
                                  zip(sorted_means[1:], sorted_stds[1:])):
        s1, s2 = max(s1, _MIN_CLUSTER_STD), max(s2, _MIN_CLUSTER_STD)
        spread = math.sqrt(s1 * s1 + s2 * s2)
        gap = abs(m1 - m2)
        d = math.sqrt(2) * gap / spread
        d_min = min(d_min, d)
    return d_min


def _select_subgenome_k(
    all_idents: List[float],
    ref_to_clfs: Dict[str, List['ContigClassification']],
    ref_ids: List[str],
    qr_cluster_score: Dict[Tuple[str, str], float],
    min_consistency: float = 0.70,
    ref_footprints: Optional[Dict[Tuple[str, str], List[Tuple[int, int]]]] = None,
    min_separation: float = _MIN_SUBGENOME_SEPARATION,
    label: str = "default",
) -> Tuple[int, List[float], List[float]]:
    """Select the number of query subgenomes using GMM + paired validation.

    Strategy:
    1. Fit GMMs for k=1..3 and pick best by BIC as a starting candidate.
    2. If BIC picks k=1, also try k=2: validate the k=2 split using
       per-chromosome consistency (for chromosomes with exactly 2 copies,
       what fraction have their copies landing in different clusters?).
       Accept k=2 if consistency >= min_consistency.

    A split must also pass a separation test: adjacent clusters must have
    Ashman's D >= ``min_separation`` (see :func:`_cluster_separation`).
    Paired validation alone accepts a cut through one broad identity
    distribution whenever most chromosomes carry several overlapping contigs
    (leftover haplotigs, repeat-rich pieces, chimeric contigs in a
    fragmented single-genome assembly): their scores then fall on both sides
    of the cut.  D is scaled by cluster width, not a fixed identity gap, so
    closely related subgenomes still split when each set is tight.

    Args:
        all_idents: All cluster scores from multi-copy chromosomes.
        ref_to_clfs: Dict mapping ref_id -> list of ContigClassifications.
        ref_ids: Reference chromosome IDs in this subgenome group.
        qr_cluster_score: Dict of (contig, ref_id) -> per-contig score used
            for clustering (same definition as values in ``all_idents``).
        min_consistency: Minimum fraction of 2-copy chromosomes that must
            have their copies in different clusters (default 0.70).
        min_separation: Minimum Ashman's D between adjacent clusters
            (default ``_MIN_SUBGENOME_SEPARATION``).
        label: Reference subgenome named in log messages.
        ref_footprints: Optional ``(contig, ref_id) -> merged reference
            intervals``.  When given, only contigs whose footprint overlaps
            another contig's on the same reference count as copies in the
            paired validation (see :func:`_overlapping_copies`).

    Returns:
        (best_k, sorted_means, sorted_stds) with means sorted descending.
    """
    def _assign_labels(data, means_sorted):
        """Assign each value to the nearest cluster mean."""
        k = len(means_sorted)
        return [min(range(k), key=lambda j: abs(x - means_sorted[j])) for x in data]

    def _validate_k_by_pairing(sorted_means, k):
        """Check if a k-cluster split is consistent across chromosomes.

        For each multi-copy chromosome, assign all contigs to their nearest
        cluster and check whether at least k distinct clusters are
        represented.  This handles fragmented assemblies where a chromosome
        may have more than k contigs (e.g., one chromosome-scale + several
        fragments) — the key question is whether the contigs span k
        different identity clusters, not whether there are exactly k copies.
        With ``ref_footprints``, only contigs that overlap another contig on
        the reference are considered, since non-overlapping pieces cannot be
        separate copies.
        """
        if k < 2:
            return True

        n_testable = 0
        n_consistent = 0
        for ref_id in ref_ids:
            ref_clfs = ref_to_clfs[ref_id]
            if ref_footprints is not None:
                ref_clfs = _overlapping_copies(ref_clfs, ref_id, ref_footprints)
            if len(ref_clfs) < k:
                continue
            n_testable += 1
            copy_idents = [
                qr_cluster_score.get((clf.original_name, ref_id), 0.0)
                for clf in ref_clfs
            ]
            labels = _assign_labels(copy_idents, sorted_means)
            if len(set(labels)) >= k:
                n_consistent += 1

        if n_testable < 3:
            return False
        return (n_consistent / n_testable) >= min_consistency

    def _sort_components(means, stds, k):
        """Sort GMM components by mean descending (primary = highest identity)."""
        order = sorted(range(k), key=lambda j: means[j], reverse=True)
        return [means[j] for j in order], [stds[j] for j in order]

    # Fit all candidate GMMs once (avoids redundant k=2 refit in rescue path)
    fits: Dict[int, Tuple[List[float], List[float], List[float], float]] = {}
    for k in range(1, min(4, len(all_idents) + 1)):
        w, m, s, ll = _gmm_1d_em(all_idents, k)
        if w:
            fits[k] = (w, m, s, ll)

    # BIC selection
    best_bic = float("inf")
    bic_k = 1
    for k, (w, m, s, ll) in fits.items():
        num_params = 3 * k - 1
        bic = -2 * ll + num_params * math.log(len(all_idents))
        if bic < best_bic:
            best_bic = bic
            bic_k = k

    def _accept(sorted_means, sorted_stds, k):
        if not _validate_k_by_pairing(sorted_means, k):
            return False
        d = _cluster_separation(sorted_means, sorted_stds)
        if d < min_separation:
            logger.info(
                f"Subgenome clustering ({label}): k={k} passes paired validation but its "
                f"clusters overlap (Ashman's D={d:.2f} < {min_separation:g}); not used"
            )
            return False
        return True

    # Validate BIC result via paired consistency and separation
    if bic_k > 1 and bic_k in fits:
        _, bic_means, bic_stds, _ = fits[bic_k]
        sorted_means, sorted_stds = _sort_components(bic_means, bic_stds, bic_k)
        if _accept(sorted_means, sorted_stds, bic_k):
            return bic_k, sorted_means, sorted_stds

    # Rescue: try k=2 (BIC may be too conservative)
    if 2 in fits and bic_k != 2:
        _, means_2, stds_2, _ = fits[2]
        sorted_means, sorted_stds = _sort_components(means_2, stds_2, 2)
        if _accept(sorted_means, sorted_stds, 2):
            return 2, sorted_means, sorted_stds

    # Fall back to k=1
    mean_val = statistics.mean(all_idents)
    std_val = statistics.stdev(all_idents) if len(all_idents) > 1 else 0.0
    return 1, [mean_val], [std_val]


# ----------------------------
# Query subgenome inference
# ----------------------------
# Aligned bp below which a contig's gap-compressed identity rests on a handful of
# hits (ten at the default --assign-minlen) and is left out of the GMM fit
_MIN_FIT_ALIGNED_BP = 100_000


def subgenome_cluster_scores(
    ev: ChainEvidenceResult,
    query_lengths: Dict[str, int],
) -> Tuple[Dict[Tuple[str, str], float], Optional[Set[Tuple[str, str]]]]:
    """Per-(contig, ref_id) score that separates copies in :func:`infer_query_subgenomes`.

    Gap-compressed identity over all of the contig's alignments to that
    reference, when the PAF has ``de`` tags.  It does not depend on contig size
    or repeat content, so pieces of a fragmented copy score like its chromosome-scale
    contigs.  Without ``de`` tags (protein mode), best-chain identity ×
    (union_bp / contig_len), which spreads near-tied copies by coverage.

    Returns:
        (scores, fit_pairs): fit_pairs are the pairs whose identity rests on at
        least ``_MIN_FIT_ALIGNED_BP`` aligned bp, so a repeat array with a few
        divergent hits cannot add a cluster of its own; None (fit on all) for
        the coverage-weighted score.
    """
    if ev.qr_gc_ident:
        scores = {k: v for k, v in ev.qr_gc_ident.items() if v > 0}
        bp = ev.qr_gc_ident_bp or {}
        return scores, {k for k in scores if bp.get(k, 0) >= _MIN_FIT_ALIGNED_BP}
    scores = {}
    for (q, ref_id), ident in (ev.qr_best_chain_ident or {}).items():
        qlen = query_lengths.get(q, 0)
        if qlen <= 0 or ident <= 0:
            continue
        union_bp = int(ev.qr_union_bp.get((q, ref_id), 0) or 0)
        scores[(q, ref_id)] = ident * (union_bp / qlen)
    return scores, None


def infer_query_subgenomes(
    classifications: List[ContigClassification],
    qr_best_chain_ident: Dict[Tuple[str, str], float],
    qr_cluster_score: Optional[Dict[Tuple[str, str], float]] = None,
    subgenome_k: float = 1.0,
    ref_footprints: Optional[Dict[Tuple[str, str], List[Tuple[int, int]]]] = None,
    cluster_fit_pairs: Optional[Set[Tuple[str, str]]] = None,
    min_separation: float = _MIN_SUBGENOME_SEPARATION,
) -> None:
    """Infer query subgenomes when multiple contigs map to the same reference.

    Uses a two-stage approach:
    1. **Global GMM + paired validation**: Collect cluster scores from all
       multi-copy reference chromosomes within each reference subgenome,
       fit a 1-D Gaussian Mixture Model.  Model selection uses BIC as a
       first pass, then validates (or rescues) via per-chromosome pairing:
       for chromosomes with exactly k copies, each copy should land in a
       different cluster.
    2. **Per-chromosome assignment**: Use the global cluster means to assign
       each contig to a query subgenome set (s1, s2, …, highest identity
       first).  Single-copy chromosomes are left unsuffixed (group 1).

    Args:
        classifications: List of ContigClassification objects (modified in place)
        qr_best_chain_ident: Dict of (contig, ref_id) -> best chain identity.
            Used only to populate ``seq_identity_vs_ref`` on each contig.
        qr_cluster_score: Optional dict of (contig, ref_id) -> per-contig
            score used for GMM clustering and ranking.  Defaults to
            ``qr_best_chain_ident``.  The caller passes gap-compressed
            identity when the alignments carry ``de`` tags, else a
            coverage-weighted metric (``ident × union_bp / contig_len``).
        subgenome_k: Not used by GMM (kept for API compatibility)
        cluster_fit_pairs: Optional ``(contig, ref_id)`` pairs whose scores
            inform the GMM fit; when given, other contigs are still assigned
            to the nearest cluster but do not shape it.
        min_separation: Minimum Ashman's D between adjacent clusters for a
            split (see :func:`_select_subgenome_k`).  The default is set for
            gap-compressed identity; the caller passes
            ``_MIN_SUBGENOME_SEPARATION_COVERAGE_SCORE`` for the
            coverage-weighted score.
        ref_footprints: Optional ``(contig, ref_id) -> merged reference
            intervals``.  When given, the paired validation counts only
            contigs that overlap on the reference as copies, so pieces of one
            copy tiling a chromosome cannot validate a split on their own,
            and a fragment is never placed in the set of a copy that
            already covers its reference region; one whose region every set
            already covers gets no set (see :func:`_copies_covering_fragment`).
    """
    # Collect identities for all reference-anchored contigs.  chrom_fragment
    # contigs (sub-chromosome-length, is_chromosome_scale=False) participate exactly
    # like chrom_assigned fragments: they inform the cluster fit and are
    # assigned to the nearest cluster, but are excluded from the chromosome-scale
    # copy count that sets k (see the copies/fragments split below).  This lets
    # an assembly whose chromosomes survive only as large fragments still drive
    # subgenome inference, and gives every fragment a query_subgenome so its
    # name and scaffold placement stay consistent.
    chrom_clfs = [
        c for c in classifications
        if c.classification in ("chrom_assigned", "chrom_fragment") and c.assigned_ref_id
    ]

    if not chrom_clfs:
        return

    if qr_cluster_score is None:
        qr_cluster_score = qr_best_chain_ident

    # Set seq_identity_vs_ref for all contigs
    for clf in chrom_clfs:
        ident = qr_best_chain_ident.get((clf.original_name, clf.assigned_ref_id), 0.0)
        if ident > 0:
            clf.seq_identity_vs_ref = ident

    # Group contigs by reference chromosome
    ref_to_clfs: Dict[str, List[ContigClassification]] = defaultdict(list)
    for clf in chrom_clfs:
        ref_to_clfs[clf.assigned_ref_id].append(clf)

    # Identify multi-copy reference chromosomes (those needing subgenome splitting)
    multi_copy_refs = {rid for rid, clfs in ref_to_clfs.items() if len(clfs) > 1}

    # Group multi-copy chromosomes by reference subgenome (A, T, P, …)
    ref_sg_to_multi_refs: Dict[Optional[str], List[str]] = defaultdict(list)
    for ref_id in multi_copy_refs:
        _, ref_sg = split_chrom_subgenome(ref_id)
        ref_sg_to_multi_refs[ref_sg].append(ref_id)

    # Per reference subgenome: run global GMM on all multi-copy cluster scores.
    # Maps ref_subgenome -> (best_k, ordered_cluster_means)
    # Cluster ordering: sorted by mean score descending so cluster 0 = primary
    ref_sg_gmm: Dict[Optional[str], Tuple[int, List[float]]] = {}

    for ref_sg, ref_ids in ref_sg_to_multi_refs.items():
        # Collect all cluster scores from multi-copy chromosomes in this ref subgenome
        all_idents = []
        for ref_id in ref_ids:
            for clf in ref_to_clfs[ref_id]:
                score = qr_cluster_score.get((clf.original_name, ref_id), 0.0)
                if score > 0 and (cluster_fit_pairs is None
                                  or (clf.original_name, ref_id) in cluster_fit_pairs):
                    all_idents.append(score)

        if len(all_idents) < 4:
            # Too few data points for meaningful clustering
            ref_sg_gmm[ref_sg] = (1, [])
            logger.info(
                f"Subgenome clustering ({ref_sg or 'default'}): "
                f"n={len(all_idents)}, too few for GMM, skipping"
            )
            continue

        # Fit candidate GMMs (k=1..3)
        best_k, sorted_means, sorted_stds = _select_subgenome_k(
            all_idents, ref_to_clfs, ref_ids, qr_cluster_score,
            ref_footprints=ref_footprints, min_separation=min_separation,
            label=ref_sg or "default",
        )

        ref_sg_gmm[ref_sg] = (best_k, sorted_means)

        if best_k == 1:
            logger.info(
                f"Subgenome clustering ({ref_sg or 'default'}): "
                f"n={len(all_idents)}, best_k=1, "
                f"mean={sorted_means[0]:.4f}, std={sorted_stds[0]:.4f} — "
                f"single subgenome"
            )
        else:
            cluster_desc = ", ".join(
                f"k{i+1}: mean={sorted_means[i]:.4f} std={sorted_stds[i]:.4f}"
                for i in range(best_k)
            )
            logger.info(
                f"Subgenome clustering ({ref_sg or 'default'}): "
                f"n={len(all_idents)}, best_k={best_k}, {cluster_desc}"
            )

    # Assign per-chromosome subgenome labels
    for ref_id, ref_clfs in ref_to_clfs.items():
        if len(ref_clfs) <= 1:
            # Single contig — no subgenome suffix
            ref_clfs[0].query_subgenome = None
            ref_clfs[0].query_subgenome_grp = 1
            continue

        _, ref_sg = split_chrom_subgenome(ref_id)
        gmm_k, sorted_means = ref_sg_gmm.get(ref_sg, (1, []))

        if gmm_k <= 1 or not sorted_means:
            # No subgenome split detected — assign all to group 1
            for clf in ref_clfs:
                clf.query_subgenome = None
                clf.query_subgenome_grp = 1
            continue

        def nearest_cluster(clf: ContigClassification) -> int:
            score = qr_cluster_score.get((clf.original_name, ref_id), 0.0)
            return min(
                range(gmm_k),
                key=lambda j: abs(score - sorted_means[j]),
            )

        # The number of distinct homeologs at a locus is set by its copies
        # (see _subgenome_copies); fragments are partial pieces of one of
        # those copies, not independent homeologs.  Counting them would
        # inflate the copy count and defeat the rescue below.
        copies = _subgenome_copies(ref_clfs, ref_footprints)
        copy_ids = {id(c) for c in copies}
        fragments = [c for c in ref_clfs if id(c) not in copy_ids]

        # Sort copies by cluster score descending so the highest-identity copy
        # maps to set s1.
        copies.sort(
            key=lambda c: qr_cluster_score.get((c.original_name, ref_id), 0.0),
            reverse=True,
        )

        # Assign each copy to the nearest GMM cluster (by mean)
        copy_assign = [nearest_cluster(c) for c in copies]

        # Rescue: if this chromosome has exactly k chromosome-scale copies but they
        # all landed in the same cluster, rank-assign instead (highest
        # identity → s1, next → s2, etc.).  This is safe because the global
        # split is already validated across chromosomes; these are borderline
        # cases where the per-chromosome gap is smaller than the distance
        # between cluster means.
        if len(copies) == gmm_k and len(set(copy_assign)) == 1:
            # copies is sorted by score descending above
            copy_assign = list(range(gmm_k))

        # A fragment is not an independent copy, so it never participates in
        # the rescue.  A fragment cannot be a second, non-identical piece of
        # a copy that already spans its reference region, so the sets of
        # copies covering that region are ruled out.  If one set remains the
        # fragment joins it; if none remain it is an extra copy of the region
        # (collapsed duplicate, divergent haplotig, segmental duplication)
        # and gets no set.  Otherwise the nearest cluster mean among the
        # remaining sets decides.  The cluster score is noisier for short
        # contigs, which rest on fewer alignments (and, as the coverage-weighted
        # score without ``de`` tags, rises as the unaligned repeat fraction
        # falls), so it is used only when the footprints do not decide.
        frag_assign: List[Tuple[ContigClassification, Optional[int], str]] = []
        for frag in fragments:
            covering = None
            if ref_footprints is not None:
                covering = _copies_covering_fragment(
                    frag, copies, ref_id, ref_footprints,
                )
            covered_sets = {copy_assign[i] for i in covering} if covering else set()
            candidates = [j for j in range(gmm_k) if j not in covered_sets]
            if not candidates:
                frag_assign.append((frag, None, "extra_copy"))
            elif len(candidates) == 1:
                frag_assign.append((frag, candidates[0], "footprint"))
            else:
                score = qr_cluster_score.get((frag.original_name, ref_id), 0.0)
                cluster = min(candidates, key=lambda j: abs(score - sorted_means[j]))
                frag_assign.append((frag, cluster, "score"))

        # The other pieces of a fission copy are in the copy's set.
        piece_assign: List[Tuple[ContigClassification, Optional[int], str]] = []
        for c, a in zip(copies, copy_assign):
            if c.ref_piece is not None:
                for frag, cluster, basis in list(frag_assign):
                    if frag.ref_piece is not None and frag.ref_copy == c.ref_copy:
                        frag_assign.remove((frag, cluster, basis))
                        piece_assign.append((frag, a, "copy"))

        for clf, cluster, basis in (
            [(c, a, "copy") for c, a in zip(copies, copy_assign)]
            + piece_assign + frag_assign
        ):
            clf.subgenome_basis = basis
            if cluster is None:
                clf.query_subgenome = None
                clf.query_subgenome_grp = None
                continue
            clf.query_subgenome_grp = cluster + 1  # 1-based
            # Every set is numbered once a chromosome splits: s1, s2, …
            clf.query_subgenome = f"s{cluster + 1}"


# A contig set counts toward a reference subgenome's set numbering (and its
# _s<k> suffixes) when its chromosome contigs lie on at least this fraction of
# the subgenome's reference chromosomes (apply_contig_sets()).
CONTIG_SET_MIN_REF_FRACTION = 0.5


def apply_contig_sets(
    classifications: List[ContigClassification],
    contig_sets: Mapping[str, str],
    set_labels: List[str],
    qr_best_chain_ident: Dict[Tuple[str, str], float],
    ref_footprints: Optional[Dict[Tuple[str, str], List[Tuple[int, int]]]] = None,
    ref_ids: Optional[Iterable[str]] = None,
) -> None:
    """Query subgenome sets from a given contig set assignment (``--contig-sets``).

    Replaces :func:`infer_query_subgenomes` when the sets are given: close
    copies of each chromosome (two lineage sets of one subgenome, or two
    haplotypes) do not separate by identity to the reference.  Every contig
    gets ``contig_set`` (its label, or None).  Chromosome contigs of a set
    get ``subgenome_basis`` ``contig_set``.  On each reference subgenome the
    sets whose chromosome contigs lie on at least
    ``CONTIG_SET_MIN_REF_FRACTION`` of its nuclear reference chromosomes
    (*ref_ids*, plus any reference a contig is assigned to) are numbered
    first, then the other sets with chromosome contigs there, each in
    *set_labels* order (``query_subgenome_grp`` k).  With two or more sets of
    the first kind every set is named ``s<k>``; otherwise set 1 stays
    unsuffixed and the others keep ``s<k>``, so contigs of another set placed
    on that subgenome (a few contigs assigned to homeologs) do not rename the
    one set it holds.  Reference coverage rather than chromosome-scale
    contigs decides, since a fragmented or broken set has none of the latter
    and still holds the subgenome.  A chromosome contig of no set gets no group (basis
    ``no_contig_set``; scaffolding does not join it).  A fragment whose
    reference region a copy of its own set already covers keeps its set
    name but is an ``extra_copy``, as in :func:`infer_query_subgenomes`.
    """
    for clf in classifications:
        clf.contig_set = contig_sets.get(clf.original_name)
    chrom_clfs = [
        c for c in classifications
        if c.classification in ("chrom_assigned", "chrom_fragment") and c.assigned_ref_id
    ]
    for clf in chrom_clfs:
        ident = qr_best_chain_ident.get((clf.original_name, clf.assigned_ref_id), 0.0)
        if ident > 0:
            clf.seq_identity_vs_ref = ident

    # Reference chromosomes of each subgenome, and those each set's
    # chromosome contigs lie on.
    sg_refs: Dict[Optional[str], Set[str]] = defaultdict(set)
    for ref_id in ref_ids or ():
        if is_nuclear_chromosome(ref_id):
            sg_refs[split_chrom_subgenome(ref_id)[1]].add(ref_id)
    set_refs: Dict[Tuple[Optional[str], str], Set[str]] = defaultdict(set)
    for clf in chrom_clfs:
        sg = split_chrom_subgenome(clf.assigned_ref_id)[1]
        sg_refs[sg].add(clf.assigned_ref_id)
        if clf.contig_set is not None:
            set_refs[(sg, clf.contig_set)].add(clf.assigned_ref_id)
    # Sets present on each reference subgenome: those covering it first,
    # then the rest, each in the given order.
    sg_sets: Dict[Optional[str], Set[str]] = defaultdict(set)
    sg_full_sets: Dict[Optional[str], Set[str]] = defaultdict(set)
    for (sg, label), refs in set_refs.items():
        sg_sets[sg].add(label)
        if len(refs) >= CONTIG_SET_MIN_REF_FRACTION * len(sg_refs[sg]):
            sg_full_sets[sg].add(label)
    number: Dict[Tuple[Optional[str], str], int] = {}
    suffixed: Dict[Tuple[Optional[str], str], bool] = {}
    for sg, present in sg_sets.items():
        full = sg_full_sets[sg]
        ordered = ([s for s in set_labels if s in full]
                   + [s for s in set_labels if s in present and s not in full])
        for k, label in enumerate(ordered, start=1):
            number[(sg, label)] = k
            suffixed[(sg, label)] = len(full) > 1 or k > 1
        if len(ordered) > 1:
            logger.info(
                f"Contig sets on reference subgenome {sg or 'default'}: "
                + ", ".join(
                    f"{label} = " + (f"s{k}" if suffixed[(sg, label)] else "unsuffixed")
                    + f" ({len(set_refs[(sg, label)])}/{len(sg_refs[sg])} chromosomes)"
                    for k, label in enumerate(ordered, start=1)
                )
            )

    by_ref_set: Dict[Tuple[str, Optional[str]], List[ContigClassification]] = defaultdict(list)
    for clf in chrom_clfs:
        by_ref_set[(clf.assigned_ref_id, clf.contig_set)].append(clf)
    n_extra = 0
    n_unset = 0
    for (ref_id, label), clfs in by_ref_set.items():
        if label is None:
            for clf in clfs:
                clf.query_subgenome = None
                clf.query_subgenome_grp = None
                clf.subgenome_basis = "no_contig_set"
            n_unset += len(clfs)
            continue
        sg = split_chrom_subgenome(ref_id)[1]
        k = number[(sg, label)]
        split = suffixed[(sg, label)]
        copies = _subgenome_copies(clfs, ref_footprints)
        copy_ids = {id(c) for c in copies}
        for clf in clfs:
            clf.query_subgenome = f"s{k}" if split else None
            clf.query_subgenome_grp = k
            clf.subgenome_basis = "contig_set"
            if id(clf) in copy_ids or clf.ref_piece is not None or ref_footprints is None:
                continue
            if _copies_covering_fragment(clf, copies, ref_id, ref_footprints):
                clf.subgenome_basis = "extra_copy"
                n_extra += 1
    if n_extra:
        logger.info(f"Contig sets: {n_extra} chromosome contig(s) repeat a region a copy "
                    "of their own set covers (extra_copy, not scaffolded)")
    if n_unset:
        logger.info(f"Contig sets: {n_unset} chromosome contig(s) in no set "
                    "(not joined in scaffolds)")


# ----------------------------
# Contig naming
# ----------------------------
def generate_contig_names(
    classifications: List[ContigClassification],
    query_lengths: Dict[str, int],
    add_subgenome_suffix: Optional[str],
    ref_norm_to_orig: Optional[Dict[str, str]] = None,
) -> Dict[str, str]:
    """Generate new contig names with chromosome-scale/fragment distinction.

    Naming scheme: chr<ref>(_s<set>)?(_c<copy>)?(_p<piece>)? or
    chr<ref>(_s<set>)?_f<frag>

    Suffixes compose left-to-right; subgenome comes before copy/fragment:
    - chr1A:           Chromosome-scale chr1A, single copy, no resolved subgenome
    - chr1A_s1/s2:     Chromosome-scale chr1A, query subgenome sets 1 and 2
    - chr1A_c1/c2:     Multiple chromosome-scale copies, ordered by descending identity
    - chr1A_p1/p2:     Pieces of a fission copy (``ref_piece``), in reference
                       order; with other copies, chr1A_c2_p1/p2
    - chr1A_f1/f2:     Chromosome fragments, ordered by descending identity
    - chr1A_s2_f1:     Highest-identity fragment of chr1A from query set 2

    Copies and fragments are ordered by alignment identity to the reference
    (highest first), consistent with the subgenome set ordering where set s1
    has the highest identity.

    Non-chromosome contigs are named contig_1, contig_2, … by descending length.
    Ties at every level are broken by original contig name, so names do not
    depend on input order.

    Args:
        classifications: List of ContigClassification with is_chromosome_scale and query_subgenome set
        query_lengths: Dict of contig name -> length
        add_subgenome_suffix: Optional suffix to add if ref lacks subgenome
        ref_norm_to_orig: Optional mapping of normalized -> original ref IDs

    Returns:
        Dict mapping original contig name -> new name
    """
    name_mapping: Dict[str, str] = {}

    # Build lookup by original name
    clf_by_name = {clf.original_name: clf for clf in classifications}

    # Group chromosome contigs by (assigned_ref_id, query_subgenome)
    groups: Dict[Tuple[str, Optional[str]], List[ContigClassification]] = defaultdict(list)
    non_chrom_contigs: List[str] = []

    for clf in classifications:
        if clf.classification in ("chrom_assigned", "chrom_fragment") and clf.assigned_ref_id:
            key = (clf.assigned_ref_id, clf.query_subgenome)
            groups[key].append(clf)
        else:
            non_chrom_contigs.append(clf.original_name)

    # Name chromosome contigs
    for (ref_id, query_sub), contigs in groups.items():
        base_name = ref_norm_to_orig.get(ref_id, ref_id) if ref_norm_to_orig else ref_id
        # Add subgenome suffix if reference doesn't have one and user requested it
        if add_subgenome_suffix:
            chrom_id, sub = split_chrom_subgenome(base_name)
            if sub == "NA":
                base_name = f"{chrom_id}{add_subgenome_suffix}"

        # Add query subgenome suffix if present
        if query_sub:
            base_name = f"{base_name}_{query_sub}"

        # Separate chromosome-scale and fragments
        scale_contigs = [c for c in contigs if c.is_chromosome_scale]
        fragments = [c for c in contigs if not c.is_chromosome_scale]

        # Sort by identity descending (primary key), then length descending,
        # then original name.  Identity-based ordering keeps _c1/_c2
        # consistent with subgenome set ordering (_s1, _s2), so the
        # highest-identity copy is always _c1 / _s1.  The name tiebreak makes
        # the numbering independent of input order, which can come from set
        # iteration and so vary between runs.
        def _copy_order(c: ContigClassification) -> Tuple[float, int, str]:
            return (-(c.seq_identity_vs_ref or 0.0), -c.contig_len, c.original_name)

        fragments.sort(key=_copy_order)

        # Chromosome-scale copies: a contig, or the pieces of a fission copy
        # (ordered as a copy by their best piece, named in reference order).
        units: Dict[object, List[ContigClassification]] = defaultdict(list)
        for c in scale_contigs:
            key = ("piece", c.ref_copy) if c.ref_piece is not None else ("contig", c.original_name)
            units[key].append(c)
        ordered = sorted(units.values(), key=lambda u: min(_copy_order(c) for c in u))
        for i, unit in enumerate(ordered, start=1):
            # Multiple chromosome-scale copies - use _c1, _c2
            copy_name = base_name if len(ordered) == 1 else f"{base_name}_c{i}"
            if len(unit) == 1 and unit[0].ref_piece is None:
                name_mapping[unit[0].original_name] = copy_name
                continue
            for clf in unit:
                name_mapping[clf.original_name] = f"{copy_name}_p{clf.ref_piece}"

        # Name fragments - use _f1, _f2
        for i, clf in enumerate(fragments, start=1):
            name_mapping[clf.original_name] = f"{base_name}_f{i}"

    # Name non-chromosome contigs by descending length; equal lengths are
    # ordered by original name so reruns give the same names.
    non_chrom_contigs.sort(key=lambda c: (-query_lengths.get(c, 0), c))
    for i, contig in enumerate(non_chrom_contigs, start=1):
        name_mapping[contig] = f"contig_{i}"

    return name_mapping


# ----------------------------
# Chromosome-fragment containment
# ----------------------------
def _build_ref_footprints(
    macro_block_rows: List[Tuple],
) -> Dict[Tuple[str, str], List[Tuple[int, int]]]:
    """Merge per-(contig, ref) reference intervals from macro-block rows.

    Returns ``(contig, ref_id) -> [(ref_start, ref_end), ...]`` with each
    contig's reference footprint merged into non-overlapping intervals.
    Column layout matches ``chain_parsing`` macro-block rows / macro_blocks.tsv:
    contig=0, ref_id=2, ref_start=17, ref_end=18.
    """
    raw: Dict[Tuple[str, str], List[Tuple[int, int]]] = defaultdict(list)
    for row in macro_block_rows:
        try:
            contig = row[0]
            ref_id = row[2]
            rs = int(row[17])
            re = int(row[18])
        except (IndexError, ValueError, TypeError):
            continue
        if rs == re:
            continue
        raw[(contig, ref_id)].append((min(rs, re), max(rs, re)))
    footprints: Dict[Tuple[str, str], List[Tuple[int, int]]] = {}
    for key, intervals in raw.items():
        merged, _ = merge_intervals(intervals)
        footprints[key] = merged
    return footprints


def _containment_fraction(
    footprint: List[Tuple[int, int]],
    anchors: List[Tuple[int, int]],
) -> float:
    """Fraction of ``footprint``'s span overlapping the merged ``anchors``.

    Both are lists of non-overlapping reference intervals. Used to decide
    whether a short contig's reference footprint is largely redundant with a
    longer contig already placed on the same reference chromosome.
    """
    span = sum(e - s for s, e in footprint)
    if span <= 0:
        return 0.0
    overlap = 0
    for s, e in footprint:
        for a, b in anchors:
            lo = max(s, a)
            hi = min(e, b)
            if hi > lo:
                overlap += hi - lo
    return min(1.0, overlap / span)


# Categories eligible to be rerouted to circular_element.  This is an explicit
# allowlist: a circular organelle (organelle_complete/_partial/_debris), a
# circular bacterial cobiont, a circular rDNA array, and confident linear
# chromosomes (chrom_assigned) are all preserved and never rerouted.
_REROUTABLE_TO_CIRCULAR = frozenset({
    "chrom_fragment", "chrom_debris", "chrom_unassigned", "debris", "unclassified",
})


def apply_circular_reclassification(
    classifications: List[ContigClassification],
    circular_contigs: Set[str],
) -> int:
    """Flag circular contigs and reroute the eligible ones to circular_element.

    Sets ``is_circular`` on every contig (True/False; callers invoke this only
    when circularity is known, so False means genuinely linear).  A circular
    contig whose current classification is in ``_REROUTABLE_TO_CIRCULAR`` is
    relabelled ``circular_element`` at high confidence (assembler circularity is
    strong structural evidence); ``assigned_ref_id`` and evidence fields are
    preserved.  Returns the number reclassified.
    """
    n = 0
    for clf in classifications:
        clf.is_circular = clf.original_name in circular_contigs
        if clf.is_circular and clf.classification in _REROUTABLE_TO_CIRCULAR:
            clf.classification = "circular_element"
            clf.classification_confidence = "high"
            n += 1
    return n


# ----------------------------
# Classification pipeline
# ----------------------------
# Chain identity floors and confidence cutoffs, by synteny mode.  Nucleotide
# chains are measured gap-compressed (1 - de), protein chains by amino-acid
# matches / aln_len.  Against a sister-species reference, whole chromosomes
# reach 0.84-0.96 gap-compressed identity, so the nucleotide containment floor
# sits above that band: only a copy of the reference's own genotype reaches it.
FRAGMENT_DEBRIS_MIN_IDENTITY = {"nucleotide": 0.98, "protein": 0.90}
# chrom_debris (containment route) is high confidence at this identity
_FRAGMENT_DEBRIS_HIGH_IDENTITY = {"nucleotide": 0.995, "protein": 0.95}
# chrom_fragment / chrom_assigned identity below which confidence drops
_LOW_IDENTITY = {"nucleotide": 0.80, "protein": 0.5}
_MEDIUM_IDENTITY = {"nucleotide": 0.85, "protein": 0.8}


def fragment_debris_min_identity_for(
    synteny_mode: str, value: Optional[Union[float, str]] = None,
) -> float:
    """The --fragment-debris-min-identity floor: *value* when set, else the mode default."""
    if value is None or value == "":
        return FRAGMENT_DEBRIS_MIN_IDENTITY.get(synteny_mode, 0.90)
    return float(value)


def collinearity_block_count(ev: ChainEvidenceResult, contig: str, ref_id: str) -> int:
    """Blocks the collinearity score of (contig, ref_id) rests on: the extra
    copies of a repeat array are left out of the score, so they do not count
    toward its gates (all kept chains for evidence without that count)."""
    if ev.qr_collinearity_blocks:
        return ev.qr_collinearity_blocks.get((contig, ref_id), 0)
    return (ev.qr_nchains_kept or {}).get((contig, ref_id), 0)


def collinearity_confidence(confidence: str, score: Optional[float], n_blocks: int,
                            gc_demoted: bool = False) -> str:
    """*confidence* adjusted by the collinearity *score* over *n_blocks*
    blocks: lifted from medium to high at >= 0.9 over >= 5 blocks, lowered
    below 0.5 (to low below 0.3 over >= 10). No lift when the GC deviation
    lowered it (*gc_demoted*): order says nothing about GC."""
    if score is None or n_blocks < 3:
        return confidence
    if score >= 0.9 and n_blocks >= 5:
        return "high" if confidence == "medium" and not gc_demoted else confidence
    if score < 0.3 and n_blocks >= 10:
        return "low"
    if score < 0.5 and n_blocks >= 5:
        return {"high": "medium", "medium": "low"}.get(confidence, confidence)
    return confidence


# Smallest baseline SD gc_deviation() judges by
MIN_GC_STD = 0.001


def gc_deviation(gc: Optional[float], mean: Optional[float],
                 std: Optional[float]) -> Optional[float]:
    """|gc - mean| in units of ``std``; None when an input is missing or
    ``std`` is below MIN_GC_STD (a meaningless baseline)."""
    if gc is None or mean is None or std is None or std < MIN_GC_STD:
        return None
    return abs(gc - mean) / std


def classify_all_contigs(
    query_fasta: Path,
    query_lengths: Dict[str, int],
    best_ref: Dict[str, str],
    chr_like_minlen: int,
    ev: ChainEvidenceResult,
    ref_gene_counts: Dict[str, int],
    chrC_contig: Optional[str],
    chrM_contig: Optional[str],
    organelle_debris: Set[str],
    rdna_contigs: Set[str],
    cobionts: Dict[str, CobiontHit],
    chromosome_debris: Set[str],
    other_debris: Set[str],
    add_subgenome_suffix: Optional[str],
    ref_norm_to_orig: Optional[Dict[str, str]] = None,
    organelle_partial: Optional[Dict[str, List[str]]] = None,
    query_gc: Optional[Dict[str, float]] = None,
    query_gc_ex_rdna: Optional[Dict[str, float]] = None,
    ref_gc_mean: Optional[float] = None,
    ref_gc_std: Optional[float] = None,
    asm_gc_mean: Optional[float] = None,
    asm_gc_std: Optional[float] = None,
    gc_satellite_masked: Optional[Set[str]] = None,
    asm_gc_mean_whole: Optional[float] = None,
    asm_gc_std_whole: Optional[float] = None,
    ref_gc_mean_whole: Optional[float] = None,
    ref_gc_std_whole: Optional[float] = None,
    organelle_hits: Optional[Dict[str, OrganelleHit]] = None,
    rdna_hits: Optional[Dict[str, RdnaHit]] = None,
    chrom_debris_hits: Optional[Dict[str, DebrisHit]] = None,
    other_debris_hits: Optional[Dict[str, DebrisHit]] = None,
    # New parameters for chromosome-scale/fragment and subgenome inference
    ref_lengths: Optional[Dict[str, int]] = None,
    telomere_results: Optional[Dict[str, 'TelomereResult']] = None,
    chr_scale_threshold: float = 0.70,
    subgenome_k: float = 1.0,
    rearrangement_threshold: float = 0.10,
    rearrangement_density_frac: float = 0.10,
    synteny_mode: str = "protein",
    fragment_containment_frac: float = 0.80,
    fragment_debris_min_identity: Optional[float] = None,
    circular_contigs: Optional[Set[str]] = None,
    circular_known: bool = False,
    contig_sets: Optional[Mapping[str, str]] = None,
    contig_set_labels: Optional[List[str]] = None,
) -> List[ContigClassification]:
    """Classify all contigs and assign confidence levels.

    This function classifies each contig into one of nine categories and assigns
    a confidence level (high/medium/low) based on multiple evidence sources.

    Classification categories:
    - chrom_assigned: Chromosome-length contigs with synteny support
    - chrom_fragment: Sub-chromosome-length contigs with a passing reference
      assignment that are not redundant with a longer placed contig
    - chrom_unassigned: Chromosome-length contigs without synteny
    - organelle_complete: Complete organelle genomes (chrC, chrM)
    - organelle_partial: Contigs that together cover an organelle genome
    - organelle_fragment: Other organelle sequences
    - rDNA: Ribosomal DNA repeat units
    - cobiont: Sequences from co-occurring organisms (symbionts, commensals, etc.)
    - circular_element: Circular non-organelle/non-cobiont contigs (eccDNA
      candidates); assigned by apply_circular_reclassification() after the tree
    - chrom_debris: High-coverage duplicates of assembled chromosomes
    - debris: Assembly fragments with reference homology
    - unclassified: Sequences with no classification evidence

    Confidence levels are mode-dependent:

    **Protein mode** (default):
    - Gene proportion: Fraction of reference genes aligned to contig
    - GC deviation: Standard deviations from GC baseline
    - Protein hits: Number of miniprot alignments

    **Nucleotide mode**:
    - Reference coverage: Fraction of reference chromosome spanned by synteny blocks
    - Chain identity: Alignment identity of best chain
    - GC deviation: Same as protein mode

    Common to both modes:
    - GC deviation baselines:
      - chrom_assigned, chrom_fragment: compared to reference nuclear GC
      - other categories: compared to assembly chromosome GC
      - both leave the contig's rDNA (and satellite) array spans out
        (query_gc_ex_rdna), except for rDNA contigs, which keep whole-contig
        GC; a contig whose satellites stay in is compared with the baseline
        that keeps them too (asm_gc_mean_whole, ref_gc_mean_whole)
    - Coverage: Alignment coverage fraction (0.0-1.0)
    - Identity: Alignment identity (0.0-1.0)

    Args:
        query_fasta: Path to query FASTA
        query_lengths: Dict of contig name -> length
        best_ref: Dict of contig -> best reference assignment
        chr_like_minlen: Minimum length for chromosome classification
        ev: Chain evidence results
        ref_gene_counts: Dict of ref_id -> gene count
        chrC_contig: Chloroplast contig name
        chrM_contig: Mitochondrial contig name
        organelle_debris: Set of organelle debris contigs
        organelle_partial: Organelle -> contigs that together cover it when
            no single contig does (from OrganelleCalls.partial)
        rdna_contigs: Set of rDNA contigs
        cobionts: Dict of contig -> CobiontHit with taxid, name, coverage, score
        chromosome_debris: Set of chromosome debris contigs (from chr-vs-chr alignment)
        other_debris: Set of other debris contigs (from ref/protein alignment)
        add_subgenome_suffix: Optional subgenome suffix to add
        query_gc: Dict of contig name -> GC content (0.0-1.0)
        query_gc_ex_rdna: Dict of contig name -> GC content outside its rDNA
            array spans (gc_excluding_rdna_arrays()).  Where present it
            replaces query_gc in both GC deviations (reference and assembly
            baselines), so a large, GC-rich NOR array does not count against
            a chromosome.  query_gc is still what gc_content reports.
        ref_gc_mean: Mean GC content of reference nuclear chromosomes
        ref_gc_std: Standard deviation of reference GC content
        asm_gc_mean: Mean GC content of assembly chromosome contigs
        asm_gc_std: Standard deviation of assembly chromosome GC content
        gc_satellite_masked: Contigs whose deviation GC leaves satellite
            arrays out (None: satellites not masked); they are compared with
            asm_gc_mean/asm_gc_std, every other contig with
            asm_gc_mean_whole/asm_gc_std_whole (the chromosome baseline with
            satellites kept), when given
        ref_gc_mean_whole: Reference nuclear GC mean with satellites kept;
            used instead of ref_gc_mean for contigs not in
            gc_satellite_masked, when given (ref_gc_std_whole likewise)
        organelle_hits: Dict of contig -> OrganelleHit with detection details
        rdna_hits: Dict of contig -> RdnaHit with detection details
        chrom_debris_hits: Dict of contig -> DebrisHit from chromosome debris detection
        other_debris_hits: Dict of contig -> DebrisHit from reference/protein detection
        synteny_mode: "protein" or "nucleotide" — controls confidence criteria
        contig_sets: Contig -> set label (``--contig-sets``).  A fragment of
            a set is redundant only with chromosome contigs of its set, copies
            form within a set, and the sets replace subgenome inference
            (:func:`apply_contig_sets`).
        contig_set_labels: The set labels in order (s1, s2, ...).

    Returns:
        List of ContigClassification objects with assigned names, categories, and confidence levels
    """

    classifications: List[ContigClassification] = []
    classified_contigs: Set[str] = set()

    # Compute cluster metrics per (contig, ref_id) for rearrangement detection
    qr_cluster_metrics = compute_largest_cluster_metrics_per_ref(ev.macro_block_rows)

    # Compute genome-wide reference gene density for auto-calibrated
    # rearrangement detection in protein mode
    ref_gene_density = compute_reference_gene_density(qr_cluster_metrics, best_ref)

    # GC used for deviations: outside the contig's rDNA arrays where
    # query_gc_ex_rdna has it (gc_excluding_rdna_arrays()), else whole contig.
    def _gc_for_deviation(contig: str) -> Optional[float]:
        if query_gc is None:
            return None
        return (query_gc_ex_rdna or {}).get(contig, query_gc.get(contig))

    # Deviation vs REFERENCE (for chrom_assigned/chrom_fragment validation)
    # Like the assembly baseline below: a contig whose GC keeps its satellites
    # (over the half-masked cap) against the reference that keeps them.
    def _gc_deviation_vs_ref(contig: str) -> Optional[float]:
        if (gc_satellite_masked is not None and contig not in gc_satellite_masked
                and ref_gc_std_whole is not None):
            return gc_deviation(_gc_for_deviation(contig), ref_gc_mean_whole, ref_gc_std_whole)
        return gc_deviation(_gc_for_deviation(contig), ref_gc_mean, ref_gc_std)

    # Deviation vs ASSEMBLY chromosomes (for non-chrom classifications).
    # This is more appropriate for divergent genomes where the assembly may
    # have different GC than the reference
    # Each contig against the baseline masked like it: satellites left out
    # (gc_satellite_masked) or kept.
    def _gc_deviation_vs_asm(contig: str) -> Optional[float]:
        if (gc_satellite_masked is not None and contig not in gc_satellite_masked
                and asm_gc_std_whole is not None):
            return gc_deviation(_gc_for_deviation(contig), asm_gc_mean_whole, asm_gc_std_whole)
        return gc_deviation(_gc_for_deviation(contig), asm_gc_mean, asm_gc_std)

    # Helper to get contig GC content
    def _get_gc(contig: str) -> Optional[float]:
        return query_gc.get(contig) if query_gc else None

    # 1. Chromosome-length contigs with reference assignment
    for contig, ref_id in best_ref.items():
        if not ref_id:
            continue
        contig_len = query_lengths.get(contig, 0)
        if contig_len < chr_like_minlen:
            continue

        # Check if it passed synteny gates
        gene_count = ev.qr_gene_count.get((contig, ref_id), 0)
        ref_total_genes = ref_gene_counts.get(ref_id, 0)
        gene_proportion = (gene_count / ref_total_genes) if ref_total_genes > 0 else None
        gc_dev = _gc_deviation_vs_ref(contig)  # Use reference GC for chrom_assigned validation

        # Compute synteny score (0-1): gene proportion in protein mode, ref coverage in nucleotide mode
        if synteny_mode == "nucleotide":
            # Compute ref_cov early so we can use it for synteny_score
            _ref_cov_for_score = None
            if ref_lengths and ev.qr_ref_span_bp:
                _ref_span = ev.qr_ref_span_bp.get((contig, ref_id), 0)
                _ref_len = ref_lengths.get(ref_id, 0)
                if _ref_len > 0:
                    _ref_cov_for_score = _ref_span / _ref_len
            synteny_score = min(1.0, _ref_cov_for_score) if _ref_cov_for_score else 0.0
        else:
            synteny_score = min(1.0, gene_proportion * 2) if gene_proportion else 0.0

        # Compute reference coverage (span-based, robust to divergence)
        ref_cov = None
        if ref_lengths and ev.qr_ref_span_bp:
            ref_span = ev.qr_ref_span_bp.get((contig, ref_id), 0)
            ref_len = ref_lengths.get(ref_id, 0)
            if ref_len > 0:
                ref_cov = ref_span / ref_len

        # Get telomere detection results
        has_5p = False
        has_3p = False
        if telomere_results and contig in telomere_results:
            telo = telomere_results[contig]
            has_5p = telo.has_5p_telomere
            has_3p = telo.has_3p_telomere

        # Chromosome-scale or fragment
        is_scale = False
        scale_basis = None
        if ref_cov is not None:
            # Compute length ratio for cross-species divergence rescue
            _ref_len = ref_lengths.get(ref_id, 0) if ref_lengths else 0
            _length_ratio = (contig_len / _ref_len) if _ref_len > 0 else None
            is_scale, scale_basis = classify_chromosome_scale(
                ref_coverage=ref_cov,
                has_5p_telomere=has_5p,
                has_3p_telomere=has_3p,
                chr_scale_threshold=chr_scale_threshold,
                length_ratio=_length_ratio,
            )
        else:
            # No ref_lengths available - default to fragment
            is_scale = False
            scale_basis = None

        # Compute confidence (mode-dependent criteria)
        if synteny_mode == "nucleotide":
            # Nucleotide mode: use ref_coverage and chain identity instead of gene_proportion
            confidence = "high"
            if ref_cov is None or ref_cov < 0.1:
                confidence = "low"
            elif ref_cov < 0.3:
                confidence = "medium"
            # Identity penalty: low identity suggests spurious assignment
            best_ident = ev.qr_best_chain_ident.get((contig, ref_id), 0.0)
            if best_ident > 0 and best_ident < _LOW_IDENTITY["nucleotide"]:
                confidence = "low"
        else:
            # Protein mode: use gene proportion
            # High: good synteny (>20% genes) AND GC similar to reference (<2 std)
            # Medium: moderate synteny OR borderline GC
            # Low: weak synteny AND/OR very different GC
            confidence = "high"
            if gene_proportion is None or gene_proportion < 0.1:
                confidence = "low"
            elif gene_proportion < 0.2:
                confidence = "medium"
        # GC deviation penalty (both modes)
        if gc_dev is not None and gc_dev > 3.0:
            confidence = "low"
        elif gc_dev is not None and gc_dev > 2.0 and confidence == "high":
            confidence = "medium"

        collin_score = None
        if ev.qr_collinearity:
            collin_score = ev.qr_collinearity.get((contig, ref_id))
        confidence = collinearity_confidence(
            confidence, collin_score, collinearity_block_count(ev, contig, ref_id),
            gc_demoted=gc_dev is not None and gc_dev > 2.0)

        # Detect potential rearrangements (largest off-target cluster ≥ threshold)
        rearrangement_candidates = detect_rearrangement_candidates(
            contig=contig,
            assigned_ref_id=ref_id,
            contig_len=contig_len,
            qr_cluster_metrics=qr_cluster_metrics,
            contig_refs=ev.contig_refs.get(contig, set()),
            threshold=rearrangement_threshold,
            synteny_mode=synteny_mode,
            ref_gene_density=ref_gene_density,
            density_frac=rearrangement_density_frac,
        )

        classifications.append(ContigClassification(
            original_name=contig,
            new_name="",  # Will be filled later
            classification="chrom_assigned",
            reversed=False,  # Will be filled later
            cobiont_taxid=None,
            cobiont_sci=None,
            assigned_ref_id=ref_id,
            ref_gene_proportion=gene_proportion,
            contig_len=contig_len,
            gc_content=_get_gc(contig),
            gc_deviation=gc_dev,
            synteny_score=synteny_score,
            classification_confidence=confidence,
            # Chromosome-scale vs fragment fields
            ref_coverage=ref_cov,
            is_chromosome_scale=is_scale,
            chromosome_scale_basis=scale_basis,
            has_5p_telomere=has_5p,
            has_3p_telomere=has_3p,
            # Collinearity score
            collinearity_score=collin_score,
            # Rearrangement hypothesis
            rearrangement_candidates=rearrangement_candidates,
        ))
        classified_contigs.add(contig)

    # 1b. Chromosome-length contigs WITHOUT reference assignment
    # (but not cobionts - those are handled separately)
    for contig, contig_len in query_lengths.items():
        if contig in classified_contigs:
            continue
        if contig_len < chr_like_minlen:
            continue
        # Skip known cobionts - they should be classified as cobionts, not chrom_unassigned
        if contig in cobionts:
            continue

        gc_dev = _gc_deviation_vs_asm(contig)  # Use assembly chromosome GC baseline

        # Confidence is inherently low/medium for unassigned contigs
        # Medium: GC similar to assembly chromosomes (might be a real chromosome from a divergent region)
        # Low: GC different from assembly (might be cobiont or unusual sequence)
        confidence = "medium"
        if gc_dev is not None and gc_dev > 2.0:
            confidence = "low"

        # This contig is chromosome-length but has no synteny assignment
        classifications.append(ContigClassification(
            original_name=contig,
            new_name="",  # Will be filled later
            classification="chrom_unassigned",
            reversed=False,
            cobiont_taxid=None,
            cobiont_sci=None,
            assigned_ref_id=None,
            ref_gene_proportion=None,
            contig_len=contig_len,
            gc_content=_get_gc(contig),
            gc_deviation=gc_dev,
            synteny_score=0.0,  # No synteny evidence
            classification_confidence=confidence,
        ))
        classified_contigs.add(contig)

    # 2. Organelle contigs
    def _organelle_clf(contig: str, classification: str, new_name: str,
                       confidence: str) -> ContigClassification:
        hit = organelle_hits.get(contig) if organelle_hits else None
        return ContigClassification(
            original_name=contig,
            new_name=new_name,
            classification=classification,
            reversed=False,
            cobiont_taxid=None,
            cobiont_sci=None,
            assigned_ref_id=hit.organelle_type if hit else (new_name.split("_")[0] or None),
            ref_gene_proportion=None,
            contig_len=query_lengths.get(contig, 0),
            gc_content=_get_gc(contig),
            gc_deviation=None,  # Organelles have different GC, don't compare to nuclear
            classification_confidence=confidence,
            **organelle_fields(hit, classification, query_lengths.get(contig, 0)),
        )

    # organelle_complete: one contig covers the reference. High confidence when
    # it covers >= 98% of it, medium otherwise.
    for organelle, contig in (("chrC", chrC_contig), ("chrM", chrM_contig)):
        if contig and contig not in classified_contigs:
            hit = organelle_hits.get(contig) if organelle_hits else None
            confidence = organelle_complete_confidence(hit)
            classifications.append(_organelle_clf(contig, "organelle_complete", organelle, confidence))
            classified_contigs.add(contig)

    # organelle_partial: the fewest contigs that together cover the reference
    # when no single contig does; named chrM_1, chrM_2, ... in selection order.
    for organelle, members in sorted((organelle_partial or {}).items()):
        for i, contig in enumerate(members, start=1):
            if contig not in classified_contigs:
                classifications.append(
                    _organelle_clf(contig, "organelle_partial", f"{organelle}_{i}", "medium"))
                classified_contigs.add(contig)

    # Organelle debris: medium confidence, low if under 60% of the contig aligns
    for contig in sorted(organelle_debris):
        if contig not in classified_contigs:
            hit = organelle_hits.get(contig) if organelle_hits else None
            confidence = "low" if hit and hit.coverage < 0.60 else "medium"
            classifications.append(_organelle_clf(contig, "organelle_fragment", "", confidence))
            classified_contigs.add(contig)

    # 3. rDNA contigs
    # rDNA: Confidence based on coverage and identity
    for contig in rdna_contigs:
        if contig not in classified_contigs:
            # Assembly chromosome GC baseline, with whole-contig GC: leaving
            # the arrays out of an rDNA contig would leave only its flank.
            gc_dev = (gc_deviation(_get_gc(contig), asm_gc_mean_whole, asm_gc_std_whole)
                      if gc_satellite_masked is not None and asm_gc_std_whole is not None
                      else gc_deviation(_get_gc(contig), asm_gc_mean, asm_gc_std))
            hit = rdna_hits.get(contig) if rdna_hits else None
            # High confidence if coverage >= 80% and identity >= 95%
            # Medium confidence if coverage >= 50% (our threshold)
            # Low confidence if borderline
            confidence = "medium"
            if hit:
                if hit.coverage >= 0.80 and hit.identity >= 0.95:
                    confidence = "high"
                elif hit.coverage < 0.60:
                    confidence = "low"
            # Keep a passing synteny assignment as annotation; the contig is
            # binned and named as rDNA and is not scaffolded by default.
            ref_id = best_ref.get(contig) or None
            ident = None
            if ref_id and ev.qr_best_chain_ident:
                ident = float(ev.qr_best_chain_ident.get((contig, ref_id), 0.0) or 0.0) or None
            classifications.append(ContigClassification(
                original_name=contig,
                new_name="",
                classification="rDNA",
                reversed=False,
                cobiont_taxid=None,
                cobiont_sci=None,
                assigned_ref_id=ref_id,
                ref_gene_proportion=None,
                contig_len=query_lengths.get(contig, 0),
                gc_content=_get_gc(contig),
                gc_deviation=gc_dev,
                seq_identity_vs_ref=ident,
                classification_confidence=confidence,
            ))
            classified_contigs.add(contig)

    # 4. Cobionts
    for contig, hit in cobionts.items():
        if contig not in classified_contigs:
            contig_len = query_lengths.get(contig, 0)
            gc_dev = _gc_deviation_vs_asm(contig)  # Use assembly chromosome GC baseline

            # Compute confidence based on coverage and GC deviation
            # High confidence: high coverage (>0.8) AND (GC deviation > 2 std from assembly)
            # Medium confidence: moderate coverage (0.5-0.8) OR conflicting evidence
            # Low confidence: low coverage (<0.5) AND some synteny evidence
            confidence = "high"
            if hit.coverage < 0.5:
                confidence = "low"
            elif hit.coverage < 0.8:
                confidence = "medium"
            # GC deviation supports cobiont classification
            if gc_dev is not None and gc_dev > 2.0:
                confidence = "high"

            classifications.append(ContigClassification(
                original_name=contig,
                new_name="",
                classification="cobiont",
                reversed=False,
                cobiont_taxid=hit.taxid,
                cobiont_sci=hit.sci_name,
                assigned_ref_id=None,
                ref_gene_proportion=None,
                contig_len=contig_len,
                gc_content=_get_gc(contig),
                gc_deviation=gc_dev,
                cobiont_score=min(1.0, hit.score / 1e9) if hit.score else None,  # Normalize to 0-1 range
                cobiont_coverage=hit.coverage,
                classification_confidence=confidence,
            ))
            classified_contigs.add(contig)

    # 5. Chromosome debris (from chr-vs-chr alignment detection)
    # Confidence based on coverage, identity, and GC deviation
    for contig in chromosome_debris:
        if contig not in classified_contigs:
            ref_id = best_ref.get(contig, "")
            gc_dev = _gc_deviation_vs_asm(contig)  # Use assembly chromosome GC baseline
            hit = chrom_debris_hits.get(contig) if chrom_debris_hits else None
            # High: ≥90% coverage and ≥99.5% gap-compressed identity.
            # Medium: below either (the gate itself is
            # --chr-debris-min-cov / --chr-debris-min-identity). GC more
            # than 3σ from the assembly's chromosomes lowers it one step.
            confidence = "high"
            if hit and (hit.coverage < 0.90 or hit.identity < 0.995):
                confidence = "medium"
            if gc_dev is not None and gc_dev > 3.0:
                confidence = "medium" if confidence == "high" else "low"
            classifications.append(ContigClassification(
                original_name=contig,
                new_name="",
                classification="chrom_debris",
                reversed=False,
                cobiont_taxid=None,
                cobiont_sci=None,
                assigned_ref_id=ref_id if ref_id else None,
                ref_gene_proportion=None,
                contig_len=query_lengths.get(contig, 0),
                gc_content=_get_gc(contig),
                gc_deviation=gc_dev,
                classification_confidence=confidence,
            ))
            classified_contigs.add(contig)

    # 5b. Chromosome fragments: sub-chr_like_minlen contigs that passed the
    # reference-assignment synteny gate (best_ref present).  Split from
    # chrom_debris by reference-footprint containment: a fragment whose
    # footprint is largely contained within a longer contig's footprint on the
    # same reference AND aligns at high identity is a redundant duplicate
    # (chrom_debris); otherwise it is unique chromosomal sequence too short to
    # be called a full chromosome (chrom_fragment).  Containment uses the
    # reference as a shared coordinate system, avoiding an all-vs-all query
    # alignment.  Runs after organelle/rDNA/cobiont/phase-6 debris (which take
    # precedence) and before the generic debris/unclassified fallbacks.
    ref_footprints = _build_ref_footprints(ev.macro_block_rows)

    # Seed anchor footprints with chrom_assigned contigs (per reference), then
    # grow greedily as longer fragments are kept, so a smaller fragment
    # contained within a kept larger fragment is also caught.  With contig
    # sets, a fragment of a set is compared with the anchors of its set only
    # (copies of another set are expected); key (ref, None) holds every
    # anchor, for fragments of no set.
    sets = contig_sets or {}
    anchor_intervals: Dict[Tuple[str, Optional[str]], List[Tuple[int, int]]] = defaultdict(list)

    def _add_anchor(contig: str, ref_id: str, fp: List[Tuple[int, int]]) -> None:
        keys = {(ref_id, None), (ref_id, sets.get(contig))}
        for key in keys:
            merged, _ = merge_intervals(anchor_intervals.get(key, []) + fp)
            anchor_intervals[key] = merged

    for clf in classifications:
        if clf.classification == "chrom_assigned" and clf.assigned_ref_id:
            fp = ref_footprints.get((clf.original_name, clf.assigned_ref_id))
            if fp:
                _add_anchor(clf.original_name, clf.assigned_ref_id, fp)

    # Candidates: best_ref present (passed the gate), sub-threshold length, not
    # already classified.  Longest-first so greedy anchor growth is stable.
    frag_candidates = [
        c for c, rid in best_ref.items()
        if rid
        and c not in classified_contigs
        and query_lengths.get(c, 0) < chr_like_minlen
    ]
    frag_candidates.sort(key=lambda c: query_lengths.get(c, 0), reverse=True)

    fragment_debris_min_identity = fragment_debris_min_identity_for(
        synteny_mode, fragment_debris_min_identity)
    n_fragment = 0
    n_fragment_debris = 0
    for contig in frag_candidates:
        ref_id = best_ref[contig]
        fp = ref_footprints.get((contig, ref_id), [])
        ident = 0.0
        if ev.qr_best_chain_ident:
            ident = float(ev.qr_best_chain_ident.get((contig, ref_id), 0.0) or 0.0)
        containment = _containment_fraction(
            fp, anchor_intervals.get((ref_id, sets.get(contig)), []))
        contig_len = query_lengths.get(contig, 0)

        is_redundant = (
            containment >= fragment_containment_frac
            and ident >= fragment_debris_min_identity
        )

        if is_redundant:
            # Redundant duplicate of already-placed chromosomal sequence.
            # Use the assembly GC baseline, as for other non-keeper categories.
            gc_dev = _gc_deviation_vs_asm(contig)
            high_ident = _FRAGMENT_DEBRIS_HIGH_IDENTITY.get(synteny_mode, 0.95)
            confidence = "high" if (ident >= high_ident and containment >= 0.90) else "medium"
            classifications.append(ContigClassification(
                original_name=contig,
                new_name="",
                classification="chrom_debris",
                reversed=False,
                cobiont_taxid=None,
                cobiont_sci=None,
                assigned_ref_id=ref_id,
                ref_gene_proportion=None,
                contig_len=contig_len,
                gc_content=_get_gc(contig),
                gc_deviation=gc_dev,
                seq_identity_vs_ref=ident if ident > 0 else None,
                classification_confidence=confidence,
            ))
            n_fragment_debris += 1
        else:
            # Unique chromosomal sequence, too short to call a full chromosome.
            # Validate GC against the reference baseline, as for chrom_assigned.
            gc_dev = _gc_deviation_vs_ref(contig)
            ref_cov = None
            if ref_lengths and ev.qr_ref_span_bp:
                ref_span = ev.qr_ref_span_bp.get((contig, ref_id), 0)
                ref_len = ref_lengths.get(ref_id, 0)
                if ref_len > 0:
                    ref_cov = ref_span / ref_len
            confidence = "high"
            if ident and ident < _LOW_IDENTITY.get(synteny_mode, 0.5):
                confidence = "low"
            elif ident and ident < _MEDIUM_IDENTITY.get(synteny_mode, 0.8):
                confidence = "medium"
            if gc_dev is not None and gc_dev > 3.0:
                confidence = "low"
            elif gc_dev is not None and gc_dev > 2.0 and confidence == "high":
                confidence = "medium"
            telo = (telomere_results or {}).get(contig)
            classifications.append(ContigClassification(
                original_name=contig,
                new_name="",
                classification="chrom_fragment",
                reversed=False,
                cobiont_taxid=None,
                cobiont_sci=None,
                assigned_ref_id=ref_id,
                ref_gene_proportion=None,
                contig_len=contig_len,
                gc_content=_get_gc(contig),
                gc_deviation=gc_dev,
                synteny_score=min(1.0, ref_cov) if ref_cov else 0.0,
                ref_coverage=ref_cov,
                is_chromosome_scale=False,
                has_5p_telomere=telo.has_5p_telomere if telo else False,
                has_3p_telomere=telo.has_3p_telomere if telo else False,
                seq_identity_vs_ref=ident if ident > 0 else None,
                classification_confidence=confidence,
            ))
            n_fragment += 1
            # Grow the anchor set so smaller contained fragments are caught
            if fp:
                _add_anchor(contig, ref_id, fp)
        classified_contigs.add(contig)

    if n_fragment or n_fragment_debris:
        logger.info(
            f"Chromosome fragments: {n_fragment} chrom_fragment, "
            f"{n_fragment_debris} reclassified as chrom_debris (contained "
            f"≥{fragment_containment_frac:.0%}, identity ≥{fragment_debris_min_identity:.1%})"
        )

    # 6. Other debris (from reference/protein alignment detection)
    # Confidence based on coverage, identity, protein hits, and GC deviation
    for contig in other_debris:
        if contig not in classified_contigs:
            # Check if this contig has synteny support
            ref_id = best_ref.get(contig, "")
            classification = "chrom_debris" if ref_id else "debris"
            gc_dev = _gc_deviation_vs_asm(contig)  # Use assembly chromosome GC baseline
            hit = other_debris_hits.get(contig) if other_debris_hits else None

            # Confidence based on detection evidence (mode-dependent)
            confidence = "medium"
            if hit:
                if synteny_mode == "nucleotide":
                    # Nucleotide mode: protein_hits is always 0, use coverage/identity only
                    if hit.coverage >= 0.80:
                        confidence = "high"
                    elif hit.coverage < 0.55:
                        confidence = "low"
                else:
                    # Protein mode: use coverage and protein hits
                    # High: ≥80% coverage OR ≥5 protein hits
                    # Medium: ≥50% coverage OR ≥2 protein hits (our threshold)
                    # Low: borderline
                    if hit.coverage >= 0.80 or hit.protein_hits >= 5:
                        confidence = "high"
                    elif hit.coverage < 0.55 and hit.protein_hits < 3:
                        confidence = "low"

            # GC deviation penalty
            if gc_dev is not None and gc_dev > 3.0 and not ref_id:
                confidence = "low"

            classifications.append(ContigClassification(
                original_name=contig,
                new_name="",
                classification=classification,
                reversed=False,
                cobiont_taxid=None,
                cobiont_sci=None,
                assigned_ref_id=ref_id if ref_id else None,
                ref_gene_proportion=None,
                contig_len=query_lengths.get(contig, 0),
                gc_content=_get_gc(contig),
                gc_deviation=gc_dev,
                classification_confidence=confidence,
            ))
            classified_contigs.add(contig)

    # 7. Unclassified (everything else)
    # Low confidence by definition - no evidence for any classification
    for contig in query_lengths.keys():
        if contig not in classified_contigs:
            gc_dev = _gc_deviation_vs_asm(contig)  # Use assembly chromosome GC baseline
            classifications.append(ContigClassification(
                original_name=contig,
                new_name="",
                classification="unclassified",
                reversed=False,
                cobiont_taxid=None,
                cobiont_sci=None,
                assigned_ref_id=None,
                ref_gene_proportion=None,
                contig_len=query_lengths.get(contig, 0),
                gc_content=_get_gc(contig),
                gc_deviation=gc_dev,
                classification_confidence="low",
            ))

    # Circular elements: reroute circular contigs from the weak, non-organelle
    # categories to circular_element.  Runs before subgenome inference and
    # naming so rerouted contigs are excluded from chromosome grouping.
    if circular_known:
        n_circular = apply_circular_reclassification(
            classifications, circular_contigs or set()
        )
        if n_circular:
            logger.info(
                f"Circular elements: {n_circular} contig(s) reclassified as "
                "circular_element (circular, not organelle/rDNA/cobiont/chromosome)"
            )

    assign_ref_copies(classifications, ref_footprints, contig_sets=contig_sets)
    mark_fission_pieces(classifications, ev.macro_block_rows, ref_lengths or {},
                        telomere_results, min_cover=chr_scale_threshold)
    demote_split_copies(classifications, ref_footprints)

    # Query subgenome sets: given (--contig-sets), else inferred when
    # multiple contigs map to the same reference.
    if contig_sets:
        apply_contig_sets(
            classifications, contig_sets,
            contig_set_labels or list(dict.fromkeys(contig_sets.values())),
            ev.qr_best_chain_ident or {}, ref_footprints=ref_footprints,
            ref_ids=ref_lengths,
        )
    elif ev.qr_best_chain_ident:
        cluster_scores, fit_pairs = subgenome_cluster_scores(ev, query_lengths)
        infer_query_subgenomes(
            classifications=classifications,
            qr_best_chain_ident=ev.qr_best_chain_ident,
            qr_cluster_score=cluster_scores,
            subgenome_k=subgenome_k,
            ref_footprints=ref_footprints,
            cluster_fit_pairs=fit_pairs,
            min_separation=(
                _MIN_SUBGENOME_SEPARATION if ev.qr_gc_ident
                else _MIN_SUBGENOME_SEPARATION_COVERAGE_SCORE
            ),
        )

    assign_contig_names(
        classifications,
        query_lengths,
        add_subgenome_suffix,
        ref_norm_to_orig=ref_norm_to_orig,
    )

    return classifications


def organelle_complete_confidence(hit: Optional[OrganelleHit]) -> str:
    """High when the complete contig (or its cut unit) covers >= 98% of the
    reference, medium otherwise."""
    if hit is None:
        return "high"
    ref_cov = hit.unit.ref_coverage if hit.unit is not None else hit.ref_coverage
    return "high" if ref_cov >= 0.98 else "medium"


def organelle_fields(hit: Optional[OrganelleHit], classification: str,
                     qlen: int) -> Dict[str, object]:
    """``organelle_*`` ContigClassification fields of a contig.  For a
    complete contig with a unit (cut from a concatemer or trimmed of
    overlapping ends), they describe the unit written as the organelle.
    Complete and partial contigs carry the layout they are written with."""
    unit = hit.unit if hit is not None and classification == "organelle_complete" else None
    if unit is not None:
        ref_len = qlen / hit.length_ratio if hit.length_ratio else 0
        ref_cov, query_cov, identity = unit.ref_coverage, unit.query_coverage, unit.identity
        len_ratio = (unit.end - unit.start) / ref_len if ref_len else None
    elif hit is not None:
        ref_cov, query_cov, identity, len_ratio = (
            hit.ref_coverage, hit.coverage, hit.identity, hit.length_ratio)
    else:
        ref_cov = query_cov = identity = len_ratio = None
    return dict(
        organelle_ref_cov=ref_cov,
        organelle_query_cov=query_cov,
        organelle_identity=identity,
        organelle_len_ratio=len_ratio,
        organelle_unit=(unit.start, unit.end, unit.reverse) if unit is not None else None,
        organelle_layout=(hit.layout if hit is not None and classification in (
            "organelle_complete", "organelle_partial") else None),
        organelle_ref=hit.ref_name if hit is not None else None,
        organelle_ref_margin=hit.ref_margin if hit is not None else None,
    )


def apply_organelle_swaps(
    classifications: List[ContigClassification],
    swaps: Dict[str, Tuple[Optional[str], str]],
    organelle_hits: Dict[str, OrganelleHit],
) -> None:
    """Apply organelle -> (old, new) complete-contig swaps from
    ``detection.organelle.repick_by_read_depth()``.

    The new contig becomes ``organelle_complete`` named after the organelle;
    the old one becomes ``organelle_fragment`` with no name.  Call
    ``assign_contig_names(overwrite=True)`` afterwards.
    """
    by_name = {c.original_name: c for c in classifications}
    for organelle, (old, new) in swaps.items():
        clf = by_name.get(new)
        if clf is not None:
            clf.classification = "organelle_complete"
            clf.new_name = organelle
            clf.classification_confidence = organelle_complete_confidence(organelle_hits.get(new))
            for k, v in organelle_fields(organelle_hits.get(new), clf.classification,
                                         clf.contig_len).items():
                setattr(clf, k, v)
        clf = by_name.get(old) if old is not None else None
        if clf is not None:
            clf.classification = "organelle_fragment"
            clf.new_name = ""
            clf.classification_confidence = "medium"
            for k, v in organelle_fields(organelle_hits.get(old), clf.classification,
                                         clf.contig_len).items():
                setattr(clf, k, v)


def apply_master_circle(
    classifications: List[ContigClassification],
    calls: OrganelleCalls,
    organelle: str,
    carrier: str,
    circle,
    ref_len: int,
) -> None:
    """Attach a constructed circle (``organelle_graph.MasterCircle``) to
    *carrier*: it becomes the ``organelle_complete`` contig written as the
    circle, and the other members of a partial set become
    ``organelle_fragment``.  Updates *calls* the same way.  Call
    ``assign_contig_names(overwrite=True)`` afterwards."""
    members = [c for c in calls.partial.pop(organelle, []) if c != carrier]
    by_name = {c.original_name: c for c in classifications}
    for name in members:
        hit = calls.hits.get(name)
        if hit is not None:
            hit.status = "debris"
        calls.debris.add(name)
        clf = by_name.get(name)
        if clf is not None:
            clf.classification = "organelle_fragment"
            clf.new_name = ""
            clf.classification_confidence = "medium"
            for k, v in organelle_fields(hit, clf.classification, clf.contig_len).items():
                setattr(clf, k, v)
    hit = calls.hits.get(carrier)
    if hit is not None:
        hit.status = "complete"
    calls.debris.discard(carrier)
    setattr(calls, f"{organelle}_contig", carrier)
    calls.set_ref_coverage[organelle] = circle.ref_coverage
    calls.circles[organelle] = circle
    clf = by_name.get(carrier)
    if clf is None:
        return
    clf.classification = "organelle_complete"
    clf.new_name = organelle
    clf.classification_confidence = "high" if circle.reads else "medium"
    for k, v in organelle_fields(hit, clf.classification, clf.contig_len).items():
        setattr(clf, k, v)
    # The circle, not the contig: oriented and rotated already
    clf.organelle_ref_cov = circle.ref_coverage
    clf.organelle_query_cov = circle.query_coverage
    clf.organelle_len_ratio = len(circle.sequence) / ref_len if ref_len else None
    if getattr(circle, "identity", None) is not None:
        clf.organelle_identity = circle.identity
    clf.organelle_unit = None
    clf.organelle_layout = None
    clf.organelle_graph = circle.summary()


def assign_contig_names(
    classifications: List[ContigClassification],
    query_lengths: Dict[str, int],
    add_subgenome_suffix: Optional[str],
    ref_norm_to_orig: Optional[Dict[str, str]] = None,
    overwrite: bool = False,
) -> None:
    """Set ``new_name`` on each classification from generate_contig_names().

    With ``overwrite=False`` only empty names are filled. With
    ``overwrite=True`` every name is regenerated except the fixed
    organelle names (chrC/chrM, chrM_1...); use this after a contig has been
    moved out of a chromosome class, so it loses its chromosome-style name.
    ``redundancy_target`` (a contig's new name) follows the renaming.
    """
    name_mapping = generate_contig_names(
        classifications,
        query_lengths,
        add_subgenome_suffix,
        ref_norm_to_orig=ref_norm_to_orig,
    )
    input_name = {c.new_name: c.original_name for c in classifications if c.new_name}
    for clf in classifications:
        if overwrite and clf.classification not in ("organelle_complete", "organelle_partial"):
            clf.new_name = ""
        if not clf.new_name:
            clf.new_name = name_mapping.get(clf.original_name, clf.original_name)
    current = {c.original_name: c.new_name for c in classifications}
    for clf in classifications:
        if clf.redundancy_target:
            target = input_name.get(clf.redundancy_target, clf.redundancy_target)
            clf.redundancy_target = current.get(target, clf.redundancy_target)
