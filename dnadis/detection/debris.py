#!/usr/bin/env python3
"""
Chromosome debris detection for dnadis.

Contains functions for identifying contigs that are assembly artifacts -
near-identical copies of chromosome contigs that should be classified as debris.
"""
from __future__ import annotations

from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Optional, Set, Tuple

from dnadis.alignment.external_tools import get_minimap2_exe, run_minimap2
from dnadis.models import DebrisHit
from dnadis.utils.io_utils import merge_intervals
from dnadis.utils.logging_config import get_logger
from dnadis.utils.sequence_utils import write_filtered_fasta

logger = get_logger("debris")


def paf_coverage_identity(
    paf: Path, query_lengths: Dict[str, int],
) -> Dict[str, Tuple[float, float]]:
    """Per query: fraction of its length aligned, and gap-compressed identity.

    Coverage merges every alignment. Identity is 1 - ``de`` over primary
    alignments, weighted by alignment block length: BLAST identity
    (matches / block length) counts each indel column as a mismatch, so a
    copy carrying a few kb of indel scored below 0.90 at 99% identity, and
    pooling secondary alignments to paralogous copies lowered it further.
    Records without a ``de`` tag use matches / block length.
    """
    intervals: Dict[str, List[Tuple[int, int]]] = defaultdict(list)
    ident_bp: Dict[str, float] = defaultdict(float)
    block_bp: Dict[str, int] = defaultdict(int)
    with paf.open("r") as fh:
        for line in fh:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 12:
                continue
            try:
                qs, qe = int(fields[2]), int(fields[3])
                matches, blen = int(fields[9]), int(fields[10])
            except ValueError:
                continue
            qname = fields[0]
            if query_lengths.get(qname, 0) <= 0:
                continue
            intervals[qname].append((min(qs, qe), max(qs, qe)))
            tags = {t[:2]: t[5:] for t in fields[12:]}
            if tags.get("tp", "P") != "P" or blen <= 0:
                continue
            try:
                ident = 1.0 - float(tags["de"])
            except (KeyError, ValueError):
                ident = matches / blen
            ident_bp[qname] += ident * blen
            block_bp[qname] += blen

    out: Dict[str, Tuple[float, float]] = {}
    for qname, ivs in intervals.items():
        _, covered = merge_intervals(ivs)
        identity = ident_bp[qname] / block_bp[qname] if block_bp[qname] else 0.0
        out[qname] = (covered / query_lengths[qname], identity)
    return out


def detect_chromosome_debris(
    query_fasta: Path,
    query_lengths: Dict[str, int],
    chromosome_contigs: Set[str],
    work_dir: Path,
    threads: int,
    min_coverage: float = 0.80,
    min_identity: float = 0.98,
    exclude_contigs: Optional[Set[str]] = None,
) -> Tuple[Set[str], Dict[str, DebrisHit]]:
    """Identify contigs that are assembly artifacts: near-identical copies of chromosome contigs.

    MOTIVATION: Genome assemblers (especially hifiasm) can produce multiple representations
    of the same genomic region - haplotigs, bubble branches, or other duplicates. These
    contigs are nearly identical to portions of the primary chromosome contigs and should
    be classified as debris rather than left as "unclassified" or mistakenly flagged as
    cobionts. This detection method aligns candidate contigs against the *assembled*
    chromosome contigs (not the reference) to catch these assembly-specific artifacts.

    This complements reference-based debris detection (classify_debris_and_unclassified),
    which catches sequences with homology to the reference genome but may miss:
    - Non-coding duplicates (no protein hits)
    - Assembly artifacts specific to this assembly (not in reference)

    Uses minimap2/mm2plus with asm5 preset (assembly-to-assembly, high identity) to find
    contigs with high coverage (>=80%) and high identity (>=98%) to chromosome contigs.
    Identity is gap-compressed (see paf_coverage_identity()).

    Args:
        query_fasta: Path to query FASTA containing all contigs
        query_lengths: Dict of contig name -> length
        chromosome_contigs: Set of contigs already classified as chromosomes
        work_dir: Working directory for intermediate files
        threads: Number of threads for alignment
        min_coverage: Min fraction of query aligned to classify as debris (default 0.80)
        min_identity: Min gap-compressed identity to classify as debris (default 0.98)
        exclude_contigs: Set of contigs to exclude from debris detection

    Returns:
        Tuple of:
        - Set of contig names classified as chromosome_debris
        - Dict mapping contig name to DebrisHit with coverage, identity, and source
    """
    if exclude_contigs is None:
        exclude_contigs = set()

    work_dir.mkdir(parents=True, exist_ok=True)

    if not chromosome_contigs:
        logger.info("No chromosome contigs for debris detection")
        return set(), {}

    # Check for minimap2/mm2plus
    if not get_minimap2_exe():
        logger.warning("Neither minimap2 nor mm2plus found, skipping chromosome debris detection")
        return set(), {}

    # Create FASTA of chromosome contigs as reference (streaming to avoid loading entire genome)
    chrs_fasta = work_dir / "chromosome_contigs.fa"
    if not chrs_fasta.exists():
        write_filtered_fasta(query_fasta, chrs_fasta, chromosome_contigs)
    logger.info(f"Created chromosome reference for debris detection: {len(chromosome_contigs)} contigs")

    # Create FASTA of candidate contigs to test (streaming)
    excluded = chromosome_contigs | exclude_contigs
    candidate_contigs = set(query_lengths.keys()) - excluded

    if not candidate_contigs:
        logger.info("No candidate contigs for debris detection")
        return set(), {}

    candidates_fasta = work_dir / "debris_candidates.fa"
    if not candidates_fasta.exists():
        write_filtered_fasta(query_fasta, candidates_fasta, candidate_contigs)

    # Run minimap2/mm2plus: candidates (query) vs chromosomes (reference)
    paf_out = work_dir / "debris_vs_chrs.paf"
    success = run_minimap2(
        ref=chrs_fasta,
        qry=candidates_fasta,
        paf_out=paf_out,
        threads=threads,
        preset="asm5",  # assembly-to-assembly preset, high identity
        extra_args=["-c"],  # output CIGAR
    )
    if not success:
        return set(), {}

    # Identify debris: high coverage and identity
    debris_contigs: Set[str] = set()
    debris_hits: Dict[str, DebrisHit] = {}

    for qname, (coverage, identity) in paf_coverage_identity(paf_out, query_lengths).items():
        qlen = query_lengths[qname]
        if coverage >= min_coverage and identity >= min_identity:
            debris_contigs.add(qname)
            debris_hits[qname] = DebrisHit(
                coverage=coverage,
                identity=identity,
                protein_hits=0,  # No protein hits from assembly-to-assembly alignment
                source="chromosome",
            )
            logger.info(
                f"Chromosome debris: {qname} ({qlen:,} bp, cov={coverage:.2f}, ident={identity:.2f})"
            )

    logger.info(f"Chromosome debris contigs: {len(debris_contigs)}")
    return debris_contigs, debris_hits
