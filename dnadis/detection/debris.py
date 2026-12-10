#!/usr/bin/env python3
"""
Chromosome debris detection for dnadis.

Contains functions for identifying contigs that are assembly artifacts -
near-identical copies of chromosome contigs that should be classified as debris.
"""
from __future__ import annotations

import hashlib
import json
import re
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Optional, Set, Tuple

from dnadis.alignment.external_tools import get_minimap2_exe, run_minimap2
from dnadis.models import DebrisHit
from dnadis.utils.io_utils import file_exists_and_valid, merge_intervals
from dnadis.utils.logging_config import get_logger
from dnadis.utils.sequence_utils import write_filtered_fasta

logger = get_logger("debris")


_PRIMARY_TYPES = {"P", "I"}  # minimap2 tp:A: primary, primary inversion
_CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")


def _gap_compressed_identity(tags: Dict[str, str]) -> Optional[float]:
    """1 - ``de``, or the same quantity from ``NM`` and the CIGAR.

    Gap-compressed divergence is (mismatches + gap opens) / (aligned
    columns + gap opens); NM counts mismatches plus inserted and deleted
    bases, so mismatches = NM - indel bases.
    """
    if "de" in tags:
        try:
            return 1.0 - float(tags["de"])
        except ValueError:
            pass
    if "cg" not in tags or "NM" not in tags:
        return None
    try:
        nm = int(tags["NM"])
    except ValueError:
        return None
    m_bp = indel_bp = gap_opens = 0
    for n, op in _CIGAR_RE.findall(tags["cg"]):
        if op in "M=X":
            m_bp += int(n)
        elif op in "ID":
            indel_bp += int(n)
            gap_opens += 1
    if m_bp + gap_opens <= 0:
        return None
    mismatches = max(nm - indel_bp, 0)
    return 1.0 - (mismatches + gap_opens) / (m_bp + gap_opens)


def paf_coverage_identity(
    paf: Path, query_lengths: Dict[str, int],
) -> Dict[str, Tuple[float, float]]:
    """Per query: fraction of its length aligned, and gap-compressed identity.

    Both come from primary alignments (``tp:A:P``, and ``tp:A:I`` inversions).
    Identity is 1 - ``de``, weighted by alignment block length: BLAST
    identity (matches / block length) counts each indel column as a
    mismatch, so a copy carrying a few kb of indel scored below 0.90 at 99%
    identity. Secondary alignments are left out of both, so a stretch that
    aligns only to a divergent paralog adds no coverage. Records without
    ``de`` use NM and the CIGAR; records with neither use matches / block
    length, with a warning, since that measure is lower than the floor
    expects.
    """
    intervals: Dict[str, List[Tuple[int, int]]] = defaultdict(list)
    ident_bp: Dict[str, float] = defaultdict(float)
    block_bp: Dict[str, int] = defaultdict(int)
    n_blast = 0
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
            tags = {t[:2]: t[5:] for t in fields[12:]}
            if tags.get("tp", "P") not in _PRIMARY_TYPES:
                continue
            intervals[qname].append((min(qs, qe), max(qs, qe)))
            if blen <= 0:
                continue
            ident = _gap_compressed_identity(tags)
            if ident is None:
                ident = matches / blen
                n_blast += 1
            ident_bp[qname] += ident * blen
            block_bp[qname] += blen

    if n_blast:
        logger.warning(
            f"{paf.name}: {n_blast} primary alignments carry neither de nor NM/cg; "
            "their identity is matches / block length, which counts indel columns "
            "as mismatches"
        )
    out: Dict[str, Tuple[float, float]] = {}
    for qname, ivs in intervals.items():
        _, covered = merge_intervals(ivs)
        identity = ident_bp[qname] / block_bp[qname] if block_bp[qname] else 0.0
        out[qname] = (covered / query_lengths[qname], identity)
    return out


def _inputs_record(
    query_fasta: Path, chromosome_contigs: Set[str], candidate_contigs: Set[str],
) -> str:
    """What the debris alignment was made from: query file and both name sets."""
    st = query_fasta.stat()
    h = hashlib.sha256()
    for names in (chromosome_contigs, candidate_contigs):
        h.update("\n".join(sorted(names)).encode())
        h.update(b"\0")
    return json.dumps({
        "query": str(query_fasta.resolve()),
        "query_size": st.st_size,
        "query_mtime_ns": st.st_mtime_ns,
        "contigs_sha256": h.hexdigest(),
    }, sort_keys=True) + "\n"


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

    excluded = chromosome_contigs | exclude_contigs
    candidate_contigs = set(query_lengths.keys()) - excluded
    if not candidate_contigs:
        logger.info("No candidate contigs for debris detection")
        return set(), {}

    # The alignment is reused only while its record matches the query file
    # and both contig sets; the record survives `dnadis cleanup`, which
    # removes the FASTAs below.
    chrs_fasta = work_dir / "chromosome_contigs.fa"
    candidates_fasta = work_dir / "debris_candidates.fa"
    paf_out = work_dir / "debris_vs_chrs.paf"
    record_path = paf_out.with_name(paf_out.name + ".inputs")
    record = _inputs_record(query_fasta, chromosome_contigs, candidate_contigs)
    current = (
        file_exists_and_valid(paf_out)
        and record_path.exists()
        and record_path.read_text() == record
    )
    if not current:
        paf_out.unlink(missing_ok=True)
        record_path.unlink(missing_ok=True)
        write_filtered_fasta(query_fasta, chrs_fasta, chromosome_contigs)
        write_filtered_fasta(query_fasta, candidates_fasta, candidate_contigs)
        logger.info(
            f"Debris detection: {len(candidate_contigs)} candidates vs "
            f"{len(chromosome_contigs)} chromosome contigs"
        )

    # Run minimap2/mm2plus: candidates (query) vs chromosomes (reference)
    success = run_minimap2(
        ref=chrs_fasta,
        qry=candidates_fasta,
        paf_out=paf_out,
        threads=threads,
        preset="asm5",  # assembly-to-assembly preset, high identity
        extra_args=["-c"],  # output CIGAR
    )
    if success and not current:
        record_path.write_text(record)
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
