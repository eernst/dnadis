#!/usr/bin/env python3
"""
rDNA detection for dnadis.

Contains functions for identifying contigs with significant ribosomal DNA content.
"""
from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional, Set, Tuple

from dnadis.detection.blast import (
    run_blastn_megablast,
    run_makeblastdb,
)
from dnadis.models import RdnaHit
from dnadis.utils.io_utils import merge_intervals
from dnadis.utils.logging_config import get_logger

logger = get_logger("rdna")


RDNA_DATA_DIR = Path(__file__).resolve().parent.parent / "data" / "rdna"

@dataclass(frozen=True)
class RdnaPreset:
    """A bundled 45S reference: one transcription unit (18S-5.8S-25S/28S
    with its spacers) and the length range of the species' whole repeat
    unit (transcribed region + IGS), which bounds rDNA period detection."""
    fasta: str
    min_period: int
    max_period: int


# By preset name.  Plant units are about 10 kb; human units about 43-45 kb,
# of which the IGS (about 31 kb, rich in Alu and other repeats, left out of
# the bundled unit) is the larger part.
RDNA_REF_PRESETS: Dict[str, RdnaPreset] = {
    "arabidopsis": RdnaPreset("athal-45s-ref.fa", 5_000, 25_000),
    "human": RdnaPreset("human-45s-ref.fa", 30_000, 60_000),
}
DEFAULT_RDNA_PRESET = "arabidopsis"


def _preset_for(rdna_ref: Optional[Path]) -> Optional[RdnaPreset]:
    if rdna_ref is None:
        return None
    for preset in RDNA_REF_PRESETS.values():
        if Path(rdna_ref).resolve() == (RDNA_DATA_DIR / preset.fasta).resolve():
            return preset
    return None


def rdna_features_path(rdna_ref: Optional[Path], features_arg: Optional[str] = None) -> Optional[Path]:
    """Sub-feature TSV for the rDNA reference: ``--rdna-ref-features`` if
    given, else the bundled one next to a bundled reference
    (``<name>-features.tsv`` for ``<name>-ref.fa``), else None."""
    if features_arg:
        return Path(features_arg)
    preset = _preset_for(rdna_ref)
    if preset is None:
        return None
    path = RDNA_DATA_DIR / preset.fasta.replace("-ref.fa", "-features.tsv")
    return path if path.exists() else None


def parse_unit_range(value: str) -> Tuple[int, int]:
    """``MIN-MAX`` in bp (``30000-60000``) for ``--rdna-unit-range``."""
    try:
        lo, hi = (int(v.replace("_", "").replace(",", "")) for v in str(value).split("-"))
    except ValueError:
        raise ValueError(f"--rdna-unit-range {value!r}: expected MIN-MAX in bp, e.g. 30000-60000")
    if not 0 < lo < hi:
        raise ValueError(f"--rdna-unit-range {value!r}: need 0 < MIN < MAX")
    return lo, hi


def rdna_period_bounds(rdna_ref: Optional[Path],
                       unit_range: Optional[str] = None) -> Tuple[int, int]:
    """(min, max) rDNA repeat unit: ``--rdna-unit-range`` if given, else the
    preset's range for a bundled reference, else the plant-sized default of
    rdna_consensus.py."""
    from dnadis.detection.rdna_consensus import DEFAULT_PERIOD_BOUNDS
    if unit_range:
        return parse_unit_range(unit_range)
    preset = _preset_for(rdna_ref)
    if preset is not None:
        return preset.min_period, preset.max_period
    return DEFAULT_PERIOD_BOUNDS


def rdna_setup_error(
    rdna_ref_arg: Optional[str | Path],
    rdna_ref: Optional[Path],
    features_arg: Optional[str],
    unit_range: Optional[str],
    consensus: bool,
) -> Optional[str]:
    """Why the rDNA options cannot run, or None.

    - an explicit ``--rdna-ref`` that is neither a file nor a bundled name;
    - a ``--rdna-ref-features`` file that does not exist;
    - a malformed ``--rdna-unit-range``;
    - with the consensus step on, a ``--rdna-ref`` FASTA of your own with
      no ``--rdna-ref-features`` and no Infernal: nothing could place the
      rRNA genes on the consensus, and loci would then include
      IGS-only hits.
    """
    explicit = rdna_ref_arg is not None and str(rdna_ref_arg).lower() != "default"
    if explicit and rdna_ref is None:
        return (f"--rdna-ref {rdna_ref_arg}: not a file and not a bundled reference "
                f"({', '.join(sorted(RDNA_REF_PRESETS))})")
    if features_arg and not Path(features_arg).is_file():
        return f"--rdna-ref-features {features_arg}: file not found"
    if unit_range:
        try:
            parse_unit_range(unit_range)
        except ValueError as e:
            return str(e)
    if consensus and rdna_ref is not None and _preset_for(rdna_ref) is None and not features_arg:
        from dnadis.utils.io_utils import have_exe
        if not (have_exe("cmscan") and have_exe("cmpress")):
            return (f"--rdna-ref {rdna_ref_arg} is your own FASTA: the rDNA consensus step "
                    "needs Infernal (conda install -c bioconda infernal) to find the rRNA "
                    "genes on it, or a --rdna-ref-features TSV for that FASTA; or skip the "
                    "step with --skip-rdna-consensus")
    return None


def prepare_rdna_reference(rdna_ref_arg: Optional[str | Path]) -> Optional[Path]:
    """Resolve ``--rdna-ref`` to a FASTA path.

    An existing file is used as given. Otherwise the value names a bundled
    reference (``RDNA_REF_PRESETS``, any case); ``None`` or ``default`` is
    ``DEFAULT_RDNA_PRESET``. Returns None, with a warning, when neither
    applies.
    """
    arg = str(rdna_ref_arg) if rdna_ref_arg is not None else "default"
    if Path(arg).is_file():
        logger.info(f"Using user-provided rDNA reference: {arg}")
        return Path(arg)

    preset = arg.lower()
    if preset == "default":
        preset = DEFAULT_RDNA_PRESET
    if preset in RDNA_REF_PRESETS:
        path = RDNA_DATA_DIR / RDNA_REF_PRESETS[preset].fasta
        if path.exists():
            logger.info(f"Using bundled {preset} rDNA reference: {path}")
            return path
        logger.warning(f"Bundled {preset} rDNA reference not found: {path}")
        return None

    logger.warning(f"rDNA reference not found: {arg} (not a file, and not one of the "
                   f"bundled references: {', '.join(sorted(RDNA_REF_PRESETS))})")
    return None


# Most rDNA seed hits kept per contig (see detect_rdna_contigs())
RDNA_SEED_MAX_HSPS = 50000


def detect_rdna_contigs(
    query_fasta: Path,
    query_lengths: Dict[str, int],
    rdna_ref: Path,
    work_dir: Path,
    threads: int,
    min_coverage: float,
    exclude_contigs: Set[str],
) -> Tuple[Set[str], Dict[str, RdnaHit], Dict[str, List[Tuple[int, int]]]]:
    """Identify contigs with significant rDNA content.

    Returns:
        Tuple of:
        - set of contig names with coverage >= min_coverage
        - dict mapping contig name to RdnaHit with coverage and identity details
        - dict mapping ALL contig names (including those below threshold) to
          their raw BLAST hit intervals [(start, end), ...] for downstream
          rDNA consensus building
    """
    work_dir.mkdir(parents=True, exist_ok=True)

    # Create BLAST database for rDNA
    rdna_db = work_dir / "rdna_ref"
    run_makeblastdb(rdna_ref, rdna_db, err_path=work_dir / "makeblastdb_rdna.err")

    # Run BLAST
    # rDNA arrays are highly repetitive.  max_hsps caps the hits per contig,
    # and a unit gives 2-4 HSPs, so 100 covered only ~1.2 Mb of a 2.4 Mb NOR
    # array; allow for arrays of thousands of units.
    blast_out = work_dir / "rdna_blast.txt"
    run_blastn_megablast(
        query_fasta=query_fasta,
        db_paths=[str(rdna_db)],
        output_path=blast_out,
        threads=threads,
        max_hsps=RDNA_SEED_MAX_HSPS,
        err_path=work_dir / "blastn_rdna.err",
        # Outputs from before the options were recorded kept 100 HSPs
        reuse_unrecorded=False,
    )

    # Parse results with coverage and identity tracking
    query_intervals: Dict[str, List[Tuple[int, int]]] = defaultdict(list)
    query_matches: Dict[str, int] = defaultdict(int)
    query_alnlen: Dict[str, int] = defaultdict(int)

    if blast_out.exists() and blast_out.stat().st_size > 0:
        with blast_out.open("r") as fh:
            for line in fh:
                if not line.strip() or line.startswith("#"):
                    continue
                fields = line.rstrip("\n").split("\t")
                if len(fields) < 12:
                    continue

                qseqid = fields[0]
                try:
                    pident = float(fields[2])
                    aln_length = int(fields[3])
                    qstart = int(fields[6])
                    qend = int(fields[7])
                except ValueError:
                    continue

                if qstart > qend:
                    qstart, qend = qend, qstart

                query_intervals[qseqid].append((qstart, qend))
                # Compute matches from percent identity and alignment length
                matches = int(pident * aln_length / 100.0)
                query_matches[qseqid] += matches
                query_alnlen[qseqid] += aln_length

    # max_hsps is per contig (one subject); a contig at the cap may have
    # more of its array unaligned, which leaves its span and GC mask short.
    for qseqid, intervals in sorted(query_intervals.items()):
        if len(intervals) >= RDNA_SEED_MAX_HSPS:
            logger.warning(
                f"{qseqid}: rDNA seed BLAST reached its cap of {RDNA_SEED_MAX_HSPS:,} hits; "
                "its rDNA array spans (and the GC left out for them) may be incomplete"
            )

    rdna_contigs: Set[str] = set()
    rdna_hits: Dict[str, RdnaHit] = {}

    for qseqid, intervals in query_intervals.items():
        if qseqid in exclude_contigs:
            continue

        _, total_bp = merge_intervals(intervals)
        qlen = query_lengths.get(qseqid, 0)
        coverage = (total_bp / qlen) if qlen > 0 else 0.0

        # Compute identity
        total_matches = query_matches[qseqid]
        total_alnlen = query_alnlen[qseqid]
        identity = (total_matches / total_alnlen) if total_alnlen > 0 else 0.0

        if coverage >= min_coverage:
            rdna_contigs.add(qseqid)
            rdna_hits[qseqid] = RdnaHit(coverage=coverage, identity=identity)
            logger.info(f"rDNA contig: {qseqid} ({qlen:,} bp, cov={coverage:.2f}, ident={identity:.3f})")

    return rdna_contigs, rdna_hits, dict(query_intervals)
