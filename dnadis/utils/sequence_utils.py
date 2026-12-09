#!/usr/bin/env python3
"""
Sequence utilities for dnadis.

Contains functions for FASTA reading, writing, and DNA sequence manipulation.
"""
from __future__ import annotations

import hashlib
import json
import re
from pathlib import Path
from typing import Dict, List, Optional, Set, Tuple

from dnadis.utils.io_utils import (
    BgzfWriter,
    is_gzip_path,
    merge_intervals,
    open_maybe_gzip,
    open_text_writer,
)
from dnadis.utils.logging_config import get_logger

logger = get_logger("sequence_utils")


# ----------------------------
# FASTA sequence utilities
# ----------------------------
_COMPLEMENT = str.maketrans("ATCGatcgNnRrYySsWwKkMmBbDdHhVv", "TAGCtagcNnYyRrSsWwMmKkVvHhDdBb")


def reverse_complement(seq: str) -> str:
    """Return the reverse complement of a DNA sequence."""
    return seq.translate(_COMPLEMENT)[::-1]


def read_fasta_lengths(fasta_path: Path) -> dict[str, int]:
    """
    Return dict: seqname -> length for a FASTA that may be gzipped.
    """
    lengths: dict[str, int] = {}
    name: Optional[str] = None
    seqlen = 0

    with open_maybe_gzip(fasta_path, "rt") as fh:
        for line in fh:
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    lengths[name] = seqlen
                name = line[1:].strip().split()[0]
                seqlen = 0
            else:
                seqlen += len(line.strip())

    if name is not None:
        lengths[name] = seqlen

    return lengths


def read_fasta_sequences(fasta_path: Path, warn_size_gb: float = 2.0) -> Dict[str, str]:
    """Read FASTA file and return dict of name -> sequence.

    Note: This loads the entire file into memory. For very large genomes,
    consider using write_filtered_fasta() which streams data instead.

    Args:
        fasta_path: Path to FASTA file (plain or gzipped)
        warn_size_gb: Warn if file exceeds this size in GB (default 2.0)

    Returns:
        Dict mapping sequence name to sequence string
    """
    # Check file size and warn for large files
    try:
        file_size_gb = fasta_path.stat().st_size / (1024**3)
        if file_size_gb > warn_size_gb:
            logger.warning(
                f"Loading {file_size_gb:.1f} GB FASTA into memory. "
                "This may use significant RAM."
            )
    except OSError:
        pass  # File might be gzipped, size check less meaningful

    sequences: Dict[str, str] = {}
    name: Optional[str] = None
    seq_parts: List[str] = []

    with open_maybe_gzip(fasta_path, "rt") as fh:
        for line in fh:
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    sequences[name] = "".join(seq_parts)
                name = line[1:].strip().split()[0]
                seq_parts = []
            else:
                seq_parts.append(line.strip())

    if name is not None:
        sequences[name] = "".join(seq_parts)

    return sequences


def fasta_has_records(path: Path) -> bool:
    """True if *path* (plain or gzipped) exists and holds at least one record.

    Unlike a file-size check, this treats an empty BGZF file (EOF block only)
    as empty.
    """
    try:
        with open_maybe_gzip(path, "rt") as fh:
            for line in fh:
                if line.strip():
                    return line.startswith(">")
    except (OSError, EOFError):
        pass
    return False


def write_fasta(
    sequences: Dict[str, str], output_path: Path, wrap: int = 80, threads: int = 1,
) -> None:
    """Write sequences to FASTA file with line wrapping.

    A ``.gz``/``.bgz`` *output_path* is written BGZF-compressed.
    """
    with open_text_writer(output_path, threads=threads) as out:
        for rec in _fasta_records(sequences, wrap):
            out.write(rec)


def _fasta_records(sequences: Dict[str, str], wrap: int):
    """Yield the text of each FASTA record as written by :func:`write_fasta`."""
    for name, seq in sequences.items():
        lines = [f">{name}\n"]
        lines.extend(seq[i:i + wrap] + "\n" for i in range(0, len(seq), wrap))
        yield "".join(lines)


def write_fasta_if_changed(
    sequences: Dict[str, str], output_path: Path, wrap: int = 80, threads: int = 1,
) -> bool:
    """Write a FASTA unless *output_path* already holds exactly that content.

    A ``.gz``/``.bgz`` *output_path* is written BGZF-compressed and compared
    on its decompressed content.  Leaving an unchanged file untouched keeps
    its mtime, so downstream outputs checked with
    ``io_utils.output_is_current`` stay reusable.  Returns True if the file
    was written.
    """
    compressed = is_gzip_path(output_path)
    new_size = 0
    new_hash = hashlib.md5()
    for rec in _fasta_records(sequences, wrap):
        b = rec.encode()
        new_size += len(b)
        new_hash.update(b)
    try:
        if compressed or output_path.stat().st_size == new_size:
            old_hash = hashlib.md5()
            old_size = 0
            with open_maybe_gzip(output_path, "rb") as fh:
                for chunk in iter(lambda: fh.read(1 << 20), b""):
                    old_size += len(chunk)
                    old_hash.update(chunk)
            if old_size == new_size and old_hash.digest() == new_hash.digest():
                return False
    except (OSError, EOFError):
        pass
    tmp_path = output_path.with_name(output_path.name + ".tmp")
    out = BgzfWriter(tmp_path, threads=threads) if compressed else tmp_path.open("w")
    with out:
        for rec in _fasta_records(sequences, wrap):
            out.write(rec)
    tmp_path.replace(output_path)
    return True


def write_filtered_fasta(
    input_fasta: Path,
    output_fasta: Path,
    include_contigs: Set[str],
    wrap: int = 80,
) -> None:
    """Write a filtered FASTA containing only specified contigs.

    Streams through the input to avoid loading entire genome into memory.
    """
    with open_maybe_gzip(input_fasta, "rt") as fh, output_fasta.open("w") as out:
        writing = False
        for line in fh:
            if line.startswith(">"):
                name = line[1:].strip().split()[0]
                writing = name in include_contigs
                if writing:
                    out.write(line)
            elif writing:
                out.write(line)


def is_hifiasm_circular(contig_name: str) -> bool:
    """Check if a contig name has hifiasm's circular suffix.

    Primary contigs and unitigs are named ``ptg000001c``/``utg000001c``;
    haplotype-resolved contigs ``h1tg000001c``, ``h2tg000001c``.
    """
    return bool(_HIFIASM_CIRCULAR_RE.match(contig_name))


_HIFIASM_CIRCULAR_RE = re.compile(r"(?:[pu]tg|h\d+tg)\d+c(?![0-9A-Za-z])")


def _read_fasta_names(path: Path) -> Set[str]:
    """Return the set of sequence names (first whitespace-delimited token) in a FASTA."""
    names: Set[str] = set()
    with open_maybe_gzip(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                names.add(line[1:].strip().split()[0])
    return names


def _find_sibling_circ_fasta(query_fasta: Path) -> Optional[Path]:
    """Locate an assembler-emitted circular-contig FASTA sibling of ``query_fasta``.

    Matches the hifiasm convention where ``<stem>.fasta[.gz]`` is accompanied by
    ``<stem>.circ.fasta[.gz]`` (e.g. ``*.bp.p_ctg.fasta.gz`` ->
    ``*.bp.p_ctg.circ.fasta.gz``).  Returns the first match, or None.
    """
    name = query_fasta.name
    for ext in (".fasta.gz", ".fa.gz", ".fasta", ".fa"):
        if name.endswith(ext):
            sibling = query_fasta.with_name(name[: -len(ext)] + ".circ" + ext)
            if sibling.exists():
                return sibling
    # Fallback: any *.circ.fasta* in the same directory.
    for cand in sorted(query_fasta.parent.glob("*.circ.fa*")):
        return cand
    return None


def resolve_circular_contigs(
    query_fasta: Path,
    all_names: Set[str],
    circular_fasta: Optional[Path] = None,
    circular_list: Optional[Path] = None,
) -> Tuple[Set[str], bool]:
    """Resolve which query contigs are circular, from the best available source.

    Sources are tried in priority order:
      1. ``circular_list`` — a text file of circular contig names (one per line).
      2. ``circular_fasta`` — a FASTA whose sequence names are the circular set
         (e.g. hifiasm's ``*.p_ctg.circ.fasta.gz``).
      3. an auto-detected ``*.circ.fasta*`` sibling of ``query_fasta``.
      4. the hifiasm ``ptg\\d+c`` contig-name heuristic (only if any name matches).

    Returns ``(circular_names, known)``.  ``known`` is True when a source was
    available (so non-members are genuinely linear); when no source applies it is
    False and ``circular_names`` is empty (circularity is simply unknown, and
    ``is_circular`` should stay None rather than False).
    """
    if circular_list is not None:
        with open(circular_list) as fh:
            names = {ln.strip().split()[0] for ln in fh if ln.strip() and not ln.startswith("#")}
        return (names & all_names), True
    if circular_fasta is not None:
        return (_read_fasta_names(circular_fasta) & all_names), True
    sibling = _find_sibling_circ_fasta(query_fasta)
    if sibling is not None:
        logger.info(f"Using circular-contig set from {sibling.name}")
        return (_read_fasta_names(sibling) & all_names), True
    heuristic = {n for n in all_names if is_hifiasm_circular(n)}
    if heuristic:
        logger.info(f"Inferred {len(heuristic)} circular contig(s) from hifiasm name suffix")
        return heuristic, True
    return set(), False


def calculate_gc_content(seq: str) -> float:
    """Calculate GC content of a DNA sequence.

    Args:
        seq: DNA sequence string

    Returns:
        GC content as fraction (0.0-1.0). Returns 0.0 for empty sequences
        or sequences with only ambiguous bases.
    """
    seq_upper = seq.upper()
    gc_count = seq_upper.count("G") + seq_upper.count("C")
    # Only count unambiguous bases (A, T, G, C)
    total = (
        seq_upper.count("A")
        + seq_upper.count("T")
        + seq_upper.count("G")
        + seq_upper.count("C")
    )
    if total == 0:
        return 0.0
    return gc_count / total


def calculate_gc_content_fasta(fasta_path: Path) -> Dict[str, float]:
    """Calculate GC content for all sequences in a FASTA file.

    Streams through the file to avoid loading entire genome into memory.

    Args:
        fasta_path: Path to FASTA file (plain or gzipped)

    Returns:
        Dict mapping sequence name to GC content (0.0-1.0)
    """
    gc_contents: Dict[str, float] = {}
    name: Optional[str] = None
    gc_count = 0
    total_count = 0

    with open_maybe_gzip(fasta_path, "rt") as fh:
        for line in fh:
            if not line:
                continue
            if line.startswith(">"):
                # Save previous sequence's GC content
                if name is not None:
                    gc_contents[name] = (gc_count / total_count) if total_count > 0 else 0.0
                name = line[1:].strip().split()[0]
                gc_count = 0
                total_count = 0
            else:
                seq = line.strip().upper()
                gc_count += seq.count("G") + seq.count("C")
                total_count += seq.count("A") + seq.count("T") + seq.count("G") + seq.count("C")

    # Save last sequence
    if name is not None:
        gc_contents[name] = (gc_count / total_count) if total_count > 0 else 0.0

    return gc_contents


def calculate_gc_content_excluding(
    fasta_path: Path,
    exclude: Dict[str, List[Tuple[int, int]]],
) -> Dict[str, float]:
    """GC content of the listed sequences with the given intervals left out.

    Streams through the FASTA and counts bases only in sequences named in
    ``exclude``.  Intervals are 0-based, half-open ``(start, end)`` and may
    overlap.  As in calculate_gc_content_fasta(), only A/C/G/T count toward
    the denominator.  A sequence with no unambiguous base left is omitted.

    Args:
        fasta_path: Path to FASTA file (plain or gzipped)
        exclude: Sequence name -> intervals to leave out

    Returns:
        Dict mapping each listed sequence found in the FASTA to the GC content
        (0.0-1.0) of its remaining bases
    """
    masks = {n: merge_intervals(ivs)[0] for n, ivs in exclude.items() if ivs}
    gc_contents: Dict[str, float] = {}
    name: Optional[str] = None
    spans: List[Tuple[int, int]] = []
    span_i = pos = gc_count = total_count = 0

    def _count(seq: str) -> None:
        nonlocal gc_count, total_count
        seq = seq.upper()
        g_c = seq.count("G") + seq.count("C")
        gc_count += g_c
        total_count += g_c + seq.count("A") + seq.count("T")

    def _finish() -> None:
        if name is not None and total_count > 0:
            gc_contents[name] = gc_count / total_count

    with open_maybe_gzip(fasta_path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                _finish()
                name = line[1:].strip().split()[0]
                if name not in masks:
                    name = None
                    continue
                spans = masks[name]
                span_i = pos = gc_count = total_count = 0
                continue
            if name is None:
                continue
            seq = line.strip()
            start, end = pos, pos + len(seq)
            pos = end
            # Count the parts of [start, end) outside the masked spans
            while span_i < len(spans) and spans[span_i][1] <= start:
                span_i += 1
            cur = start
            j = span_i
            while j < len(spans) and spans[j][0] < end and cur < end:
                s, e = spans[j]
                if s > cur:
                    _count(seq[cur - start:s - start])
                cur = max(cur, e)
                j += 1
            if cur < end:
                _count(seq[cur - start:])
    _finish()
    return gc_contents


# Shortest N run read as a scaffold gap.  Shorter runs are ambiguity codes.
GAP_MIN_N = 10

_N_RUN = re.compile(r"[Nn]+")


def scan_fasta_gaps(
    fasta_path: Path, min_run: int = GAP_MIN_N
) -> Dict[str, List[Tuple[int, int]]]:
    """Find N runs of at least ``min_run`` bp in every sequence of a FASTA.

    Streams the file; runs that cross line breaks are joined.

    Returns:
        Dict mapping sequence name to its gaps as 0-based half-open
        (start, end) intervals, in order.  Sequences without gaps are absent.
    """
    gaps: Dict[str, List[Tuple[int, int]]] = {}
    name: Optional[str] = None
    pos = 0
    run_start: Optional[int] = None  # open run reaching the end of the last line

    def close(end: int) -> None:
        if run_start is not None and end - run_start >= min_run:
            gaps.setdefault(name, []).append((run_start, end))

    with open_maybe_gzip(fasta_path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    close(pos)
                name = line[1:].strip().split()[0]
                pos = 0
                run_start = None
                continue
            seq = line.strip()
            if not seq:
                continue
            if run_start is not None and seq[0] not in "Nn":
                close(pos)  # the open run ended with the last line
                run_start = None
            for m in _N_RUN.finditer(seq):
                start = run_start if (m.start() == 0 and run_start is not None) else pos + m.start()
                run_start = start
                if m.end() < len(seq):
                    close(pos + m.end())
                    run_start = None
            pos += len(seq)
    if name is not None:
        close(pos)
    return gaps


def calculate_gc_stats(gc_contents: Dict[str, float]) -> tuple[float, float]:
    """Calculate mean and standard deviation of GC contents.

    Args:
        gc_contents: Dict of sequence name to GC content

    Returns:
        Tuple of (mean, std_dev). Returns (0.0, 0.0) if empty.
    """
    if not gc_contents:
        return 0.0, 0.0

    values = list(gc_contents.values())
    n = len(values)
    mean = sum(values) / n

    if n < 2:
        return mean, 0.0

    variance = sum((x - mean) ** 2 for x in values) / (n - 1)
    std_dev = variance ** 0.5

    return mean, std_dev


# ----------------------------
# GC content caching
# ----------------------------


def write_gc_content_tsv(
    tsv_path: Path,
    metadata_path: Path,
    ref_gc: Dict[str, float],
    qry_gc: Dict[str, float],
    ref_path: Path,
    qry_path: Path,
) -> None:
    """Write GC content cache file with metadata for validation.

    Args:
        tsv_path: Path for TSV output
        metadata_path: Path for JSON metadata
        ref_gc: Reference GC content dict
        qry_gc: Query GC content dict
        ref_path: Path to reference FASTA (for cache validation)
        qry_path: Path to query FASTA (for cache validation)
    """
    # Write TSV with source column
    with tsv_path.open("w") as f:
        f.write("source\tseqid\tgc_content\n")
        for seqid, gc in ref_gc.items():
            f.write(f"reference\t{seqid}\t{gc:.6f}\n")
        for seqid, gc in qry_gc.items():
            f.write(f"query\t{seqid}\t{gc:.6f}\n")

    # Write metadata for cache validation
    ref_resolved = ref_path.resolve()
    qry_resolved = qry_path.resolve()

    metadata = {
        "ref_path": str(ref_resolved),
        "ref_name": ref_path.name,
        "ref_mtime": ref_resolved.stat().st_mtime if ref_resolved.exists() else 0,
        "ref_size": ref_resolved.stat().st_size if ref_resolved.exists() else 0,
        "query_path": str(qry_resolved),
        "query_name": qry_path.name,
        "query_mtime": qry_resolved.stat().st_mtime if qry_resolved.exists() else 0,
        "query_size": qry_resolved.stat().st_size if qry_resolved.exists() else 0,
        "ref_seqs": len(ref_gc),
        "query_seqs": len(qry_gc),
    }

    with metadata_path.open("w") as f:
        json.dump(metadata, f, indent=2)


def read_gc_content_tsv(tsv_path: Path) -> Tuple[Dict[str, float], Dict[str, float]]:
    """Read cached GC content from TSV file.

    Args:
        tsv_path: Path to GC content TSV

    Returns:
        Tuple of (ref_gc, qry_gc) dicts
    """
    ref_gc: Dict[str, float] = {}
    qry_gc: Dict[str, float] = {}

    with tsv_path.open() as f:
        header = f.readline()  # Skip header
        for line in f:
            parts = line.strip().split("\t")
            if len(parts) != 3:
                continue
            source, seqid, gc_str = parts
            gc = float(gc_str)
            if source == "reference":
                ref_gc[seqid] = gc
            elif source == "query":
                qry_gc[seqid] = gc

    return ref_gc, qry_gc


def check_gc_cache(
    tsv_path: Path,
    metadata_path: Path,
    ref_path: Path,
    qry_path: Path,
) -> bool:
    """Check if GC content cache is valid.

    Validates that:
    - TSV and metadata files exist
    - Reference and query paths match
    - File modification times haven't changed
    - File sizes haven't changed

    Args:
        tsv_path: Path to GC content TSV
        metadata_path: Path to metadata JSON
        ref_path: Current reference FASTA path
        qry_path: Current query FASTA path

    Returns:
        True if cache is valid and can be reused
    """
    if not tsv_path.exists() or not metadata_path.exists():
        return False

    try:
        with metadata_path.open() as f:
            metadata = json.load(f)
    except (json.JSONDecodeError, OSError):
        return False

    ref_resolved = ref_path.resolve()
    qry_resolved = qry_path.resolve()

    # Check reference file
    if metadata.get("ref_path") != str(ref_resolved):
        logger.info(
            f"GC cache invalid: ref path changed "
            f"(cached={metadata.get('ref_name', 'unknown')}, current={ref_path.name})"
        )
        return False

    try:
        ref_stat = ref_resolved.stat()
        if metadata.get("ref_mtime", 0) != ref_stat.st_mtime:
            logger.info(f"GC cache invalid: ref file modified ({ref_path.name})")
            return False
        if metadata.get("ref_size", 0) != ref_stat.st_size:
            logger.info(f"GC cache invalid: ref file size changed ({ref_path.name})")
            return False
    except OSError:
        return False

    # Check query file
    if metadata.get("query_path") != str(qry_resolved):
        logger.info(
            f"GC cache invalid: query path changed "
            f"(cached={metadata.get('query_name', 'unknown')}, current={qry_path.name})"
        )
        return False

    try:
        qry_stat = qry_resolved.stat()
        if metadata.get("query_mtime", 0) != qry_stat.st_mtime:
            logger.info(f"GC cache invalid: query file modified ({qry_path.name})")
            return False
        if metadata.get("query_size", 0) != qry_stat.st_size:
            logger.info(f"GC cache invalid: query file size changed ({qry_path.name})")
            return False
    except OSError:
        return False

    return True


# ----------------------------
# Reference-only GC content caching
# ----------------------------


def write_ref_gc_tsv(
    tsv_path: Path,
    metadata_path: Path,
    ref_gc: Dict[str, float],
    ref_path: Path,
) -> None:
    """Write reference-only GC content cache file with metadata.

    Args:
        tsv_path: Path for TSV output
        metadata_path: Path for JSON metadata
        ref_gc: Reference GC content dict (seqid -> gc_content)
        ref_path: Path to reference FASTA (for cache validation)
    """
    with tsv_path.open("w") as f:
        f.write("seqid\tgc_content\n")
        for seqid, gc in ref_gc.items():
            f.write(f"{seqid}\t{gc:.6f}\n")

    ref_resolved = ref_path.resolve()
    try:
        ref_stat = ref_resolved.stat()
        ref_mtime = ref_stat.st_mtime
        ref_size = ref_stat.st_size
    except OSError:
        ref_mtime = 0
        ref_size = 0

    metadata = {
        "ref_path": str(ref_resolved),
        "ref_name": ref_path.name,
        "ref_mtime": ref_mtime,
        "ref_size": ref_size,
        "ref_seqs": len(ref_gc),
    }

    with metadata_path.open("w") as f:
        json.dump(metadata, f, indent=2)


def read_ref_gc_tsv(tsv_path: Path) -> Dict[str, float]:
    """Read cached reference-only GC content from TSV file.

    Args:
        tsv_path: Path to reference GC content TSV

    Returns:
        Dict mapping sequence name to GC content (0.0-1.0)
    """
    ref_gc: Dict[str, float] = {}

    with tsv_path.open() as f:
        f.readline()  # Skip header
        for line in f:
            parts = line.strip().split("\t")
            if len(parts) != 2:
                continue
            seqid, gc_str = parts
            ref_gc[seqid] = float(gc_str)

    return ref_gc


def check_ref_gc_cache(
    tsv_path: Path,
    metadata_path: Path,
    ref_path: Path,
) -> bool:
    """Check if reference-only GC content cache is valid.

    Validates that TSV and metadata files exist, and that the reference
    file path, mtime, and size all match.

    Args:
        tsv_path: Path to GC content TSV
        metadata_path: Path to metadata JSON
        ref_path: Current reference FASTA path

    Returns:
        True if cache is valid and can be reused
    """
    if not tsv_path.exists() or not metadata_path.exists():
        return False

    try:
        with metadata_path.open() as f:
            metadata = json.load(f)
    except (json.JSONDecodeError, OSError):
        return False

    ref_resolved = ref_path.resolve()

    if metadata.get("ref_path") != str(ref_resolved):
        logger.info(
            f"Ref GC cache invalid: ref path changed "
            f"(cached={metadata.get('ref_name', 'unknown')}, current={ref_path.name})"
        )
        return False

    try:
        ref_stat = ref_resolved.stat()
        if metadata.get("ref_mtime", 0) != ref_stat.st_mtime:
            logger.info(f"Ref GC cache invalid: ref file modified ({ref_path.name})")
            return False
        if metadata.get("ref_size", 0) != ref_stat.st_size:
            logger.info(f"Ref GC cache invalid: ref file size changed ({ref_path.name})")
            return False
    except OSError:
        return False

    return True
