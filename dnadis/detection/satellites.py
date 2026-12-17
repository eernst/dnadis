"""Satellite arrays: tandem repeats left out of the GC check of confidence.

A satellite array (a maize knob of 180 bp knob180 units, a centromeric CentC
array, a subtelomeric array) is AT- or GC-rich and can be tens of megabases
long, so it moves a chromosome's GC by several standard deviations without
saying anything about whether the chromosome is assigned correctly. In one
maize assembly, 61 Mb of arrays on one chromosome (most of it an expanded
knob) put it 2.3 SD from the reference baseline; without them, 0.6.

Arrays are found from the sequence alone, with no repeat library: in each
window, a tandem array repeats its k-mers once per unit, so few of the
window's k-mers are distinct, while genes and dispersed transposons
(including LTR pairs) rarely repeat a k-mer within a few kilobases. Windows
with fewer than ``max_distinct_frac`` distinct k-mers are joined into spans.
Units up to about a third of the window (3 kb in 10 kb windows) repeat often
enough to be found; rDNA units (~10 kb) are not, and are left out of the GC
check separately (rdna_consensus.rdna_gc_mask_spans()).

The spans are used only for the GC behind ``gc_deviation`` and the GC
baselines (reference and assembly); ``gc_content`` stays whole-contig.
"""
from __future__ import annotations

import json
import os
from concurrent.futures import FIRST_COMPLETED, Future, ThreadPoolExecutor, wait
from pathlib import Path
from typing import Dict, Iterator, List, Optional, Set, Tuple

from dnadis.utils.io_utils import merge_intervals, open_maybe_gzip
from dnadis.utils.logging_config import get_logger

logger = get_logger("satellites")

# Bump when the detection changes, so cached spans are recomputed.
SATELLITE_RULES_VERSION = 1
SATELLITE_WINDOW = 10_000
SATELLITE_K = 15
SATELLITE_MAX_DISTINCT_FRAC = 0.5
# Windows hashed at a time (~50 bytes per base of a chunk: ~0.5 GB)
_CHUNK_WINDOWS = 1_000


def _encode(seq: bytes):
    """2-bit codes of seq (A0 C1 G2 T3), 255 for any other base."""
    import numpy as np

    lut = np.full(256, 255, dtype=np.uint8)
    for base, code in zip(b"ACGTacgt", (0, 1, 2, 3, 0, 1, 2, 3)):
        lut[base] = code
    return lut[np.frombuffer(seq, dtype=np.uint8)]


def _kmer_hashes(codes, k: int):
    """2-bit hashes of every k-mer of codes, and which k-mers hold a base
    other than ACGT."""
    import numpy as np

    n = len(codes) - k + 1
    bad = codes == 255
    vals = np.where(bad, 0, codes).astype(np.int64)
    hashes = np.zeros(n, dtype=np.int64)
    for i in range(k):
        hashes = (hashes << 2) | vals[i:i + n]
    bad_kmer = np.convolve(bad.astype(np.int16), np.ones(k, dtype=np.int16), "valid") > 0
    return hashes, bad_kmer


def _distinct_fractions(seq: bytes, window: int, k: int):
    """Distinct-k-mer fraction of each window of seq (windows start every
    ``window`` bases; the last one may be shorter). A window with fewer than
    half its k-mers free of ambiguous bases gets 1.0 (never masked).
    Hashed _CHUNK_WINDOWS windows at a time, so memory does not grow with
    the sequence."""
    import numpy as np

    n_kmers = len(seq) - k + 1
    if n_kmers <= 0:
        return np.ones(0)
    n_windows = -(-n_kmers // window)
    out = np.ones(n_windows)
    for w0 in range(0, n_windows, _CHUNK_WINDOWS):
        a = w0 * window
        b = min(n_kmers, a + _CHUNK_WINDOWS * window)
        hashes, bad_kmer = _kmer_hashes(_encode(seq[a:b + k - 1]), k)
        full = (b - a) // window
        if full:
            out[w0:w0 + full] = _block_fractions(
                hashes[:full * window].reshape(-1, window).copy(),
                bad_kmer[:full * window].reshape(-1, window), window)
        if full * window < b - a:  # last, shorter window
            tail = hashes[full * window:].copy()[None, :]
            out[w0 + full] = _block_fractions(
                tail, bad_kmer[full * window:][None, :], tail.shape[1])[0]
    return out


def _block_fractions(blk, blk_bad, width: int):
    import numpy as np

    blk[blk_bad] = -1  # one shared value, subtracted below
    blk.sort(axis=1)
    distinct = (np.diff(blk, axis=1) != 0).sum(axis=1) + 1
    has_bad = blk_bad.any(axis=1)
    distinct = distinct - has_bad  # the -1 run is not a k-mer
    valid = (~blk_bad).sum(axis=1)
    return np.where(valid > width / 2, distinct / np.maximum(valid, 1), 1.0)


def satellite_spans_in_sequence(
    seq: bytes,
    window: int = SATELLITE_WINDOW,
    k: int = SATELLITE_K,
    max_distinct_frac: float = SATELLITE_MAX_DISTINCT_FRAC,
) -> List[Tuple[int, int]]:
    """Satellite spans of one sequence (0-based, half-open): runs of windows
    with fewer than ``max_distinct_frac`` distinct k-mers."""
    import numpy as np

    fracs = _distinct_fractions(seq, window, k)
    hit = np.flatnonzero(fracs < max_distinct_frac)
    spans: List[Tuple[int, int]] = []
    for w in hit:
        s, e = int(w) * window, min(len(seq), (int(w) + 1) * window)
        if spans and spans[-1][1] == s:
            spans[-1] = (spans[-1][0], e)
        else:
            spans.append((s, e))
    return spans


def _iter_fasta(path: Path, names: Optional[Set[str]]) -> Iterator[Tuple[str, bytes]]:
    """(name, sequence) for the sequences in names (all when None)."""
    name: Optional[str] = None
    parts: List[bytes] = []
    with open_maybe_gzip(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    yield name, b"".join(parts)
                name = line[1:].strip().split()[0]
                if names is not None and name not in names:
                    name = None
                parts = []
            elif name is not None:
                parts.append(line.strip().encode("ascii", "replace"))
    if name is not None:
        yield name, b"".join(parts)


def satellite_cache_record(
    fasta: Path,
    window: int = SATELLITE_WINDOW,
    k: int = SATELLITE_K,
    max_distinct_frac: float = SATELLITE_MAX_DISTINCT_FRAC,
) -> dict:
    """What cached spans of fasta depend on: the file (path, mtime, size), the
    parameters and SATELLITE_RULES_VERSION."""
    resolved = Path(fasta).resolve()
    try:
        st = resolved.stat()
        mtime, size = st.st_mtime, st.st_size
    except OSError:
        mtime, size = 0, 0
    return {
        "fasta": str(resolved),
        "mtime": mtime,
        "size": size,
        "window": window,
        "k": k,
        "max_distinct_frac": max_distinct_frac,
        "rules_version": SATELLITE_RULES_VERSION,
    }


def satellite_spans(
    fasta: Path,
    names: Set[str],
    cache_bed: Optional[Path] = None,
    window: int = SATELLITE_WINDOW,
    k: int = SATELLITE_K,
    max_distinct_frac: float = SATELLITE_MAX_DISTINCT_FRAC,
    threads: int = 1,
) -> Dict[str, List[Tuple[int, int]]]:
    """Satellite spans (0-based, half-open) of the sequences in names.

    Up to ``threads`` sequences (at most 8) are scanned at once: numpy
    releases the GIL in the hashing and sorting.  Memory is about one
    sequence plus 0.5 GB per thread (5.8 GB at 8 threads for maize, 44 s).

    With cache_bed, spans are written there (BED) with a JSON record beside it
    (``<cache_bed>.json``: FASTA path, mtime and size, parameters,
    SATELLITE_RULES_VERSION and the sequences scanned) and reused while the
    record matches and covers every requested sequence.
    """
    record = satellite_cache_record(fasta, window, k, max_distinct_frac)
    meta = Path(str(cache_bed) + ".json") if cache_bed else None
    if cache_bed is not None and meta is not None and cache_bed.exists() and meta.exists():
        try:
            cached = json.loads(meta.read_text())
        except (OSError, json.JSONDecodeError):
            cached = None
        if isinstance(cached, dict) and isinstance(cached.get("scanned"), list):
            cached_scanned = set(cached.pop("scanned"))
            if cached == record and names <= cached_scanned:
                try:
                    cached_spans = _read_cache_bed(cache_bed, names)
                except (OSError, ValueError) as e:  # damaged: recomputed
                    logger.warning(f"Could not read cached satellite arrays {cache_bed} ({e})")
                else:
                    logger.info(f"Reusing cached satellite arrays: {cache_bed}")
                    return cached_spans

    spans: Dict[str, List[Tuple[int, int]]] = {}
    scanned: Set[str] = set()
    workers = max(1, min(int(threads or 1), 8))
    with ThreadPoolExecutor(max_workers=workers) as pool:
        pending: Dict[str, Future] = {}

        def _collect(block: bool) -> None:
            done = [n for n, f in pending.items() if block or f.done()]
            for n in done:
                found = pending.pop(n).result()
                if found:
                    spans[n] = found

        for name, seq in _iter_fasta(fasta, names):
            scanned.add(name)
            # Hold at most one queued sequence per worker in memory
            while len(pending) >= workers:
                wait(list(pending.values()), return_when=FIRST_COMPLETED)
                _collect(False)
            pending[name] = pool.submit(satellite_spans_in_sequence, seq, window, k,
                                        max_distinct_frac)
        _collect(True)
    if cache_bed is not None and meta is not None:
        _write_cache(cache_bed, meta, spans, {**record, "scanned": sorted(scanned)})
    total = sum(e - s for ivs in spans.values() for s, e in ivs)
    logger.info(f"Satellite arrays: {total:,} bp in {len(spans)} of {len(scanned)} sequences "
                f"({Path(fasta).name})")
    return spans


def _read_cache_bed(cache_bed: Path, names: Set[str]) -> Dict[str, List[Tuple[int, int]]]:
    spans: Dict[str, List[Tuple[int, int]]] = {}
    with cache_bed.open() as fh:
        for line in fh:
            c, s, e = line.rstrip("\n").split("\t")[:3]
            if c in names:
                spans.setdefault(c, []).append((int(s), int(e)))
    return spans


def _write_cache(cache_bed: Path, meta: Path, spans: Dict[str, List[Tuple[int, int]]],
                 record: dict) -> None:
    """Write the span cache; a failure is logged, not raised (the spans are
    in hand, only the next run's reuse is lost)."""
    # Runs sharing a reference folder may write at once: own temp names
    tmp = Path(f"{cache_bed}.{os.getpid()}.tmp")
    tmp_meta = Path(f"{meta}.{os.getpid()}.tmp")
    try:
        with tmp.open("w") as fh:
            for c in sorted(spans):
                for s, e in spans[c]:
                    fh.write(f"{c}\t{s}\t{e}\n")
        tmp_meta.write_text(json.dumps(record, indent=1))
        # The record goes first and comes back last, so a crash between the
        # two replaces never leaves a BED with another scan's record. Two runs
        # writing at once can still pair them briefly; the assembly cache has
        # one writer per output prefix, and runs sharing a reference folder
        # scan the same chromosomes, so their spans are the same.
        meta.unlink(missing_ok=True)
        tmp.replace(cache_bed)
        tmp_meta.replace(meta)
    except OSError as e:
        logger.warning(f"Could not cache satellite arrays in {cache_bed} ({e})")
        for t in (tmp, tmp_meta):
            t.unlink(missing_ok=True)


def combine_gc_mask_spans(
    *span_sets: Dict[str, List[Tuple[int, int]]],
    lengths: Dict[str, int],
    max_masked_frac: float,
) -> Dict[str, List[Tuple[int, int]]]:
    """Merge per-contig span sets (rDNA arrays, satellite arrays) into the
    spans left out of each contig's GC. A contig with more than
    max_masked_frac of its length in the merged spans keeps whole-contig GC
    (left out of the result): what is left would be too little to judge."""
    out: Dict[str, List[Tuple[int, int]]] = {}
    contigs = set().union(*span_sets)
    for c in contigs:
        merged, total = merge_intervals([iv for spans in span_sets for iv in spans.get(c, [])])
        if merged and total <= max_masked_frac * lengths.get(c, 0):
            out[c] = merged
    return out
