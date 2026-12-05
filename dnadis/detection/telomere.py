#!/usr/bin/env python3
"""
Telomere detection module for dnadis.

Detects telomeric repeats at contig ends to identify assembly-complete chromosomes.
Telomere presence indicates the contig has actual chromosome ends, which takes
precedence over reference coverage for chromosome-scale classification.

Telomere motifs:
- Plants (default): TTTAGGG / CCCTAAA
- Vertebrates: TTAGGG / CCCTAA
- Custom via --telomere-motif

Detection algorithm:
1. Search first/last window_size bp of each contig
2. Find runs of tandem telomere repeats (min_repeats consecutive matches)
3. Call a telomere when the runs total at least min_bp; arrays are
   kilobases long, while a few repeats occur by chance in other simple
   sequence near contig ends
4. Return TelomereResult with 5' and 3' telomere status
"""
from __future__ import annotations

import json
import re
from pathlib import Path
from typing import Dict, Iterator, List, Optional, Tuple

from dnadis.models import TelomereResult
from dnadis.utils.logging_config import get_logger
from dnadis.utils.io_utils import open_maybe_gzip
from dnadis.utils.sequence_utils import read_fasta_sequences, reverse_complement

logger = get_logger("telomere")

# Default telomere motifs
DEFAULT_TELOMERE_MOTIF = "TTTAGGG"  # Plant telomere (forward strand)
# Version of the telomere calling rules, recorded with cached reference calls;
# bump it when detect_telomeres_single() changes what it calls.
TELOMERE_RULES_VERSION = 1
VERTEBRATE_TELOMERE_MOTIF = "TTAGGG"  # Vertebrate telomere


def _telomere_runs(
    sequence: str,
    motif: str,
    min_repeats: int = 3,
) -> Tuple[int, int]:
    """Measure tandem telomere repeat runs in a sequence.

    A run is at least ``min_repeats`` consecutive copies of the motif or its
    reverse complement.  Arrays carry variant repeats that break exact runs,
    so the bp of all runs is summed rather than taking the longest one.

    Args:
        sequence: DNA sequence to search
        motif: Telomere motif to search for (e.g., "TTTAGGG")
        min_repeats: Minimum consecutive repeats in a run

    Returns:
        Tuple of (total bp in runs, longest run in repeats)
    """
    fwd_bp, fwd_count, rev_bp, rev_count = _stranded_telomere_runs(
        sequence, motif, min_repeats)
    return fwd_bp + rev_bp, max(fwd_count, rev_count)


def _stranded_telomere_runs(
    sequence: str,
    motif: str,
    min_repeats: int = 3,
) -> Tuple[int, int, int, int]:
    """As :func:`_telomere_runs`, per strand: (bp, longest run) of the motif,
    then (bp, longest run) of its reverse complement."""
    if not sequence or not motif:
        return 0, 0, 0, 0

    sequence = sequence.upper()
    motif = motif.upper()
    out: List[int] = []
    for m in (motif, reverse_complement(motif)):
        total_bp = 0
        max_count = 0
        for match in re.finditer(f"(?:{re.escape(m)}){{{min_repeats},}}", sequence):
            run_bp = match.end() - match.start()
            total_bp += run_bp
            max_count = max(max_count, run_bp // len(m))
        out.extend((total_bp, max_count))
    return out[0], out[1], out[2], out[3]


def _g_rich_strand(motif: str) -> str:
    """The G-rich strand of a telomere motif (the 3' overhang strand), given
    either strand: the motif or its reverse complement, whichever has more G."""
    motif = motif.upper()
    rc = reverse_complement(motif)
    return motif if motif.count("G") >= rc.count("G") else rc


def telomere_arrays(
    sequence: str,
    motif: str = DEFAULT_TELOMERE_MOTIF,
    min_repeats: int = 3,
    max_gap: int = 500,
    offset: int = 0,
) -> List[Tuple[int, int, int, str]]:
    """Telomere repeat arrays in a sequence: (start, end, run bp, strand).

    Runs of ``min_repeats`` or more motif copies on one strand, with at most
    ``max_gap`` bp between consecutive runs (variant repeats), form one
    array.  Strand ``+`` (the motif) means the chromosome end lies to the
    right of the array, ``-`` (its reverse complement) to the left.
    Coordinates are 0-based, half-open, shifted by *offset*.
    """
    if not sequence or not motif:
        return []
    sequence = sequence.upper()
    motif = motif.upper()
    arrays: List[Tuple[int, int, int, str]] = []
    for m, strand in ((motif, "+"), (reverse_complement(motif), "-")):
        cur: Optional[List[int]] = None
        for match in re.finditer(f"(?:{re.escape(m)}){{{min_repeats},}}", sequence):
            s, e = match.start(), match.end()
            if cur is not None and s - cur[1] <= max_gap:
                cur[1] = e
                cur[2] += e - s
                continue
            if cur is not None:
                arrays.append((cur[0] + offset, cur[1] + offset, cur[2], strand))
            cur = [s, e, e - s]
        if cur is not None:
            arrays.append((cur[0] + offset, cur[1] + offset, cur[2], strand))
    return sorted(arrays)


def detect_telomeres_single(
    sequence: str,
    motif: str = DEFAULT_TELOMERE_MOTIF,
    window_size: int = 10000,
    min_repeats: int = 3,
    min_bp: int = 200,
) -> TelomereResult:
    """Detect telomeres at both ends of a single contig.

    Args:
        sequence: Full contig sequence
        motif: Telomere repeat motif (e.g., "TTTAGGG")
        window_size: Size of window at each end to search (bp)
        min_repeats: Minimum consecutive repeats in a run
        min_bp: Minimum total bp of runs at an end to call a telomere

    Returns:
        TelomereResult with detection status for both ends
    """
    if not sequence:
        return TelomereResult(
            has_5p_telomere=False,
            has_3p_telomere=False,
            telomere_5p_count=0,
            telomere_3p_count=0,
        )

    seq_len = len(sequence)
    window = min(window_size, seq_len // 2)  # Don't overlap windows

    # Extract 5' and 3' ends
    five_prime = sequence[:window]
    three_prime = sequence[-window:] if seq_len > window else sequence[window:]

    # A chromosome's right end carries the G-rich strand of the repeat
    # (TTTAGGG...3'), its left end the C-rich one (5'...CCCTAAA), so runs
    # pointing out of the contig are C-rich at the 5' end and G-rich at the
    # 3' end, whichever strand ``motif`` was given as.  Both strands count
    # towards the call; the orientation is recorded separately (an assembly
    # break inside an interstitial array in head-to-tail orientation leaves
    # one side ending in runs that point inward).
    g_rich = _g_rich_strand(motif)
    f5, c5f, r5, c5r = _stranded_telomere_runs(five_prime, g_rich, min_repeats)
    f3, c3f, r3, c3r = _stranded_telomere_runs(three_prime, g_rich, min_repeats)
    bp_5p, count_5p = f5 + r5, max(c5f, c5r)
    bp_3p, count_3p = f3 + r3, max(c3f, c3r)

    return TelomereResult(
        has_5p_telomere=bp_5p >= min_bp,
        has_3p_telomere=bp_3p >= min_bp,
        telomere_5p_count=count_5p,
        telomere_3p_count=count_3p,
        telomere_5p_bp=bp_5p,
        telomere_3p_bp=bp_3p,
        telomere_5p_outward=r5 >= min_bp and r5 > f5,
        telomere_3p_outward=f3 >= min_bp and f3 > r3,
    )


def detect_telomeres(
    query_fasta: Path,
    contig_names: Optional[set] = None,
    motif: str = DEFAULT_TELOMERE_MOTIF,
    window_size: int = 10000,
    min_repeats: int = 3,
    min_bp: int = 200,
) -> Dict[str, TelomereResult]:
    """Detect telomeres in all contigs from a FASTA file.

    Args:
        query_fasta: Path to query FASTA file
        contig_names: Optional set of contig names to analyze (None = all)
        motif: Telomere repeat motif
        window_size: Size of window at each end to search (bp)
        min_repeats: Minimum consecutive repeats in a run
        min_bp: Minimum total bp of runs at an end to call a telomere

    Returns:
        Dict mapping contig name -> TelomereResult
    """
    logger.info(
        f"Detecting telomeres (motif={motif}, window={window_size}bp, "
        f"min_repeats={min_repeats}, min_bp={min_bp})"
    )

    sequences = read_fasta_sequences(query_fasta)
    results: Dict[str, TelomereResult] = {}

    n_with_5p = 0
    n_with_3p = 0
    n_with_both = 0

    for contig_name, sequence in sequences.items():
        if contig_names is not None and contig_name not in contig_names:
            continue

        result = detect_telomeres_single(
            sequence=sequence,
            motif=motif,
            window_size=window_size,
            min_repeats=min_repeats,
            min_bp=min_bp,
        )
        results[contig_name] = result

        if result.has_5p_telomere:
            n_with_5p += 1
        if result.has_3p_telomere:
            n_with_3p += 1
        if result.has_5p_telomere and result.has_3p_telomere:
            n_with_both += 1

    n_total = len(results)
    if n_total > 0:
        logger.info(
            f"Telomere detection: {n_with_5p}/{n_total} with 5' telomere, "
            f"{n_with_3p}/{n_total} with 3' telomere, "
            f"{n_with_both}/{n_total} with both"
        )

    return results


def _fasta_ends(fasta_path: Path, window_size: int) -> Iterator[Tuple[str, str]]:
    """Yield (name, ends) per sequence, streaming: *ends* is the whole
    sequence when it is at most 2 * window_size long, else its first and last
    window_size bases joined, which detect_telomeres_single() reads the same
    way as the whole sequence."""
    name: Optional[str] = None
    head: List[str] = []
    head_len = 0
    # Sequence after the head, kept to at least its last window: lines are
    # collected and trimmed once they hold more than two windows.
    tail: List[str] = []
    tail_len = 0
    for_head = True

    def _ends() -> str:
        return "".join(head) + "".join(tail)[-window_size:]

    with open_maybe_gzip(fasta_path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    yield name, _ends()
                fields = line[1:].split()
                name = fields[0] if fields else ""
                head, head_len, tail, tail_len, for_head = [], 0, [], 0, True
                continue
            seq = line.strip()
            if not seq:
                continue
            if for_head:
                need = window_size - head_len
                head.append(seq[:need])
                head_len += min(len(seq), need)
                seq = seq[need:]
                if head_len < window_size:
                    continue
                for_head = False
            if seq:
                tail.append(seq)
                tail_len += len(seq)
            if tail_len > 2 * window_size:
                kept = "".join(tail)[-window_size:]
                tail, tail_len = [kept], len(kept)
    if name is not None:
        yield name, _ends()


def reference_telomeres(
    ref_fasta: Path,
    cache_tsv: Path,
    motif: str = DEFAULT_TELOMERE_MOTIF,
    window_size: int = 10000,
    min_repeats: int = 3,
    min_bp: int = 200,
) -> Dict[str, Tuple[bool, bool]]:
    """Telomere calls (5', 3') at the ends of every reference sequence.

    Same rules as the contig calls (detect_telomeres_single()), so the
    reference pills of the synteny plot can show them beside the contigs'.
    Results are cached in *cache_tsv* with a metadata JSON beside it and
    reused while the reference file, the parameters and the calling rules
    (TELOMERE_RULES_VERSION) are unchanged.
    """
    if window_size < 1:
        raise ValueError(f"telomere window must be at least 1 bp, got {window_size}")
    meta_path = Path(str(cache_tsv) + ".json")
    ref_resolved = Path(ref_fasta).resolve()
    try:
        st = ref_resolved.stat()
        ref_mtime, ref_size = st.st_mtime, st.st_size
    except OSError:
        ref_mtime, ref_size = 0, 0
    metadata = {
        "ref_path": str(ref_resolved),
        "ref_mtime": ref_mtime,
        "ref_size": ref_size,
        "motif": motif,
        "window_size": window_size,
        "min_repeats": min_repeats,
        "min_bp": min_bp,
        "rules_version": TELOMERE_RULES_VERSION,
    }
    if cache_tsv.exists() and meta_path.exists():
        try:
            cached = json.loads(meta_path.read_text())
        except (OSError, json.JSONDecodeError):
            cached = None
        n_cached = cached.pop("n_seqs", None) if isinstance(cached, dict) else None
        if cached == metadata:
            calls: Dict[str, Tuple[bool, bool]] = {}
            with cache_tsv.open() as fh:
                fh.readline()
                for line in fh:
                    parts = line.rstrip("\n").split("\t")
                    if len(parts) == 3:
                        calls[parts[0]] = (parts[1] == "yes", parts[2] == "yes")
            if len(calls) == n_cached:
                logger.info(f"Reusing cached reference telomere calls: {cache_tsv}")
                return calls
            logger.info(f"Reference telomere cache incomplete, recomputing: {cache_tsv}")

    calls = {}
    for name, ends in _fasta_ends(Path(ref_fasta), window_size):
        r = detect_telomeres_single(
            ends, motif=motif, window_size=window_size,
            min_repeats=min_repeats, min_bp=min_bp,
        )
        calls[name] = (r.has_5p_telomere, r.has_3p_telomere)
    n_both = sum(a and b for a, b in calls.values())
    logger.info(
        f"Reference telomeres: {n_both}/{len(calls)} sequences with both ends "
        f"(motif={motif})"
    )
    if calls and not any(a or b for a, b in calls.values()):
        logger.warning(
            f"No reference sequence end has {motif} telomere repeats; reference "
            "pills will be drawn without telomeres. If the reference species uses "
            "another repeat than --telomere-motif, its telomeres are not detected."
        )
    # Drop the old record first, so an interrupted write leaves no record
    # that would validate the new calls under the old settings
    meta_path.unlink(missing_ok=True)
    tmp = Path(str(cache_tsv) + ".tmp")
    with tmp.open("w") as out:
        out.write("seqid\thas_5p_telomere\thas_3p_telomere\n")
        for name, (t5, t3) in calls.items():
            out.write(f"{name}\t{'yes' if t5 else 'no'}\t{'yes' if t3 else 'no'}\n")
    tmp.replace(cache_tsv)
    meta_path.write_text(json.dumps({**metadata, "n_seqs": len(calls)}, indent=2))
    return calls
