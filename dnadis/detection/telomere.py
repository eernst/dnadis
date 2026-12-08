#!/usr/bin/env python3
"""
Telomere detection module for dnadis.

Detects telomeric repeats at contig ends to identify assembly-complete chromosomes.
Telomere presence indicates the contig has actual chromosome ends, which takes
precedence over reference coverage for chromosome-scale classification.

Telomere repeat unit:
- --telomere-motif, in any rotation or orientation
- otherwise found from the reference sequence ends by ``tidk ends`` (the most
  abundant repeat unit at the ends); TTTAGGG when tidk is not installed

Calls (``tidk ends`` when installed, else the built-in caller with the same
rules), per end:
- ``present``: an array of >= min_bp pointing out of the sequence (C-rich at
  the 5' end, G-rich at the 3' end) within max_offset bp of the end
- ``not_terminal``: an outward array beginning further than max_offset from
  the end
- ``wrong_strand``: the array points inward (an assembly break inside an
  interstitial array in head-to-tail orientation)
- ``absent``: no array
``present`` and ``not_terminal`` are telomeres: the sequence beyond a
not_terminal array is usually an assembly tail (kb-long homopolymer runs,
degenerate repeat variants, short unrelated sequence).  tidk tolerates
sequencing errors within runs; the built-in caller sums runs of min_repeats
exact copies.
"""
from __future__ import annotations

import csv
import functools
import json
import re
import shutil
import subprocess
from collections import Counter
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, Iterator, List, Optional, Tuple

from dnadis.models import TelomereResult
from dnadis.utils.logging_config import get_logger
from dnadis.utils.io_utils import open_maybe_gzip
from dnadis.utils.sequence_utils import reverse_complement

logger = get_logger("telomere")

# Default telomere motifs
DEFAULT_TELOMERE_MOTIF = "TTTAGGG"  # Plant telomere (forward strand)
# Version of the telomere calling rules, recorded with cached reference calls;
# bump it when detect_telomeres_single() or the tidk call changes what it calls.
TELOMERE_RULES_VERSION = 2
VERTEBRATE_TELOMERE_MOTIF = "TTAGGG"  # Vertebrate telomere
DEFAULT_MAX_OFFSET = 1000
# First tidk release with the `ends` subcommand
TIDK_MIN_VERSION = (0, 5, 0)
TELOMERE_STATUSES = ("present", "not_terminal", "wrong_strand", "absent")
# Statuses that are a telomere: an outward array at the end
TELOMERE_CALLS = ("present", "not_terminal")


@functools.lru_cache(maxsize=None)
def tidk_version() -> Optional[Tuple[int, int, int]]:
    """Version of the tidk on PATH, or None when it is missing or unreadable."""
    exe = shutil.which("tidk")
    if not exe:
        return None
    try:
        out = subprocess.run([exe, "--version"], capture_output=True, text=True, timeout=60)
    except (OSError, subprocess.TimeoutExpired):
        return None
    m = re.search(r"(\d+)\.(\d+)\.(\d+)", out.stdout)
    return (int(m.group(1)), int(m.group(2)), int(m.group(3))) if m else None


def resolve_telomere_caller(requested: str) -> str:
    """``tidk`` or ``builtin`` for --telomere-caller ``auto``/``tidk``/``builtin``.

    ``auto`` uses tidk when a version with ``tidk ends`` is installed;
    ``tidk`` raises RuntimeError when it is not.
    """
    if requested == "builtin":
        return "builtin"
    version = tidk_version()
    if version is not None and version >= TIDK_MIN_VERSION:
        return "tidk"
    need = ".".join(map(str, TIDK_MIN_VERSION))
    found = "not found" if version is None else "version " + ".".join(map(str, version))
    if requested == "tidk":
        raise RuntimeError(
            f"--telomere-caller tidk needs tidk >= {need} ({found}); "
            "install it with: conda install -c bioconda tidk")
    logger.warning(
        f"tidk >= {need} {found}: telomeres are called by the built-in caller, "
        "and the repeat unit is not found from the reference ends "
        "(conda install -c bioconda tidk)")
    return "builtin"


def canonical_motif(unit: str) -> str:
    """A telomere repeat unit as its G-rich strand, rotated to end in its
    longest run of G (TTTAGGG for AAACCCT, CCCTAAA or GGGTTTA).

    The orientation of arrays is read from the G-rich strand, so callers can
    take a unit in any rotation or orientation.
    """
    if not re.fullmatch(r"[ACGTacgt]+", unit.strip()):
        raise ValueError(f"telomere repeat unit must be A/C/G/T only, got {unit!r}")
    unit = _g_rich_strand(unit.strip())
    rotations = {unit[i:] + unit[:i] for i in range(len(unit))}
    return max(sorted(rotations), key=lambda r: len(r) - len(r.rstrip("G")))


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
    array.  Strand ``+`` (the G-rich strand, given either strand of the
    motif) means the chromosome end lies to the right of the array, ``-``
    (the C-rich strand) to the left.
    Coordinates are 0-based, half-open, shifted by *offset*.
    """
    if not sequence or not motif:
        return []
    sequence = sequence.upper()
    motif = canonical_motif(motif)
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


def _runs(sequence: str, motif: str, min_repeats: int) -> List[Tuple[int, int]]:
    """(start, end) of runs of >= min_repeats exact copies of *motif*."""
    return [m.span() for m in
            re.finditer(f"(?:{re.escape(motif)}){{{min_repeats},}}", sequence)]


def _end_status(
    window: str,
    outward: str,
    inward: str,
    at_start: bool,
    min_repeats: int,
    min_bp: int,
    max_offset: int,
) -> Tuple[str, int, int]:
    """(status, run bp, longest run in repeats) at one end of a sequence.

    *window* is the end's sequence, *outward* the strand of the motif that
    points out of the sequence at that end.
    """
    out_runs = _runs(window, outward, min_repeats)
    in_runs = _runs(window, inward, min_repeats)
    out_bp = sum(e - s for s, e in out_runs)
    in_bp = sum(e - s for s, e in in_runs)
    longest = max((e - s for s, e in out_runs + in_runs), default=0) // len(outward)
    if out_bp >= min_bp and out_bp > in_bp:
        offset = (min(s for s, _ in out_runs) if at_start
                  else len(window) - max(e for _, e in out_runs))
        status = "present" if offset <= max_offset else "not_terminal"
    elif in_bp >= min_bp:
        status = "wrong_strand"
    else:
        status = "absent"
    return status, out_bp + in_bp, longest


def detect_telomeres_single(
    sequence: str,
    motif: str = DEFAULT_TELOMERE_MOTIF,
    window_size: int = 10000,
    min_repeats: int = 3,
    min_bp: int = 200,
    max_offset: int = DEFAULT_MAX_OFFSET,
) -> TelomereResult:
    """Detect telomeres at both ends of a single contig (built-in caller).

    A chromosome's right end carries the G-rich strand of the repeat
    (TTTAGGG...3'), its left end the C-rich one (5'...CCCTAAA), so an array
    pointing out of the contig is C-rich at the 5' end and G-rich at the 3'
    end, whichever strand ``motif`` was given as.  An end has a telomere
    when runs of ``min_repeats`` exact copies on the outward strand total
    ``min_bp`` and outweigh those on the inward strand: ``present`` when the
    outermost run lies within ``max_offset`` of the end, else
    ``not_terminal``; see the module docstring for the other statuses.

    Args:
        sequence: Full contig sequence
        motif: Telomere repeat motif, either strand (e.g., "TTTAGGG")
        window_size: Size of window at each end to search (bp)
        min_repeats: Minimum consecutive repeats in a run
        min_bp: Minimum total bp of runs at an end to call a telomere
        max_offset: Largest distance of the array from the end (bp)

    Returns:
        TelomereResult with detection status for both ends
    """
    if not sequence:
        return TelomereResult(
            has_5p_telomere=False,
            has_3p_telomere=False,
            telomere_5p_count=0,
            telomere_3p_count=0,
            telomere_5p_status="absent",
            telomere_3p_status="absent",
        )

    sequence = sequence.upper()
    seq_len = len(sequence)
    window = min(window_size, seq_len // 2)  # Don't overlap windows
    five_prime = sequence[:window]
    three_prime = sequence[-window:] if seq_len > window else sequence[window:]

    g_rich = canonical_motif(motif)
    c_rich = reverse_complement(g_rich)
    st5, bp5, n5 = _end_status(five_prime, c_rich, g_rich, True,
                               min_repeats, min_bp, max_offset)
    st3, bp3, n3 = _end_status(three_prime, g_rich, c_rich, False,
                               min_repeats, min_bp, max_offset)
    return TelomereResult(
        has_5p_telomere=st5 in TELOMERE_CALLS,
        has_3p_telomere=st3 in TELOMERE_CALLS,
        telomere_5p_count=n5,
        telomere_3p_count=n3,
        telomere_5p_bp=bp5,
        telomere_3p_bp=bp3,
        telomere_5p_outward=st5 in TELOMERE_CALLS,
        telomere_3p_outward=st3 in TELOMERE_CALLS,
        telomere_5p_status=st5,
        telomere_3p_status=st3,
    )


@dataclass
class TidkEnds:
    """Parsed ``tidk ends`` output: the repeat unit and per-end calls."""
    unit: Optional[str]
    # sequence id -> (start call, end call); a call is (status, array bp)
    calls: Dict[str, Tuple[Tuple[str, int], Tuple[str, int]]] = field(default_factory=dict)


def run_tidk_ends(
    fasta: Path,
    out_dir: Path,
    prefix: str,
    motif: Optional[str],
    window_size: int,
    min_bp: int,
    max_offset: int,
) -> TidkEnds:
    """Run ``tidk ends`` on *fasta*; without *motif*, tidk finds the unit
    from the sequence ends.  Writes ``<prefix>.ends.{tsv,bed,json}`` to
    *out_dir*."""
    out_dir.mkdir(parents=True, exist_ok=True)
    cmd = ["tidk", "ends", "-w", str(window_size), "--min-length", str(min_bp),
           "--max-offset", str(max_offset), "-o", prefix, "-d", str(out_dir)]
    if motif:
        cmd += ["-s", motif]
    cmd.append(str(fasta))
    proc = subprocess.run(cmd, capture_output=True, text=True)
    if proc.returncode != 0:
        raise RuntimeError(
            f"tidk ends failed (exit {proc.returncode}): {proc.stderr.strip()[-2000:]}")
    meta = json.loads((out_dir / f"{prefix}.ends.json").read_text())
    unit = meta.get("unit") or None
    result = TidkEnds(unit=unit)
    rows: Dict[str, Dict[str, Tuple[str, int]]] = {}
    with (out_dir / f"{prefix}.ends.tsv").open() as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            length = row.get("telomere_length", "NA")
            bp = int(length) if length not in ("", "NA") else 0
            rows.setdefault(row["id"], {})[row["side"]] = (row["status"], bp)
    for name, sides in rows.items():
        result.calls[name] = (sides.get("start", ("absent", 0)),
                              sides.get("end", ("absent", 0)))
    return result


def _tidk_result(calls: Tuple[Tuple[str, int], Tuple[str, int]],
                 unit_len: int) -> TelomereResult:
    (st5, bp5), (st3, bp3) = calls
    return TelomereResult(
        has_5p_telomere=st5 in TELOMERE_CALLS,
        has_3p_telomere=st3 in TELOMERE_CALLS,
        telomere_5p_count=bp5 // unit_len,
        telomere_3p_count=bp3 // unit_len,
        telomere_5p_bp=bp5,
        telomere_3p_bp=bp3,
        telomere_5p_outward=st5 in TELOMERE_CALLS,
        telomere_3p_outward=st3 in TELOMERE_CALLS,
        telomere_5p_status=st5,
        telomere_3p_status=st3,
    )


def detect_telomeres(
    query_fasta: Path,
    contig_names: Optional[set] = None,
    motif: str = DEFAULT_TELOMERE_MOTIF,
    window_size: int = 10000,
    min_repeats: int = 3,
    min_bp: int = 200,
    max_offset: int = DEFAULT_MAX_OFFSET,
    caller: str = "builtin",
    work_dir: Optional[Path] = None,
) -> Dict[str, TelomereResult]:
    """Detect telomeres in all contigs from a FASTA file.

    Args:
        query_fasta: Path to query FASTA file
        contig_names: Optional set of contig names to analyze (None = all)
        motif: Telomere repeat motif, any rotation or orientation
        window_size: Size of window at each end to search (bp)
        min_repeats: Minimum consecutive repeats in a run (built-in caller)
        min_bp: Minimum bp of an array at an end to call a telomere
        max_offset: Largest distance of the array from the end (bp)
        caller: ``tidk`` (``tidk ends``) or ``builtin``
        work_dir: Folder for the tidk output (``telomeres.ends.*``)

    Returns:
        Dict mapping contig name -> TelomereResult
    """
    logger.info(
        f"Detecting telomeres ({caller}; motif={motif}, window={window_size}bp, "
        f"min_bp={min_bp}, max_offset={max_offset}bp)"
    )
    results: Dict[str, TelomereResult] = {}
    if caller == "tidk":
        if work_dir is None:
            raise ValueError("the tidk caller needs a work_dir")
        ends = run_tidk_ends(query_fasta, work_dir, "telomeres", motif,
                             window_size, min_bp, max_offset)
        names = contig_names if contig_names is not None else set(ends.calls)
        absent = (("absent", 0), ("absent", 0))
        for name in names:
            results[name] = _tidk_result(ends.calls.get(name, absent), len(motif))
    else:
        for name, ends in _fasta_ends(query_fasta, window_size):
            if contig_names is not None and name not in contig_names:
                continue
            results[name] = detect_telomeres_single(
                ends, motif=motif, window_size=window_size,
                min_repeats=min_repeats, min_bp=min_bp, max_offset=max_offset,
            )

    n_total = len(results)
    if n_total > 0:
        n_with_5p = sum(r.has_5p_telomere for r in results.values())
        n_with_3p = sum(r.has_3p_telomere for r in results.values())
        n_with_both = sum(r.has_5p_telomere and r.has_3p_telomere
                          for r in results.values())
        inward = Counter(st for r in results.values()
                         for st in (r.telomere_5p_status, r.telomere_3p_status)
                         if st in ("wrong_strand", "not_terminal"))
        logger.info(
            f"Telomere detection: {n_with_5p}/{n_total} with 5' telomere, "
            f"{n_with_3p}/{n_total} with 3' telomere, "
            f"{n_with_both}/{n_total} with both"
            + (f"; {inward['not_terminal']} telomere(s) > {max_offset} bp from "
               f"the end, {inward['wrong_strand']} array(s) pointing inward "
               "(not telomeres)" if inward else "")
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


def _reference_calls_tidk(
    ref_fasta: Path, out_dir: Path, motif: Optional[str],
    window_size: int, min_bp: int, max_offset: int,
) -> Tuple[Optional[str], Dict[str, Tuple[bool, bool]]]:
    ends = run_tidk_ends(ref_fasta, out_dir, "reference", motif,
                         window_size, min_bp, max_offset)
    calls = {name: (c5[0] in TELOMERE_CALLS, c3[0] in TELOMERE_CALLS)
             for name, (c5, c3) in ends.calls.items()}
    return ends.unit, calls


def reference_telomeres(
    ref_fasta: Path,
    cache_tsv: Path,
    motif: Optional[str] = DEFAULT_TELOMERE_MOTIF,
    window_size: int = 10000,
    min_repeats: int = 3,
    min_bp: int = 200,
    max_offset: int = DEFAULT_MAX_OFFSET,
    caller: str = "builtin",
) -> Tuple[str, Dict[str, Tuple[bool, bool]]]:
    """Telomere repeat unit and calls (5', 3') at the ends of every reference
    sequence.

    Without *motif*, ``tidk ends`` finds the unit from the reference
    sequence ends (TTTAGGG with the built-in caller); the unit is returned
    as :func:`canonical_motif` and used for the assemblies too.  Calls use
    the same rules as the contig calls, so the reference pills of the
    synteny plot can show them beside the contigs'.  Results are cached in
    *cache_tsv* with a metadata JSON beside it and reused while the
    reference file, the parameters and the calling rules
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
    version = tidk_version() if caller == "tidk" else None
    metadata = {
        "ref_path": str(ref_resolved),
        "ref_mtime": ref_mtime,
        "ref_size": ref_size,
        "motif": motif or "auto",
        "caller": caller,
        "tidk_version": ".".join(map(str, version)) if version else None,
        "window_size": window_size,
        "min_repeats": min_repeats,
        "min_bp": min_bp,
        "max_offset": max_offset,
        "rules_version": TELOMERE_RULES_VERSION,
    }
    if cache_tsv.exists() and meta_path.exists():
        try:
            cached = json.loads(meta_path.read_text())
        except (OSError, json.JSONDecodeError):
            cached = None
        if isinstance(cached, dict):
            n_cached = cached.pop("n_seqs", None)
            unit_cached = cached.pop("unit", None)
        if isinstance(cached, dict) and cached == metadata and unit_cached:
            calls: Dict[str, Tuple[bool, bool]] = {}
            with cache_tsv.open() as fh:
                fh.readline()
                for line in fh:
                    parts = line.rstrip("\n").split("\t")
                    if len(parts) == 3:
                        calls[parts[0]] = (parts[1] == "yes", parts[2] == "yes")
            if len(calls) == n_cached:
                logger.info(f"Reusing cached reference telomere calls "
                            f"({unit_cached}): {cache_tsv}")
                return unit_cached, calls
            logger.info(f"Reference telomere cache incomplete, recomputing: {cache_tsv}")

    if caller == "tidk":
        out_dir = cache_tsv.parent / "tidk"
        found, calls = _reference_calls_tidk(
            ref_fasta, out_dir, motif, window_size, min_bp, max_offset)
        if motif:
            unit = canonical_motif(motif)
        elif found:
            unit = canonical_motif(found)
        else:
            unit = DEFAULT_TELOMERE_MOTIF
            logger.warning(
                f"tidk found no repeat unit at the reference sequence ends; using "
                f"{unit}. Pass --telomere-motif if the species has another repeat.")
            _, calls = _reference_calls_tidk(
                ref_fasta, out_dir, unit, window_size, min_bp, max_offset)
    else:
        unit = canonical_motif(motif) if motif else DEFAULT_TELOMERE_MOTIF
        calls = {}
        for name, ends in _fasta_ends(Path(ref_fasta), window_size):
            r = detect_telomeres_single(
                ends, motif=unit, window_size=window_size, min_repeats=min_repeats,
                min_bp=min_bp, max_offset=max_offset,
            )
            calls[name] = (r.has_5p_telomere, r.has_3p_telomere)

    from dnadis.utils.reference_utils import is_nuclear_chromosome
    nuclear = [c for name, c in calls.items() if is_nuclear_chromosome(name)] \
        or list(calls.values())
    n_ends = sum(a + b for a, b in nuclear)
    n_both = sum(a and b for a, b in calls.values())
    source = ("--telomere-motif" if motif else
              "found from the reference sequence ends by tidk" if caller == "tidk"
              else "default")
    logger.info(
        f"Telomere repeat {unit} ({source}); reference: {n_both}/{len(calls)} "
        f"sequences with telomeres at both ends")
    if calls and n_ends == 0:
        logger.warning(
            f"No reference sequence end has {unit} telomere repeats; reference "
            "pills will be drawn without telomeres. If the reference species uses "
            "another repeat than --telomere-motif, its telomeres are not detected.")
    elif not motif and caller == "tidk" and nuclear and n_ends < len(nuclear):
        logger.warning(
            f"The repeat {unit} found from the reference ends is at only "
            f"{n_ends} of {2 * len(nuclear)} chromosome ends; it may be another "
            "end-enriched repeat. Pass --telomere-motif if the species' "
            "telomere repeat is known.")
    # Drop the old record first, so an interrupted write leaves no record
    # that would validate the new calls under the old settings
    meta_path.unlink(missing_ok=True)
    tmp = Path(str(cache_tsv) + ".tmp")
    with tmp.open("w") as out:
        out.write("seqid\thas_5p_telomere\thas_3p_telomere\n")
        for name, (t5, t3) in calls.items():
            out.write(f"{name}\t{'yes' if t5 else 'no'}\t{'yes' if t3 else 'no'}\n")
    tmp.replace(cache_tsv)
    meta_path.write_text(json.dumps(
        {**metadata, "unit": unit, "n_seqs": len(calls)}, indent=2))
    return unit, calls


def recorded_motif(results_dir: Path) -> Optional[str]:
    """The telomere repeat unit a dnadis run used, from its reference
    telomere record (``reference/reference.ref_telomeres.tsv.json``)."""
    path = Path(results_dir) / "reference" / "reference.ref_telomeres.tsv.json"
    try:
        return json.loads(path.read_text()).get("unit") or None
    except (OSError, json.JSONDecodeError, AttributeError):
        return None
