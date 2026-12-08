#!/usr/bin/env python3
"""
Telomere detection module for dnadis.

Detects telomeric repeats at contig ends to identify assembly-complete chromosomes.
Telomere presence indicates the contig has actual chromosome ends, which takes
precedence over reference coverage for chromosome-scale classification.

Telomere repeat unit:
- --telomere-motif, in any rotation or orientation
- otherwise found from the reference sequence ends by ``tidk ends`` (the most
  abundant repeat unit at the ends); when that unit is at fewer than half of
  the nuclear chromosome ends, TTTAGGG and TTAGGG are tried too and the unit
  at the most ends is kept.  Each assembly's own unit is found the same way,
  and used for that assembly when it gives more telomeres than the
  reference's.  TTTAGGG when tidk is not installed or fails.

Calls (``tidk ends`` when installed, else the built-in caller with the same
rules), per end:
- ``present``: an array of >= min_bp pointing out of the sequence (C-rich at
  the 5' end, G-rich at the 3' end) within max_offset bp of the end
- ``not_terminal``: an outward array beginning further than max_offset from
  the end
- ``wrong_strand``: the array points inward (an assembly break inside an
  interstitial array in head-to-tail orientation) and begins within
  max_offset of the end
- ``fold_back``: an inward array at the end lies right behind an outward
  array, the two pointing at each other: the assembly folded back on itself
  at the chromosome end and continued along the other strand of its
  telomere (the end is the fold).  Searched for at ``wrong_strand`` and
  ``absent`` ends, over arrays of runs of exact copies up to FOLD_SEARCH_BP
  from the end; the inward array must begin within the end window.  A
  contig broken inside the second array of an end-to-end fusion's
  interstitial telomeres looks the same.
- ``absent``: no array
``present``, ``not_terminal`` and ``fold_back`` are telomeres: the sequence
beyond a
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
TELOMERE_RULES_VERSION = 3
VERTEBRATE_TELOMERE_MOTIF = "TTAGGG"  # Vertebrate telomere
DEFAULT_MAX_OFFSET = 1000
# First tidk release with the `ends` subcommand
TIDK_MIN_VERSION = (0, 5, 0)
TELOMERE_STATUSES = ("present", "not_terminal", "fold_back", "wrong_strand", "absent")
# Statuses that are a telomere: an outward array at the end
TELOMERE_CALLS = ("present", "not_terminal", "fold_back")
# Fold-backs: sequence searched from the end, and the largest distance
# between the two arms (exact-copy runs are broken by variant repeats and
# sequencing errors, which tidk's error-tolerant arrays bridge).  Arms of
# 5-35 kb occur.
FOLD_SEARCH_BP = 100_000
FOLD_MAX_GAP = 2000
# Calls searched for a fold-back (an inward arm beginning past max_offset
# is absent)
_FOLD_CANDIDATES = ("wrong_strand", "absent")
# Units tried when the unit found from the reference ends is at few of them
COMMON_TELOMERE_MOTIFS = (DEFAULT_TELOMERE_MOTIF, VERTEBRATE_TELOMERE_MOTIF)
CALLERS = ("auto", "tidk", "builtin")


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
    if requested not in CALLERS:
        raise ValueError(f"telomere caller must be one of {', '.join(CALLERS)}, "
                         f"got {requested!r}")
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


def _canonical_or_none(unit: Optional[str]) -> Optional[str]:
    """:func:`canonical_motif` of a unit tidk found, or None when there is
    none or it holds other characters than A/C/G/T."""
    if not unit:
        return None
    try:
        return canonical_motif(unit)
    except ValueError:
        logger.warning(f"tidk reported the repeat unit {unit!r}, which is not "
                       "A/C/G/T only; it is not used")
        return None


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


def fold_back(
    end_seq: str,
    at_start: bool,
    motif: str,
    min_bp: int,
    max_start: int,
    min_repeats: int = 3,
) -> Optional[Tuple[int, int]]:
    """(fold position from the end, outward array bp) when the end of a
    sequence folds back at a telomere, else None.

    *end_seq* is the sequence's first (*at_start*) or last bases.  Arrays of
    >= *min_bp* (runs of *min_repeats* exact copies joined across
    FOLD_MAX_GAP) are taken in order from the end: the first must point
    into the sequence and begin within *max_start* of the end, the next
    must point out of it, begin within FOLD_MAX_GAP of the first and hold
    >= *min_bp*.
    """
    arrays = [a for a in telomere_arrays(end_seq, motif, min_repeats,
                                         max_gap=FOLD_MAX_GAP)
              if a[2] >= min_bp]
    n = len(end_seq)
    # (outer edge, inner edge, bp, points outward) as distances from the end
    if at_start:
        arms = sorted((s, e, bp, strand == "-") for s, e, bp, strand in arrays)
    else:
        arms = sorted((n - e, n - s, bp, strand == "+") for s, e, bp, strand in arrays)
    if len(arms) < 2 or arms[0][3] or not arms[1][3] or arms[0][0] > max_start:
        return None
    inward, outward = arms[0], arms[1]
    if outward[0] - inward[1] > FOLD_MAX_GAP:
        return None
    return outward[0], outward[2]


def _fold_backs(
    fasta: Path,
    ends: Dict[str, Tuple[bool, bool]],
    motif: str,
    min_bp: int,
    max_start: int,
) -> Dict[Tuple[str, int], Tuple[int, int]]:
    """Fold-backs (:func:`fold_back`) at the ends asked for: *ends* maps a
    sequence to whether its (5', 3') ends are to be searched.  Returns
    {(name, 0 for 5' / 1 for 3'): (fold position, outward bp)}."""
    found: Dict[Tuple[str, int], Tuple[int, int]] = {}
    if not any(a or b for a, b in ends.values()):
        return found
    for name, seq in _fasta_ends(fasta, FOLD_SEARCH_BP, names=set(ends)):
        want = ends[name]
        # Each end searches at most half of a short sequence
        w = min(FOLD_SEARCH_BP, len(seq) // 2)
        for side, (wanted, end_seq) in enumerate(
                ((want[0], seq[:w]), (want[1], seq[len(seq) - w:]))):
            if wanted:
                hit = fold_back(end_seq.upper(), side == 0, motif, min_bp, max_start)
                if hit:
                    found[(name, side)] = hit
    return found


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

    def offset(runs):
        return (min(s for s, _ in runs) if at_start
                else len(window) - max(e for _, e in runs))

    if out_bp >= min_bp and out_bp > in_bp:
        status = "present" if offset(out_runs) <= max_offset else "not_terminal"
    elif in_bp >= min_bp and offset(in_runs) <= max_offset:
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
    three_prime = sequence[seq_len - window:]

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
    try:
        proc = subprocess.run(cmd, capture_output=True, text=True)
    except OSError as e:
        raise RuntimeError(f"tidk ends could not be run: {e}") from e
    if proc.returncode != 0:
        raise RuntimeError(
            f"tidk ends failed (exit {proc.returncode}): {proc.stderr.strip()[-2000:]}")
    rows: Dict[str, Dict[str, Tuple[str, int]]] = {}
    try:
        meta = json.loads((out_dir / f"{prefix}.ends.json").read_text())
        unit = meta.get("unit") or None
        with (out_dir / f"{prefix}.ends.tsv").open() as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                length = row.get("telomere_length", "NA")
                bp = int(length) if length not in ("", "NA") else 0
                status = row["status"]
                if status not in TELOMERE_STATUSES:
                    raise ValueError(f"unknown status {status!r}")
                rows.setdefault(row["id"], {})[row["side"]] = (status, bp)
    except (OSError, ValueError, KeyError, AttributeError, TypeError, csv.Error) as e:
        raise RuntimeError(f"tidk ends output in {out_dir} could not be read: {e}") from e
    result = TidkEnds(unit=unit if isinstance(unit, str) else None)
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


def _set_fold_back(r: TelomereResult, side: int, bp: int, unit_len: int) -> None:
    """Make one end of *r* (0 = 5', 1 = 3') a fold-back telomere of *bp*."""
    end = "5p" if side == 0 else "3p"
    setattr(r, f"has_{end}_telomere", True)
    setattr(r, f"telomere_{end}_outward", True)
    setattr(r, f"telomere_{end}_status", "fold_back")
    setattr(r, f"telomere_{end}_bp", bp)
    setattr(r, f"telomere_{end}_count", bp // unit_len)


def _n_telomere_ends(ends: TidkEnds, names: Optional[set]) -> int:
    """Ends called as telomeres, over *names* (None = all)."""
    return sum(c[0] in TELOMERE_CALLS
               for name, sides in ends.calls.items()
               if names is None or name in names
               for c in sides)


def _tidk_calls(
    query_fasta: Path,
    contig_names: Optional[set],
    motif: str,
    window_size: int,
    min_bp: int,
    max_offset: int,
    work_dir: Path,
    discover: bool,
) -> Tuple[str, TidkEnds]:
    """(unit, calls) from ``tidk ends``: with *motif*, or with the
    assembly's own unit when *discover* and it gives more telomeres.
    Writes the calls used to ``<work_dir>/telomeres.ends.*``."""
    unit = canonical_motif(motif)
    ends = run_tidk_ends(query_fasta, work_dir, "telomeres", unit,
                         window_size, min_bp, max_offset)
    if not discover:
        return unit, ends
    own = run_tidk_ends(query_fasta, work_dir, "telomeres.discovery", None,
                        window_size, min_bp, max_offset)
    own_unit = _canonical_or_none(own.unit)
    if not own_unit or own_unit == unit:
        return unit, ends
    n_ref = _n_telomere_ends(ends, contig_names)
    n_own = _n_telomere_ends(own, contig_names)
    if n_own <= n_ref:
        logger.info(f"The assembly's most abundant end repeat {own_unit} gives "
                    f"{n_own} telomere end(s), {unit} {n_ref}; keeping {unit}")
        return unit, ends
    logger.warning(
        f"The assembly's own end repeat {own_unit} gives {n_own} telomere "
        f"end(s), the reference's {unit} {n_ref}; using {own_unit} for this "
        "assembly. Pass --telomere-motif to use one repeat for all.")
    for ext in ("tsv", "bed", "json"):
        src = work_dir / f"telomeres.discovery.ends.{ext}"
        if src.exists():
            shutil.copyfile(src, work_dir / f"telomeres.ends.{ext}")
    return own_unit, own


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
    discover: bool = False,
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
        caller: ``tidk`` (``tidk ends``) or ``builtin``; when tidk fails,
            the built-in caller is used
        work_dir: Folder for the tidk output (``telomeres.ends.*``)
        discover: With tidk, also find the assembly's own repeat unit from
            its sequence ends, and use it when it gives more telomere ends
            (among *contig_names*) than *motif*

    Returns:
        Dict mapping contig name -> TelomereResult
    """
    motif = canonical_motif(motif)
    results: Dict[str, TelomereResult] = {}
    if caller == "tidk":
        if work_dir is None:
            raise ValueError("the tidk caller needs a work_dir")
        try:
            unit, ends = _tidk_calls(query_fasta, contig_names, motif, window_size,
                                     min_bp, max_offset, work_dir, discover)
        except RuntimeError as e:
            logger.warning(f"{e}; calling telomeres with the built-in caller")
            caller = "builtin"
        else:
            names = contig_names if contig_names is not None else set(ends.calls)
            absent = (("absent", 0), ("absent", 0))
            for name in names:
                results[name] = _tidk_result(ends.calls.get(name, absent), len(unit))
    if caller != "tidk":
        unit = motif
        for name, seq_ends in _fasta_ends(query_fasta, window_size):
            if contig_names is not None and name not in contig_names:
                continue
            results[name] = detect_telomeres_single(
                seq_ends, motif=unit, window_size=window_size,
                min_repeats=min_repeats, min_bp=min_bp, max_offset=max_offset,
            )
    folds = _fold_backs(
        query_fasta,
        {name: (r.telomere_5p_status in _FOLD_CANDIDATES,
                r.telomere_3p_status in _FOLD_CANDIDATES)
         for name, r in results.items()},
        unit, min_bp, window_size)
    for (name, side), (_, bp) in folds.items():
        _set_fold_back(results[name], side, bp, len(unit))
    logger.info(
        f"Detected telomeres ({caller}; repeat {unit}, window={window_size}bp, "
        f"min_bp={min_bp}, max_offset={max_offset}bp)"
    )

    n_total = len(results)
    if n_total > 0:
        n_with_5p = sum(r.has_5p_telomere for r in results.values())
        n_with_3p = sum(r.has_3p_telomere for r in results.values())
        n_with_both = sum(r.has_5p_telomere and r.has_3p_telomere
                          for r in results.values())
        inward = Counter(st for r in results.values()
                         for st in (r.telomere_5p_status, r.telomere_3p_status)
                         if st in ("wrong_strand", "not_terminal", "fold_back"))
        logger.info(
            f"Telomere detection: {n_with_5p}/{n_total} with 5' telomere, "
            f"{n_with_3p}/{n_total} with 3' telomere, "
            f"{n_with_both}/{n_total} with both"
            + (f"; {inward['not_terminal']} telomere(s) > {max_offset} bp from "
               f"the end, {inward['fold_back']} folded back, "
               f"{inward['wrong_strand']} array(s) pointing inward "
               "(not telomeres)" if inward else "")
        )
        for (name, side), (pos, _) in sorted(folds.items()):
            logger.info(f"Telomere fold-back at the {'5' if side == 0 else '3'}' "
                        f"end of {name}: the sequence folds back {pos:,} bp "
                        "from the end")

    return results


def _fasta_ends(fasta_path: Path, window_size: int,
                names: Optional[set] = None) -> Iterator[Tuple[str, str]]:
    """Yield (name, ends) per sequence (of *names*, None = all), streaming:
    *ends* is the whole sequence when it is at most 2 * window_size long,
    else its first and last window_size bases joined, which
    detect_telomeres_single() reads the same way as the whole sequence."""
    name: Optional[str] = None
    head: List[str] = []
    head_len = 0
    # Sequence after the head, kept to at least its last window: lines are
    # collected and trimmed once they hold more than two windows.
    tail: List[str] = []
    tail_len = 0
    for_head = True
    wanted = True

    def _ends() -> str:
        return "".join(head) + "".join(tail)[-window_size:]

    with open_maybe_gzip(fasta_path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None and wanted:
                    yield name, _ends()
                fields = line[1:].split()
                name = fields[0] if fields else ""
                wanted = names is None or name in names
                head, head_len, tail, tail_len, for_head = [], 0, [], 0, True
                continue
            if not wanted:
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
    if name is not None and wanted:
        yield name, _ends()


def _reference_calls_tidk(
    ref_fasta: Path, out_dir: Path, motif: Optional[str],
    window_size: int, min_bp: int, max_offset: int, prefix: str = "reference",
) -> Tuple[Optional[str], Dict[str, Tuple[bool, bool]]]:
    ends = run_tidk_ends(ref_fasta, out_dir, prefix, motif,
                         window_size, min_bp, max_offset)
    calls = {name: (c5[0] in TELOMERE_CALLS, c3[0] in TELOMERE_CALLS)
             for name, (c5, c3) in ends.calls.items()}
    unit = canonical_motif(motif) if motif else _canonical_or_none(ends.unit)
    if unit:
        folds = _fold_backs(
            ref_fasta,
            {name: (c5[0] in _FOLD_CANDIDATES, c3[0] in _FOLD_CANDIDATES)
             for name, (c5, c3) in ends.calls.items()},
            unit, min_bp, window_size)
        for name, side in folds:
            five, three = calls[name]
            calls[name] = (True, three) if side == 0 else (five, True)
    return ends.unit, calls


def _nuclear_calls(calls: Dict[str, Tuple[bool, bool]]) -> List[Tuple[bool, bool]]:
    """Calls of nuclear chromosomes (all sequences when none is nuclear)."""
    from dnadis.utils.reference_utils import is_nuclear_chromosome
    return ([c for name, c in calls.items() if is_nuclear_chromosome(name)]
            or list(calls.values()))


def _n_ends(calls: Dict[str, Tuple[bool, bool]]) -> int:
    """Nuclear chromosome ends with a telomere."""
    return sum(a + b for a, b in _nuclear_calls(calls))


def _reference_unit_tidk(
    ref_fasta: Path, out_dir: Path, motif: Optional[str],
    window_size: int, min_bp: int, max_offset: int,
) -> Tuple[str, Dict[str, Tuple[bool, bool]], str]:
    """(unit, calls, source) for the reference from ``tidk ends``.

    Without *motif*, the unit tidk finds at the reference ends is kept when
    it is at half of the nuclear chromosome ends or more; otherwise (or
    when tidk finds none) the common units are tried too and the one at the
    most ends is used.
    """
    if motif:
        unit = canonical_motif(motif)
        _, calls = _reference_calls_tidk(ref_fasta, out_dir, unit,
                                         window_size, min_bp, max_offset)
        return unit, calls, "--telomere-motif"
    found, calls = _reference_calls_tidk(ref_fasta, out_dir, None,
                                         window_size, min_bp, max_offset)
    unit = _canonical_or_none(found)
    n_possible = 2 * len(_nuclear_calls(calls))
    if unit and 2 * _n_ends(calls) >= n_possible:
        return unit, calls, "found from the reference sequence ends by tidk"
    tried = {unit: calls} if unit else {}
    for cand in COMMON_TELOMERE_MOTIFS:
        if cand not in tried:
            _, tried[cand] = _reference_calls_tidk(
                ref_fasta, out_dir, cand, window_size, min_bp, max_offset,
                prefix=f"reference.{cand}")
    # Ties keep the found unit, then the order of COMMON_TELOMERE_MOTIFS
    best = max(tried, key=lambda u: _n_ends(tried[u]))
    counts = ", ".join(f"{u} {_n_ends(c)}" for u, c in tried.items())
    if unit:
        logger.warning(
            f"The repeat {unit} found from the reference ends is at "
            f"{_n_ends(calls)} of {n_possible} chromosome ends; telomere ends "
            f"by repeat: {counts}; using {best}. Pass --telomere-motif if the "
            "species' telomere repeat is known.")
    else:
        logger.warning(
            f"tidk found no repeat unit at the reference sequence ends; telomere "
            f"ends by repeat: {counts}; using {best}. Pass --telomere-motif if "
            "the species has another repeat.")
    source = ("found from the reference sequence ends by tidk" if best == unit
              else "the common repeat at the most reference ends")
    return best, tried[best], source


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
        try:
            unit, calls, source = _reference_unit_tidk(
                ref_fasta, cache_tsv.parent / "tidk", motif,
                window_size, min_bp, max_offset)
        except RuntimeError as e:
            logger.warning(f"{e}; calling reference telomeres with the built-in caller")
            # Recorded as built-in calls, so the next run tries tidk again
            caller = "builtin"
            metadata.update(caller="builtin", tidk_version=None)
    if caller != "tidk":
        unit = canonical_motif(motif) if motif else DEFAULT_TELOMERE_MOTIF
        source = "--telomere-motif" if motif else "default"
        calls = {}
        inward = {}
        for name, ends in _fasta_ends(Path(ref_fasta), window_size):
            r = detect_telomeres_single(
                ends, motif=unit, window_size=window_size, min_repeats=min_repeats,
                min_bp=min_bp, max_offset=max_offset,
            )
            calls[name] = (r.has_5p_telomere, r.has_3p_telomere)
            inward[name] = (r.telomere_5p_status in _FOLD_CANDIDATES,
                            r.telomere_3p_status in _FOLD_CANDIDATES)
        for name, side in _fold_backs(Path(ref_fasta), inward, unit, min_bp,
                                      window_size):
            five, three = calls[name]
            calls[name] = (True, three) if side == 0 else (five, True)

    n_ends = _n_ends(calls)
    n_both = sum(a and b for a, b in calls.values())
    logger.info(
        f"Telomere repeat {unit} ({source}); reference: {n_both}/{len(calls)} "
        f"sequences with telomeres at both ends")
    if calls and n_ends == 0:
        logger.warning(
            f"No reference sequence end has {unit} telomere repeats; reference "
            "pills will be drawn without telomeres. If the reference species uses "
            "another repeat than --telomere-motif, its telomeres are not detected.")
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


TELOMERE_UNIT_RECORD = Path("reference") / "reference.telomere_unit.json"


def record_telomere_unit(path: Path, unit: str, given: bool) -> None:
    """Record the telomere repeat unit of a run in *path*
    (``reference/reference.telomere_unit.json`` under the results folder,
    read by :func:`recorded_motif`), also when telomere calling is skipped."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps({"unit": unit, "given": given}, indent=2) + "\n")


def recorded_motif(results_dir: Path) -> Optional[str]:
    """The telomere repeat unit a dnadis run used: from
    ``reference/reference.telomere_unit.json``, else from the reference
    telomere record (``reference/reference.ref_telomeres.tsv.json``)."""
    for rel in (TELOMERE_UNIT_RECORD,
                Path("reference") / "reference.ref_telomeres.tsv.json"):
        try:
            unit = json.loads((Path(results_dir) / rel).read_text()).get("unit")
        except (OSError, json.JSONDecodeError, AttributeError):
            continue
        if isinstance(unit, str) and unit:
            return unit
    return None
