"""``dnadis misjoin break``: split contigs at the breaks of an identify TSV.

Each contig with breaks at positions p1 < p2 < ... (0-based; a break at p
cuts between bases p-1 and p) becomes pieces ``<contig>_b1``, ``_b2``, ...
in contig order; Ns at the ends of a piece (a break at a scaffold gap) are
trimmed off.  Other contigs are written unchanged, in input order.  The
AGP (v2.1) describes every output sequence as one component of an input
contig, so it maps each piece back to its original coordinates.
"""
from __future__ import annotations

import bisect
import csv
import re
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Iterable, Iterator, List, Optional, Sequence, Set, Tuple

from dnadis.utils.io_utils import open_maybe_gzip, open_text_writer
from dnadis.utils.logging_config import get_logger

logger = get_logger("misjoin")

DEFAULT_ACTIONS = ("break",)
CONFIDENCE_RANK = {"low": 0, "medium": 1, "high": 2}
DEFAULT_MIN_CONFIDENCE = "high"


@dataclass(frozen=True)
class Piece:
    name: str
    contig: str
    start: int   # 0-based, half-open
    end: int


def read_breaks(
    tsv: Path, actions: Optional[Sequence[str]] = DEFAULT_ACTIONS,
    assembly: Optional[str] = None,
    min_confidence: Optional[str] = DEFAULT_MIN_CONFIDENCE,
) -> Dict[str, List[int]]:
    """contig -> sorted unique break positions from an identify TSV.

    Rows whose ``action`` is not in *actions* are skipped (None: use every
    row), as are rows below *min_confidence* (None: any confidence): by
    default only ``high`` breaks are applied, those confirmed by reads (or
    by a well-powered absence of reads across the join); a TSV without a
    ``confidence`` column is refused unless *min_confidence* is None.  With
    *assembly*, only that assembly's rows are used; a TSV holding several
    assemblies needs it.
    """
    floor = None if min_confidence is None else CONFIDENCE_RANK[min_confidence]
    out: Dict[str, Set[int]] = defaultdict(set)
    seen_asm: Set[str] = set()
    below: Counter = Counter()
    with open_maybe_gzip(Path(tsv), "rt") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if reader.fieldnames is None:       # an empty file
            return {}
        if floor is not None and "confidence" not in reader.fieldnames:
            raise ValueError(f"{tsv} has no confidence column; apply its rows with "
                             "--min-confidence any")
        for row in reader:
            asm = row.get("assembly", "")
            if assembly is not None and asm != assembly:
                continue
            seen_asm.add(asm)
            if actions is not None and row.get("action") not in actions:
                continue
            if floor is not None and CONFIDENCE_RANK.get(row.get("confidence") or "", -1) < floor:
                below[row.get("confidence") or "none"] += 1
                continue
            out[row["contig"]].add(int(row["break_pos"]))
    if assembly is None and len(seen_asm) > 1:
        raise ValueError(f"{tsv} holds several assemblies ({', '.join(sorted(seen_asm))}); "
                         "choose one with --assembly")
    if below:
        counts = ", ".join(f"{n} {c}" for c, n in sorted(below.items()))
        logger.info(f"{sum(below.values())} rows below {min_confidence} confidence not "
                    f"applied ({counts}); --min-confidence sets the floor")
    return {c: sorted(v) for c, v in out.items()}


def plan_pieces(
    contig: str, length: int, positions: Iterable[int], seq: Optional[str] = None,
) -> List[Piece]:
    """Pieces of one contig; positions outside (0, length) are ignored.

    With *seq*, runs of N at the ends of each piece (a break at a scaffold
    gap) are trimmed off, and pieces that are all N are dropped.
    """
    cuts = sorted({p for p in positions if 0 < p < length})
    if not cuts:
        return [Piece(contig, contig, 0, length)]
    bounds = [0] + cuts + [length]
    spans = []
    for s, e in zip(bounds, bounds[1:]):
        if seq is not None:
            while s < e and seq[s] in "Nn":
                s += 1
            while e > s and seq[e - 1] in "Nn":
                e -= 1
        if e > s:
            spans.append((s, e))
    return [Piece(f"{contig}_b{i}", contig, s, e) for i, (s, e) in enumerate(spans, start=1)]


def _fasta_records(path: Path) -> Iterator[Tuple[str, str]]:
    name, buf = None, []
    with open_maybe_gzip(Path(path), "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(buf)
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    if name is not None:
        yield name, "".join(buf)


def break_fasta(
    fasta: Path,
    breaks: Dict[str, List[int]],
    out_fasta: Path,
    out_agp: Path,
    wrap: int = 80,
    threads: int = 1,
) -> List[Piece]:
    """Write the broken assembly and its AGP; returns the broken contigs' pieces.

    Both files are written under temporary names and renamed at the end, so
    a failed run leaves neither behind.
    """
    out_fasta.parent.mkdir(parents=True, exist_ok=True)
    # the prefix keeps the suffix that selects compression
    tmp_fasta = out_fasta.with_name(f".partial.{out_fasta.name}")
    tmp_agp = out_agp.with_name(out_agp.name + ".tmp")
    try:
        broken = _write_pieces(fasta, breaks, tmp_fasta, tmp_agp, wrap, threads)
    except BaseException:
        for t in (tmp_fasta, tmp_agp):
            t.unlink(missing_ok=True)
        raise
    tmp_fasta.replace(out_fasta)
    tmp_agp.replace(out_agp)
    n_contigs = len({p.contig for p in broken})
    logger.done(f"Split {n_contigs} contigs into {len(broken)} pieces: {out_fasta}, {out_agp}")
    return broken


def _write_pieces(
    fasta: Path, breaks: Dict[str, List[int]], out_fasta: Path, out_agp: Path,
    wrap: int, threads: int,
) -> List[Piece]:
    names: Set[str] = set()
    broken: List[Piece] = []
    seen: Set[str] = set()
    with open_text_writer(out_fasta, threads=threads) as fa, out_agp.open("w") as agp:
        agp.write("##agp-version\t2.1\n")
        agp.write(f"# pieces of {fasta.name} split at misjoin breaks\n")
        for contig, seq in _fasta_records(fasta):
            seen.add(contig)
            pieces = plan_pieces(contig, len(seq), breaks.get(contig, []), seq)
            for pc in pieces:
                if pc.name in names:
                    raise ValueError(f"duplicate output sequence name {pc.name}")
                names.add(pc.name)
                if pc.name != contig:
                    broken.append(pc)
                sub = seq[pc.start:pc.end]
                fa.write(f">{pc.name}\n")
                for i in range(0, len(sub), wrap):
                    fa.write(sub[i:i + wrap] + "\n")
                agp.write("\t".join(map(str, [
                    pc.name, 1, pc.end - pc.start, 1, "W",
                    contig, pc.start + 1, pc.end, "+",
                ])) + "\n")
    missing = sorted(set(breaks) - seen)
    if missing:
        raise ValueError(f"contigs in the break list are not in {fasta}: {', '.join(missing[:5])}")
    return broken


# ---------------------------------------------------------------------------
# Read alignments carried through a break AGP
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class AgpPiece:
    """One output sequence of a break AGP: input contig range [start, end)."""

    name: str
    contig: str
    start: int
    end: int

    @property
    def length(self) -> int:
        return self.end - self.start


def read_break_agp(path: Path) -> List[AgpPiece]:
    """Output sequences of an AGP that ``break_fasta()`` could have written.

    Each object must be one ``W`` component on the + strand covering the whole
    object.  Raises ValueError for any other AGP (gaps, several components,
    reversed components), whose alignments cannot be carried over by
    renaming and shifting.
    """
    pieces: List[AgpPiece] = []
    seen: Set[str] = set()
    with open(path) as fh:
        for ln in fh:
            if not ln.strip() or ln.startswith("#"):
                continue
            f = ln.rstrip("\n").split("\t")
            if len(f) < 9 or f[4] != "W":
                raise ValueError(f"{path}: not a break AGP (component type {f[4] if len(f) > 4 else '?'})")
            obj, obj_beg, obj_end, comp, comp_beg, comp_end, strand = (
                f[0], int(f[1]), int(f[2]), f[5], int(f[6]), int(f[7]), f[8])
            if obj in seen:
                raise ValueError(f"{path}: not a break AGP ({obj} has several components)")
            if strand != "+" or obj_beg != 1 or obj_end - obj_beg != comp_end - comp_beg:
                raise ValueError(f"{path}: not a break AGP ({obj} is not one + range of {comp})")
            seen.add(obj)
            pieces.append(AgpPiece(obj, comp, comp_beg - 1, comp_end))
    return pieces


_CIGAR_OP = re.compile(r"(\d+)([MIDNSHP=X])")


def _ref_length(cigar: str) -> int:
    return sum(int(n) for n, op in _CIGAR_OP.findall(cigar) if op in "MDN=X")


class _PieceIndex:
    """Input contig position -> piece and offset."""

    def __init__(self, pieces: Sequence[AgpPiece], tids: Dict[str, int]):
        by_contig: Dict[str, List[AgpPiece]] = defaultdict(list)
        for pc in pieces:
            by_contig[pc.contig].append(pc)
        self.pieces = {c: sorted(v, key=lambda p: p.start) for c, v in by_contig.items()}
        self.starts = {c: [p.start for p in v] for c, v in self.pieces.items()}
        self.tids = tids

    def find(self, contig: str, start: int, end: int) -> Optional[AgpPiece]:
        """The piece holding [start, end) of *contig*, or None (across a cut,
        in trimmed sequence, or an unknown contig)."""
        starts = self.starts.get(contig)
        if not starts:
            return None
        i = bisect.bisect_right(starts, start) - 1
        if i < 0:
            return None
        pc = self.pieces[contig][i]
        return pc if start >= pc.start and end <= pc.end else None

    def lift_sa(self, value: str) -> Optional[str]:
        out = []
        for entry in value.rstrip(";").split(";"):
            f = entry.split(",")
            if len(f) != 6:
                continue
            pos = int(f[1]) - 1
            pc = self.find(f[0], pos, pos + max(1, _ref_length(f[3])))
            if pc is not None:
                out.append(",".join([pc.name, str(pos - pc.start + 1), *f[2:]]))
        return ";".join(out) + ";" if out else None


def lift_alignment(src_bam: Path, pieces: Sequence[AgpPiece], out_bam: Path,
                   threads: int = 1) -> Dict[str, int]:
    """Carry the reads aligned to input contigs over to the broken assembly.

    An alignment inside one piece is renamed and shifted; one that crosses a
    cut (or lies in trimmed scaffold-gap sequence) is dropped, so depth dips
    over a read length at each cut.  ``SA`` entries are lifted the same way
    (the tag is removed when none is left); unplaced unmapped reads are kept.
    The header lists the pieces in AGP order (the broken FASTA's), and the
    output is coordinate-sorted and indexed.

    Returns counts of the records ``kept`` and ``dropped``.
    """
    import pysam

    from dnadis.analysis.read_depth import index_bam

    out_bam = Path(out_bam)
    tmp = out_bam.with_name(out_bam.name + ".tmp.bam")
    counts = {"kept": 0, "dropped": 0}
    with pysam.AlignmentFile(str(src_bam), "rb", threads=threads) as fin:
        hdr = fin.header.to_dict()
        hdr["SQ"] = [{"SN": pc.name, "LN": pc.length} for pc in pieces]
        ids = {pg.get("ID") for pg in hdr.get("PG", [])}
        pg_id = "dnadis-lift"
        while pg_id in ids:
            pg_id += "'"
        hdr.setdefault("PG", []).append(
            {"ID": pg_id, "PN": "dnadis", "CL": f"misjoin break: alignments of {src_bam.name} "
                                                f"lifted to the broken contigs"})
        out_header = pysam.AlignmentHeader.from_dict(hdr)
        index = _PieceIndex(pieces, {pc.name: i for i, pc in enumerate(pieces)})
        unsorted = False
        last = (-1, -1)
        with pysam.AlignmentFile(str(tmp), "wb", header=out_header, threads=threads) as fout:
            for rec in fin.fetch(until_eof=True):
                if rec.reference_id < 0:
                    tid, pos = -1, -1
                else:
                    end = rec.reference_end if rec.reference_end is not None else rec.reference_start + 1
                    pc = index.find(rec.reference_name, rec.reference_start, end)
                    if pc is None:
                        counts["dropped"] += 1
                        continue
                    tid, pos = index.tids[pc.name], rec.reference_start - pc.start
                new = pysam.AlignedSegment(out_header)
                new.query_name = rec.query_name
                new.flag = rec.flag
                new.reference_id = tid
                new.reference_start = pos
                new.mapping_quality = rec.mapping_quality
                if rec.cigartuples:
                    new.cigartuples = rec.cigartuples
                new.next_reference_id, new.next_reference_start = -1, -1
                if rec.is_paired and rec.next_reference_id >= 0:
                    mate = index.find(rec.next_reference_name, rec.next_reference_start,
                                      rec.next_reference_start + 1)
                    if mate is not None:
                        new.next_reference_id = index.tids[mate.name]
                        new.next_reference_start = rec.next_reference_start - mate.start
                new.template_length = rec.template_length
                new.query_sequence = rec.query_sequence
                new.query_qualities = rec.query_qualities
                tags = []
                for tag, value, vtype in rec.get_tags(with_value_type=True):
                    if tag == "SA":
                        value = index.lift_sa(value)
                        if value is None:
                            continue
                    tags.append((tag, value, vtype))
                new.set_tags(tags)
                if tid >= 0:
                    if (tid, pos) < last:
                        unsorted = True
                    last = (tid, pos)
                fout.write(new)
                counts["kept"] += 1
    try:
        if unsorted:
            pysam.sort("-@", str(max(1, threads)), "-o", str(out_bam), str(tmp))
            tmp.unlink()
        else:
            tmp.replace(out_bam)
    except BaseException:
        tmp.unlink(missing_ok=True)
        raise
    index_bam(out_bam, threads)
    return counts
