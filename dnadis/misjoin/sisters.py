"""Sister-assembly evidence for reference-chromosome junctions.

Each junction's neighbourhood (the junction interval plus up to ``flank`` bp
of each side's run) is cut from the assembly and aligned to every sister
assembly's chromosome contigs (``<asm>.chrs.fasta.gz``, contig-level;
minimap2 ``asm20``, CIGAR, gap-compressed identity).  A
*sister unit* is one assembly's chromosome contigs of the junction's
subgenome(s), split by ``query_subgenome`` when the assembly holds more than
one copy (e.g. two lineages of one subgenome).  The assembly the junction is
in is never its own sister.

Per unit, the sister contig with the most sequence aligned to each side's
flank is followed along the junction contig as a chain of collinear hits
(same strand, local diagonal drift within ``chain_tol``):

``carries``
    One sister contig continues from the left flank into the right flank,
    in order and orientation: the sister has the same join.  Besides the
    chains, a looser walk (``_walk``) follows hits in order on both the
    contig and the sister, each within ``carry_tol`` of the previous one's
    diagonal: a sister with insertions of up to ``carry_tol`` relative to
    the contig (transposon-rich stretches between the two sides) carries the
    join when that walk from one side's anchor reaches the other side's
    anchor, or covers ``min_flank_bp`` of the other flank and ends within
    ``near_dist`` (on the sister) of the other side's chain: a sister whose
    main alignment of the other flank lies further away holds that flank
    elsewhere, and a few repeat copies in line with the walk do not carry
    the join.
``nearby``
    Both flanks lie on one sister contig within ``near_dist`` of each other,
    but not collinear (an inversion or rearrangement near the join): the two
    chromosomes' sequences are neighbours in the sister as well.  Not at a
    copy switch, where a sister holding one copy of the chromosome has the
    two flanks on one contig, the length of the repeated stretch apart.
``carries_same_genotype``
    As ``carries`` or ``nearby``, but the sister is the same genotype (gap-compressed
    identity of the chain >= ``same_genotype_identity``): an assembly built
    from the same reads or contigs inherits a misjoin, so it cannot vouch
    for the join.
``spans``
    The sister contig of one side continues collinearly across the whole run
    of the other side, which is therefore an insertion relative to the
    sister (a short run between two runs of one chromosome).  The aligner may
    also cross such a run inside one hit, as an insertion in its CIGAR; a hit
    with almost nothing but insertions in a flank is split at them
    (``_split_at_inserts``), since it does not show that the sister holds
    that flank.
``contradicts``
    The two flanks lie on different sister contigs (or far apart on one),
    and at least one of them continues in the sister for ``min_extend`` bp
    beyond the point where it stops matching the junction contig: the
    sister holds other sequence there.
``ends``
    The sister contigs stop at the junction too (e.g. both lineages fail to
    assemble through a long repeat).
``absent``
    Neither flank aligns.

The flanks come from the reference junction (``junction_flanks``).  When the
units that stop at the junction show other-side sequence inside a flank,
every unit is evaluated again on flanks either side of the switch they show
(``refined_flanks``).

A copy switch (two copies of one chromosome joined, ``junctions.py``) is
evaluated the same way: a sister holding one copy aligns the two flanks to
its chromosome megabases apart, at the two places the repeated reference
stretch ends and starts, so it contradicts the join unless it carries the
same duplication.  An assembly holding the copies in separate units, or
haplotype assemblies of one run holding one copy each, also show which
copy each flank is closest to (``copy_placement``).

Units of any status whose chains reach ``same_genotype_identity`` are marked
``same_genotype``: independent assemblies of one inbred line (or of the same
reads) are that close to the target as well, so a same-genotype carrier may
be a structural variant of that genotype rather than an inherited misjoin.

A unit is a sister for a junction only when its chromosome contigs
(``chrom_assigned``/``chrom_fragment``) hold ``min_chrom_frac`` of each
junction chromosome of a subgenome it holds: a near-empty haplotype (a few
Mb of fragments) cannot show where a chromosome continues.  What a unit
holds of a chromosome is the larger of the length of its contigs assigned
to it and the reference span of its macro blocks on it, so a chromosome
fused to another (and assigned to that one) still counts.  Blocks of a
homeolog's contigs (same chromosome number, another subgenome) are not
counted, and a block sparser than the sister's blocks overall counts only
the span its aligned bp would cover at their density, so scattered repeat
hits do not fill a chromosome.
In an assembly with groups, the contigs without a group (chromosomes it
assembled one copy of) form their own unit; a junction between such a
chromosome and one split into groups is tested on the first only.

Units of assemblies derived from one another (``derived``: the primary and
haplotype contigs of one hifiasm run, or ``--derived`` pairs) are one
*source*: each status counts once per source in the call.

The chain ends refine the break: ``x_left`` is where the left side's sister
chain stops on the junction contig, ``x_right`` where the right side's
starts.  When ``x_left <= x_right`` the break lies between them; when the
chains overlap, the overlap is sequence shared by both sides (a repeat copy
or other duplicated segment) and both of its edges are breaks.
"""
from __future__ import annotations

import csv
import re
from collections import defaultdict
from dataclasses import dataclass, field, replace
from pathlib import Path
from itertools import combinations
from statistics import median_low
from typing import Dict, Iterable, List, Optional, Sequence, Set, Tuple

from dnadis.alignment.external_tools import get_minimap2_exe
from dnadis.misjoin.junctions import (
    ANY_SUBGENOME,
    COPY_SWITCH,
    Junction,
    chromosome_number,
    read_macro_blocks,
    read_reference_lengths,
)
from dnadis.utils.io_utils import (
    merge_intervals,
    open_maybe_gzip,
    output_is_current,
    replace_if_changed,
    run_to_gzip,
)
from dnadis.utils.logging_config import get_logger

logger = get_logger("misjoin")

CHROM_CLASSES = {"chrom_assigned", "chrom_fragment"}
_SEP = "|"


# ---------------------------------------------------------------------------
# Results-folder layout
# ---------------------------------------------------------------------------
@dataclass
class AssemblyOutputs:
    """Paths of one assembly's dnadis outputs."""

    name: str
    directory: Path

    def path(self, suffix: str) -> Path:
        return self.directory / f"{self.name}.{suffix}"

    @property
    def contig_summary(self) -> Path:
        return self.path("contig_summary.tsv")

    @property
    def macro_blocks(self) -> Path:
        return self.path("macro_blocks.tsv")

    @property
    def chrs_fasta(self) -> Optional[Path]:
        for suffix in ("chrs.fasta.gz", "chrs.fasta"):
            p = self.path(suffix)
            if p.exists():
                return p
        return None

    def class_fastas(self) -> List[Path]:
        """Contig-level class FASTAs (together they hold every input contig)."""
        out = []
        for p in sorted(self.directory.glob(f"{self.name}.*.fasta*")):
            stem = p.name[len(self.name) + 1:]
            parts = stem.split(".")
            # <class>.fasta[.gz]; skip per-subgenome splits and scaffolds
            if len(parts) in (2, 3) and parts[1] == "fasta" and parts[0] != "rdna_consensus":
                out.append(p)
        return out


def discover_assemblies(results_dir: Path) -> Dict[str, AssemblyOutputs]:
    """Assemblies under a dnadis output folder (single- or multi-assembly).

    *results_dir* may also be one assembly's own folder.  Paths are made
    absolute, since with ``--cluster`` sister alignments run as jobs in
    another directory.
    """
    results_dir = Path(results_dir).absolute()
    found: Dict[str, AssemblyOutputs] = {}
    if not results_dir.is_dir():
        return found
    candidates = [results_dir] + sorted(p for p in results_dir.iterdir() if p.is_dir())
    for d in candidates:
        a = AssemblyOutputs(d.name, d)
        if a.contig_summary.exists() and a.macro_blocks.exists():
            found[d.name] = a
    return found


def read_contig_summary(path: Path) -> List[dict]:
    with open_maybe_gzip(Path(path), "rt") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


# ---------------------------------------------------------------------------
# Sister units
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class SisterContig:
    name: str            # name in the sister's chrs FASTA
    subgenome: str
    group: str           # query_subgenome ('' when the assembly has one copy)
    length: int
    ref_id: str = ""     # assigned reference chromosome
    # reference intervals of its macro blocks: (ref_id, ref_start, ref_end)
    ref_spans: Tuple[Tuple[str, int, int], ...] = ()


@dataclass
class SisterAssembly:
    name: str
    chrs_fasta: Path
    contigs: Dict[str, SisterContig] = field(default_factory=dict)
    ref_lengths: Dict[str, int] = field(default_factory=dict)
    # held_bp per (label, ref, subgenome); contigs are fixed once loaded
    _held: Dict[Tuple[str, str, str], int] = field(default_factory=dict, repr=False, compare=False)

    @property
    def subgenomes(self) -> Set[str]:
        return {c.subgenome for c in self.contigs.values()}

    def _label(self, c: SisterContig) -> str:
        return f"{self.name}_{c.group}" if c.group else self.name

    def units(self, subgenomes: Sequence[str]) -> Dict[str, Set[str]]:
        """unit label -> contig names of the given subgenomes (all with
        ``ANY_SUBGENOME``)."""
        out: Dict[str, Set[str]] = defaultdict(set)
        every = ANY_SUBGENOME in subgenomes
        for c in self.contigs.values():
            if every or c.subgenome in subgenomes:
                out[self._label(c)].add(c.name)
        return dict(out)

    def held_bp(self, label: str, ref: str, subgenome: str) -> int:
        """bp of reference chromosome *ref* (of *subgenome*) that unit *label*
        holds: the larger of its contigs assigned to *ref* and the merged
        reference span of its macro blocks on *ref*.  Spans of contigs
        assigned elsewhere count when they are of *subgenome* or of another
        chromosome number (a fusion), not when they are a homeolog's."""
        key = (label, ref, subgenome)
        if key not in self._held:
            num = chromosome_number(ref)
            mine = [c for c in self.contigs.values() if self._label(c) == label]
            assigned = sum(c.length for c in mine if c.ref_id == ref)
            _, spanned = merge_intervals([
                (s, e) for c in mine
                if c.subgenome == subgenome or chromosome_number(c.ref_id) != num
                for r, s, e in c.ref_spans if r == ref])
            self._held[key] = max(assigned, spanned)
        return self._held[key]

    def covers(self, label: str, sides: Sequence[Tuple[str, str]], min_frac: float) -> bool:
        """Whether unit *label* holds enough of each junction chromosome.

        *sides* are (reference id, subgenome) pairs.  A side whose subgenome
        the unit does not hold, or whose reference length is unknown (an
        older run, another reference), is not tested.  The contigs without a
        ``query_subgenome`` group (*label* is the assembly name) in an
        assembly whose other chromosomes of that subgenome are split into
        groups are the chromosomes it holds one copy of; a side whose
        chromosome is in the groups instead is not tested for them, as long
        as they hold another side.
        """
        held = {c.subgenome for c in self.contigs.values() if self._label(c) == label}
        passed = split = 0
        for ref, sg in sides:
            if sg not in held or ref not in self.ref_lengths:
                continue
            need = min_frac * self.ref_lengths[ref]
            if self.held_bp(label, ref, sg) >= need:
                passed += 1
            elif label == self.name and any(
                    self.held_bp(other, ref, sg) >= need for other in self.units([sg])
                    if other != label):
                split += 1
            else:
                return False
        return passed > 0 or not split


def holds_subgenome(held: Set[str], subgenomes: Sequence[str]) -> bool:
    """Whether a sister holding *held* subgenomes holds one of *subgenomes*
    (any, with ``ANY_SUBGENOME``)."""
    return ANY_SUBGENOME in subgenomes or bool(held.intersection(subgenomes))


def load_sister(a: AssemblyOutputs, min_block_bp: int = 10_000) -> Optional[SisterAssembly]:
    """Chromosome contigs of a sister, with the reference spans of their
    macro blocks (``min_block_bp`` aligned bp or more) on nuclear chromosomes.

    A block's span is its reference extent, or less when the block is
    sparser than the chromosome contigs' blocks together: the aligned bp
    divided by their density (aligned bp per reference bp), centred on the
    block.
    """
    fasta = a.chrs_fasta
    if fasta is None:
        return None
    s = SisterAssembly(a.name, fasta)
    s.ref_lengths, nuclear = read_reference_lengths(a.directory.parent)
    rows = [r for r in read_contig_summary(a.contig_summary)
            if r.get("classification") in CHROM_CLASSES]
    # macro blocks name contigs by their input names
    spans: Dict[str, List[Tuple[str, int, int]]] = defaultdict(list)
    if rows and a.macro_blocks.exists():
        names = {r.get("original_name") or r["contig"] for r in rows}
        kept = {c: [b for b in bs if b.union_bp >= min_block_bp]
                for c, bs in read_macro_blocks(a.macro_blocks, nuclear).items() if c in names}
        extent = sum(b.ref_end - b.ref_start for bs in kept.values() for b in bs)
        density = sum(b.union_bp for bs in kept.values() for b in bs) / extent if extent else 0.0
        for contig, blocks in kept.items():
            for b in blocks:
                ext = b.ref_end - b.ref_start
                span = min(ext, int(b.union_bp / density)) if density else ext
                mid = (b.ref_start + b.ref_end) // 2
                s0 = b.ref_start if span == ext else mid - span // 2
                spans[contig].append((b.ref_id, s0, s0 + span))
    for row in rows:
        s.contigs[row["contig"]] = SisterContig(
            name=row["contig"],
            subgenome=row.get("assigned_subgenome") or "",
            group=row.get("query_subgenome") or "",
            length=int(row["length"]),
            ref_id=row.get("assigned_ref_id") or "",
            ref_spans=tuple(spans.get(row.get("original_name") or row["contig"], ())),
        )
    return s if s.contigs else None


_FASTA_EXT = re.compile(r"\.(?:fa|fasta|fna)(?:\.b?gz)?$", re.IGNORECASE)
_HIFIASM_OUTPUT = re.compile(
    r"\.(?:(?:bp|hic|dip)\.)?(?:hap[12]\.p_ctg|hap[12]|p_ctg|a_ctg|p_utg|r_utg)$")


def hifiasm_run(label: str) -> Optional[str]:
    """The hifiasm run an assembly comes from: its FASTA path (or name) with
    the FASTA extension and hifiasm's output suffix (``.hic.hap1.p_ctg``,
    ``.bp.p_ctg``, ``.hap2``, ...) removed; None without such a suffix."""
    stem = _FASTA_EXT.sub("", str(label))
    m = _HIFIASM_OUTPUT.search(stem)
    return stem[:m.start()] if m and m.start() > 0 else None


def same_run_groups(paths: Dict[str, Optional[str]]) -> Dict[str, Set[str]]:
    """assembly -> the other assemblies from its hifiasm run.

    *paths*: assembly name -> its FASTA path, or None.  Two assemblies are
    one run when their paths give the same ``hifiasm_run``; when either has
    no path (or no hifiasm suffix in it), when their names or FASTA file
    names do.  The primary and haplotype contigs of one run come from one
    assembly graph, so they are not independent of each other.
    """
    def keys(name: str, path: Optional[str]) -> Tuple[Optional[str], Set[str]]:
        full = hifiasm_run(path) if path else None
        short = {hifiasm_run(name)} | ({hifiasm_run(Path(path).name)} if path else set())
        return full, short - {None}

    k = {n: keys(n, p) for n, p in paths.items()}
    out: Dict[str, Set[str]] = defaultdict(set)
    for a, b in combinations(sorted(paths), 2):
        (fa, sa), (fb, sb) = k[a], k[b]
        if (fa == fb) if fa and fb else bool(sa & sb):
            out[a].add(b)
            out[b].add(a)
    return dict(out)


def sources(names: Iterable[str], derived: Dict[str, Set[str]]) -> Dict[str, str]:
    """assembly -> its source: the first name (sorted) of the assemblies
    connected to it through *derived*."""
    out: Dict[str, str] = {}
    for n in sorted(names):
        if n in out:
            continue
        group: Set[str] = set()
        stack = [n]
        while stack:
            x = stack.pop()
            if x not in group:
                group.add(x)
                stack.extend(derived.get(x, ()))
        first = min(group)
        for x in group:
            out[x] = first
    return out


# ---------------------------------------------------------------------------
# Regions (alignment targets)
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class Region:
    name: str
    assembly: str
    contig: str
    start: int
    end: int
    subgenomes: Tuple[str, ...] = ()


def nested(j: Junction) -> bool:
    """One side's run lies within the other's extent on the contig: a macro
    block of the outer chromosome reaches across the inner run."""
    return j.right.qend <= j.left.qend or j.left.qstart >= j.right.qstart


def switch_interval(j: Junction) -> Tuple[int, int]:
    """Where the contig switches chromosome: the junction interval, or the
    inner run's edge when the runs are nested (the junction interval then
    reaches to the end of the outer run)."""
    if j.right.qend <= j.left.qend:
        return j.right.qstart, j.right.qstart
    if j.left.qstart >= j.right.qstart:
        return j.left.qend, j.left.qend
    return j.start, j.end


def junction_flanks(j: Junction, flank: int) -> Tuple[Tuple[int, int], Tuple[int, int]]:
    """Left and right flanks: up to *flank* bp of each side's run, outside the other run.

    When one run lies within the other's extent (``nested``), the inner run
    itself is its side's flank, and the outer side's flank is the outer run
    next to it: the switch is at the inner run's edge.
    """
    left, right = j.left, j.right
    if nested(j):
        x, _ = switch_interval(j)
        return (max(left.qstart, x - flank), x), (x, min(right.qend, x + flank))
    return ((max(left.qstart, j.start - flank), min(left.qend, right.qstart)),
            (max(right.qstart, left.qend), min(right.qend, j.end + flank)))


def closest_stops(
    units: Sequence["UnitEvidence"], attr: str, close_delta: float,
    min_sources: int = 0,
) -> List["UnitEvidence"]:
    """Units that stop at the junction (``contradicts``/``ends``) with a chain
    end *attr* (``x_left``/``x_right``), from the sisters closest to the
    contig.

    A sister's chain stops where it stops matching the contig; a divergent
    sister's can stop early, or run on past the switch along the other
    homeolog or a repeat copy, so the closest sister bounds the switch.
    Closeness is ranked once over all stopping units (chain identity within
    *close_delta* of the highest), so a sister with only one chain side does
    not leave the other side to divergent ones.  Same-genotype units are left
    out of the ranking unless there are no others: assemblies of the target's
    own line are always the closest, and where they stop is where their own
    contigs break, as at the target's join.  With fewer than *min_sources*
    sources, the next closest are added.
    """
    stops = [u for u in units if u.status in ("contradicts", "ends")]
    ranked = [u for u in stops if not u.same_genotype] or stops
    if not ranked:
        return []
    best = max(u.identity or 0.0 for u in ranked)
    use = [u for u in ranked if getattr(u, attr) is not None]
    close = [u for u in use if (u.identity or 0.0) >= best - close_delta]
    rest = sorted((u for u in use if (u.identity or 0.0) < best - close_delta),
                  key=lambda u: -(u.identity or 0.0))
    sources = {u.source or u.unit for u in close}
    for u in rest:
        if len(sources) >= min_sources:
            break
        close.append(u)
        sources.add(u.source or u.unit)
    return close


def _robust(values: Dict[str, int], largest: bool) -> Optional[int]:
    """The extreme of per-source values after dropping the most extreme
    source: one stray anchor (a repeat hit at a flank's far end) cannot set it."""
    if not values:
        return None
    v = sorted(values.values(), reverse=largest)
    return v[1] if len(v) > 1 else v[0]


def refined_flanks(
    j: Junction, units: Sequence["UnitEvidence"], flank: int, min_bp: int,
    close_delta: Optional[float] = None,
) -> Optional[Tuple[Tuple[int, int], Tuple[int, int]]]:
    """Flanks on each side of the switch the stopping units show, when the
    reference junction puts other-side sequence into a flank.

    The reference junction comes from the contig's macro blocks; a repeat
    array or sequence the reference holds on the other chromosome can move
    it into one side's sequence, and that side's flank then holds the other
    side's sequence as well.  A sister broken at the switch has one contig
    with the most sequence in both flanks and seems to carry the join.

    The units that stop at the junction (``contradicts``/``ends``) show where
    it is: their right chains start where the right side's sequence begins,
    their left chains end where the left side's ends.  Refinement applies
    when right chains start inside the left flank or left chains end inside
    the right flank; a left chain ending early (a divergent sister) says
    nothing about where the switch is.  The left flank then ends at the
    earlier, the right flank begins at the later of the furthest left chain
    end and the earliest right chain start, so a repeat array between the two
    (in which chains scatter) lies in neither.  Each bound comes from the
    sources whose chains are within *close_delta* identity of the closest
    one (``closest_stops``), at least two sources: the closest sister bounds
    the switch, while a divergent sister's chain can run on past it along the
    other homeolog or a repeat copy.  Among those, the most extreme source is
    dropped (``_robust``), so one stray anchor cannot set a bound.  Flanks stay
    within the junction's region (the flanks from ``junction_flanks``, which
    is all that is aligned to the sisters).  Returns None when no refinement
    applies or a refined flank would hold less than *min_bp*.
    """
    if close_delta is None:
        close_delta = SisterParams.close_identity_delta

    def per_source(attr: str, largest: bool) -> Dict[str, int]:
        vals: Dict[str, int] = {}
        for u in closest_stops(units, attr, close_delta, min_sources=2):
            x = getattr(u, attr)
            k = u.source or u.unit
            vals[k] = x if k not in vals else (max if largest else min)(vals[k], x)
        return vals

    xl = _robust(per_source("x_left", True), largest=True)
    xr = _robust(per_source("x_right", False), largest=False)
    if xl is None or xr is None:
        return None
    (l0, l1), (r0, r1) = junction_flanks(j, flank)
    if xr >= l1 and xl <= r0:
        return None
    lo, hi = min(l1, xl, xr), max(r0, xl, xr)
    left = (max(l0, lo - flank), lo)
    right = (hi, min(r1, hi + flank))
    if left[1] - left[0] < min_bp or right[1] - right[0] < min_bp:
        return None
    return left, right


def build_regions(junctions: Dict[str, List[Junction]], flank: int) -> List[Region]:
    """Merged neighbourhoods of all junctions, per assembly and contig."""
    spans: Dict[Tuple[str, str], List[Tuple[int, int, Tuple[str, ...]]]] = defaultdict(list)
    for asm, js in junctions.items():
        for j in js:
            (ls, _), (_, re_) = junction_flanks(j, flank)
            s0, e0 = switch_interval(j)
            spans[(asm, j.contig)].append(
                (max(0, min(ls, s0)), min(j.contig_len, max(re_, e0)), j.subgenomes))
    regions = []
    for (asm, contig) in sorted(spans):
        merged, _ = merge_intervals([(s, e) for s, e, _ in spans[(asm, contig)]])
        for s, e in merged:
            sgs = sorted({g for a, b, gs in spans[(asm, contig)] if a < e and b > s for g in gs})
            regions.append(Region(f"{asm}{_SEP}{contig}{_SEP}{s}", asm, contig, s, e, tuple(sgs)))
    return regions


def region_for(regions: Iterable[Region], asm: str, j: Junction) -> Optional[Region]:
    s0, e0 = switch_interval(j)
    for r in regions:
        if r.assembly == asm and r.contig == j.contig and r.start <= s0 and e0 <= r.end:
            return r
    return None


def write_regions_fasta(
    regions: List[Region], sequences: Dict[Tuple[str, str], str], out: Path,
) -> None:
    tmp = out.with_name(out.name + ".tmp")
    with tmp.open("w") as fh:
        for r in regions:
            seq = sequences[(r.assembly, r.contig)][r.start:r.end]
            fh.write(f">{r.name}\n")
            for i in range(0, len(seq), 80):
                fh.write(seq[i:i + 80] + "\n")
    replace_if_changed(tmp, out)


# ---------------------------------------------------------------------------
# Alignment
# ---------------------------------------------------------------------------
def align_sister(
    query_fasta: Path, sister_fasta: Path, paf_gz: Path, threads: int,
    copies: bool = False,
) -> Path:
    """Align junction regions (or, with *copies*, segments) to a sister.

    Query = regions cut from the junction contigs, target = the sister's
    chromosome contigs.  For copy counting, and for the flank identities of
    copy switches, secondary alignments are kept (``-N 200 -p 0.1``) so
    every copy of a repeat inside the probe is reported, even where the
    probe's own locus scores far higher.
    Reused while newer than both inputs.
    """
    if output_is_current(paf_gz, query_fasta, sister_fasta):
        logger.debug(f"Reusing cached sister alignment: {paf_gz}")
        return paf_gz
    mapper = get_minimap2_exe()
    if not mapper:
        raise RuntimeError("Neither mm2plus nor minimap2 found in PATH")
    extra = ["-N", "200", "-p", "0.1"] if copies else ["--secondary=no"]
    cmd = [mapper, "-c", "-x", "asm20", *extra, "-t", str(threads),
           str(sister_fasta), str(query_fasta)]
    err = paf_gz.with_name(paf_gz.name.replace(".paf.gz", ".err"))
    run_to_gzip(cmd, paf_gz, err)
    return paf_gz


def align_pair(
    seq_a: str, seq_b: str, work_dir: Path, tag: str,
) -> List[Tuple[int, int, int, int, float]]:
    """Local alignments of *seq_a* (query) to *seq_b* (target), minimap2 asm5.

    Returns [(qstart, qend, tstart, tend, gap-compressed identity)].
    """
    import subprocess

    mapper = get_minimap2_exe()
    if not mapper:
        raise RuntimeError("Neither mm2plus nor minimap2 found in PATH")
    work_dir.mkdir(parents=True, exist_ok=True)
    fa, fb = work_dir / f"{tag}.a.fa", work_dir / f"{tag}.b.fa"
    fa.write_text(f">a\n{seq_a}\n")
    fb.write_text(f">b\n{seq_b}\n")
    res = subprocess.run([mapper, "-c", "-x", "asm5", "-N", "20", "-p", "0.1", str(fb), str(fa)],
                         capture_output=True, text=True, check=True)
    out = []
    for line in res.stdout.splitlines():
        t = line.split("\t")
        de = _tag(t, "de:f:")
        ident = 1.0 - float(de) if de is not None else int(t[9]) / max(1, int(t[10]))
        out.append((int(t[2]), int(t[3]), int(t[7]), int(t[8]), ident))
    return sorted(out)


@dataclass(frozen=True)
class Hit:
    """A sister alignment, in junction-contig coordinates."""

    rstart: int
    rend: int
    sister: str
    sstart: int
    send: int
    slen: int
    strand: str
    identity: float
    primary: bool
    # contig sequence the sister lacks inside the hit, in contig order:
    # (start, end, sister position)
    inserts: Tuple[Tuple[int, int, int], ...] = ()

    def diag(self) -> int:
        """Sister position at contig position 0 along the alignment's line."""
        if self.strand == "+":
            return self.sstart - self.rstart
        return self.send + self.rstart

    def sister_at_right(self) -> int:
        """Sister coordinate aligned to the hit's right end on the contig."""
        return self.send if self.strand == "+" else self.sstart

    def sister_at_left(self) -> int:
        return self.sstart if self.strand == "+" else self.send


def _tag(tokens: Sequence[str], prefix: str) -> Optional[str]:
    for t in tokens[12:]:
        if t.startswith(prefix):
            return t[len(prefix):]
    return None


_MIN_INSERT = 1_000
_LONG_INSERT_RE = re.compile(r"[0-9]{4,}I")
_CIGAR_RE = re.compile(r"([0-9]+)([MIDNSHP=X])")


def cigar_inserts(
    cigar: str, qstart: int, qend: int, tstart: int, strand: str, min_bp: int = _MIN_INSERT,
) -> Tuple[Tuple[int, int, int], ...]:
    """Insertions of at least *min_bp* in a PAF ``cg`` CIGAR, in query order:
    (query start, query end, target position).

    The CIGAR runs along the target's forward strand, so on the ``-`` strand
    it walks the query from its end.
    """
    if not _LONG_INSERT_RE.search(cigar):
        return ()
    out = []
    q, t = 0, tstart
    for n, op in _CIGAR_RE.findall(cigar):
        bp = int(n)
        if op == "I" and bp >= min_bp:
            out.append((qstart + q, qstart + q + bp, t) if strand == "+"
                       else (qend - q - bp, qend - q, t))
        if op in "MI=X":
            q += bp
        if op in "MDN=X":
            t += bp
    return tuple(sorted(out))


def parse_sister_paf(paf_gz: Path, regions: Dict[str, Region]) -> Dict[str, List[Hit]]:
    """region name -> hits (query = region, target = sister contig)."""
    out: Dict[str, List[Hit]] = defaultdict(list)
    with open_maybe_gzip(Path(paf_gz), "rt") as fh:
        for line in fh:
            t = line.rstrip("\n").split("\t")
            if len(t) < 12:
                continue
            region = regions.get(t[0])
            if region is None:
                continue
            de = _tag(t, "de:f:")
            ident = 1.0 - float(de) if de is not None else int(t[9]) / max(1, int(t[10]))
            out[region.name].append(Hit(
                rstart=region.start + int(t[2]),
                rend=region.start + int(t[3]),
                sister=t[5],
                sstart=int(t[7]),
                send=int(t[8]),
                slen=int(t[6]),
                strand=t[4],
                identity=ident,
                primary=_tag(t, "tp:A:") in (None, "P"),
                inserts=cigar_inserts(_tag(t, "cg:Z:") or "", region.start + int(t[2]),
                                      region.start + int(t[3]), int(t[7]), t[4]),
            ))
    for hits in out.values():
        hits.sort(key=lambda h: (h.rstart, h.rend, h.sister, h.sstart))
    return out


# ---------------------------------------------------------------------------
# Per-unit evidence
# ---------------------------------------------------------------------------
@dataclass
class SisterParams:
    flank: int = 300_000
    min_identity: float = 0.90
    min_aln: int = 5_000
    min_flank_bp: int = 10_000
    chain_tol: int = 50_000
    carry_tol: int = 200_000
    near_dist: int = 1_000_000
    span_slack: int = 5_000
    probe_flank: int = 20_000
    profile_bin: int = 100
    min_extend: int = 50_000
    same_genotype_identity: float = 0.9995
    close_identity_delta: float = 0.005
    min_chrom_frac: float = 0.5
    repeat_identity: float = 0.95
    repeat_cov: float = 0.80


@dataclass
class UnitEvidence:
    unit: str
    status: str
    left_contig: str = ""
    right_contig: str = ""
    x_left: Optional[int] = None      # left chain end on the junction contig
    x_right: Optional[int] = None     # right chain start on the junction contig
    left_continues: bool = False
    right_continues: bool = False
    identity: Optional[float] = None
    same_genotype: bool = False
    source: str = ""                  # assemblies derived from one another share one
    assembly: str = ""                # the sister assembly the unit belongs to
    assembly_source: str = ""         # the source of that assembly (``sources``)
    left_identity: Optional[float] = None    # chain identity on each side
    right_identity: Optional[float] = None


def _overlap(a0: int, a1: int, b0: int, b1: int) -> int:
    return max(0, min(a1, b1) - max(a0, b0))


# Share of what a hit spans of a flank that insertions take up before the hit is
# split at them.  At runs a sister lacks it is 0.84 or more; insertions of a few
# kb (transposons) in a hit that ends 10-20 kb into a flank stay below 0.8.
_MIN_INSERT_SHARE = 0.8


def _part(h: Hit, start: int, end: int) -> Optional[Hit]:
    """The part of *h* over contig[start:end], None when empty.

    Sister positions are counted from the nearest end of the hit or of one
    of its insertions, leaving out smaller indels in between."""
    start, end = max(start, h.rstart), min(end, h.rend)
    if start >= end:
        return None
    known = [(h.rstart, h.sister_at_left()), (h.rend, h.sister_at_right())]
    known += [(x, s) for a, b, s in h.inserts for x in (a, b)]

    def sister_at(pos: int) -> int:
        x, s = min(known, key=lambda k: abs(k[0] - pos))
        s += pos - x if h.strand == "+" else x - pos
        return min(max(s, h.sstart), h.send)

    s0, s1 = sorted((sister_at(start), sister_at(end)))
    return replace(h, rstart=start, rend=end, sstart=s0, send=s1,
                   inserts=tuple(i for i in h.inserts if start <= i[0] and i[1] <= end))


def _split_at_inserts(
    h: Hit, flanks: Tuple[Tuple[int, int], Tuple[int, int]], min_bp: int,
) -> List[Hit]:
    """*h*, or its parts on either side of a flank its insertions empty.

    A hit can run across contig sequence the sister lacks (an insertion in
    its CIGAR).  Where insertions are at least ``_MIN_INSERT_SHARE`` of what
    the hit spans of a flank and leave less than *min_bp* of it aligned, the
    hit is split there.  The part on the junction's side ends at the first
    insertion.  The other begins at the flank's far end: what the hit aligns
    of the flank past the insertions is dropped, since a chain that took it
    in would end there rather than at the switch.  Other insertions (a
    transposon in the contig) do not split a hit.  A hit need not reach the
    other flank: one crossing a run the sister lacks can start a little
    inside it.
    """
    parts = [h]
    for (lo, hi), is_right in zip(flanks, (False, True)):
        out: List[Hit] = []
        for x in parts:
            spanned = _overlap(x.rstart, x.rend, lo, hi)
            inside = [i for i in x.inserts if _overlap(i[0], i[1], lo, hi)]
            lacking = sum(_overlap(i[0], i[1], lo, hi) for i in inside)
            if not (spanned >= min_bp > spanned - lacking
                    and lacking >= _MIN_INSERT_SHARE * spanned):
                out.append(x)
                continue
            first, last = inside[0][0], inside[-1][1]
            before = _part(x, x.rstart, first if is_right else min(first, lo))
            after = _part(x, max(last, hi) if is_right else last, x.rend)
            out.extend(y for y in (before, after) if y is not None)
        parts = out
    return parts


def _best_contig(hits: List[Hit], lo: int, hi: int, min_bp: int) -> Optional[str]:
    if hi <= lo:
        return None
    per: Dict[str, List[Tuple[int, int]]] = defaultdict(list)
    for h in hits:
        if _overlap(h.rstart, h.rend, lo, hi):
            per[h.sister].append((max(h.rstart, lo), min(h.rend, hi)))
    best: Optional[Tuple[int, str]] = None
    for name, ivs in per.items():
        _, bp = merge_intervals(ivs)
        if bp >= min_bp and (best is None or (-bp, name) < best):
            best = (-bp, name)
    return best[1] if best else None


def _anchor(hits: List[Hit], contig: str, lo: int, hi: int) -> Hit:
    cand = [h for h in hits if h.sister == contig]
    return max(cand, key=lambda h: (_overlap(h.rstart, h.rend, lo, hi), -h.rstart, h.sstart))


def _chain(hits: List[Hit], anchor: Hit, rightward: bool, tol: int) -> List[Hit]:
    """Hits on the anchor's sister contig collinear with it, walking one way."""
    same = [h for h in hits if h.sister == anchor.sister and h.strand == anchor.strand]
    if rightward:
        seq = sorted((h for h in same if h.rstart >= anchor.rstart and h is not anchor),
                     key=lambda h: (h.rstart, h.rend, h.sstart))
    else:
        seq = sorted((h for h in same if h.rend <= anchor.rend and h is not anchor),
                     key=lambda h: (-h.rend, -h.rstart, h.sstart))
    chain = [anchor]
    for h in seq:
        if abs(h.diag() - chain[-1].diag()) <= tol:
            chain.append(h)
    return chain


def _follows(h: Hit, last: Hit, rightward: bool, slack: int) -> bool:
    """*h* comes after *last* walking one way along the contig, and after it
    on the sister in the alignment's direction (overlaps up to *slack*)."""
    if rightward:
        on_contig = h.rstart >= last.rend - slack
        on_sister = (h.sstart >= last.send - slack if h.strand == "+"
                     else h.send <= last.sstart + slack)
    else:
        on_contig = h.rend <= last.rstart + slack
        on_sister = (h.send <= last.sstart + slack if h.strand == "+"
                     else h.sstart >= last.send - slack)
    return on_contig and on_sister


def _walk(hits: List[Hit], anchor: Hit, rightward: bool, tol: int, slack: int) -> List[Hit]:
    """Hits on the anchor's sister contig and strand in order with it, one
    way along the contig: each follows the previous one on both the contig
    and the sister (``_follows``) within *tol* of its diagonal.  Unlike
    ``_chain``, the diagonal may drift by *tol* at every step, so the walk
    crosses insertions in the sister (or the contig) of up to *tol* each."""
    same = [h for h in hits if h.sister == anchor.sister and h.strand == anchor.strand
            and h is not anchor]
    if rightward:
        seq = sorted((h for h in same if h.rstart >= anchor.rstart),
                     key=lambda h: (h.rstart, h.rend, h.sstart))
    else:
        seq = sorted((h for h in same if h.rend <= anchor.rend),
                     key=lambda h: (-h.rend, -h.rstart, h.sstart))
    walk = [anchor]
    for h in seq:
        if _follows(h, walk[-1], rightward, slack) and abs(h.diag() - walk[-1].diag()) <= tol:
            walk.append(h)
    return walk


def _flank_bp(hits: Sequence[Hit], lo: int, hi: int) -> int:
    """Contig bp of [lo, hi) the hits cover."""
    _, bp = merge_intervals([(max(h.rstart, lo), min(h.rend, hi)) for h in hits
                             if _overlap(h.rstart, h.rend, lo, hi)])
    return bp


def _resumes(hits: List[Hit], chain: List[Hit], beyond: int, rightward: bool, tol: int) -> bool:
    """A hit of the chain's sister contig past *beyond*, in line with the chain end."""
    if not chain:
        return False
    end = max(chain, key=lambda h: h.rend) if rightward else min(chain, key=lambda h: h.rstart)
    for h in hits:
        if h.sister != end.sister or h.strand != end.strand:
            continue
        past = h.rstart >= beyond if rightward else h.rend <= beyond
        if past and abs(h.diag() - end.diag()) <= tol:
            return True
    return False


def _chain_identity(chain: List[Hit]) -> float:
    w = sum(h.rend - h.rstart for h in chain)
    return sum(h.identity * (h.rend - h.rstart) for h in chain) / w if w else 0.0


def _walks_across(
    hits: List[Hit], lanchor: Hit, ranchor: Hit, lend: Hit, rstart: Hit,
    left: Tuple[int, int], right: Tuple[int, int], p: SisterParams,
) -> bool:
    """A walk (``_walk``) from one side's anchor reaches the other side's
    anchor, or covers ``min_flank_bp`` of the other side's flank and ends
    within ``near_dist`` on the sister of the other side's chain (*lend*:
    the left chain's last hit, *rstart*: the right chain's first)."""
    lwalk = _walk(hits, lanchor, True, p.carry_tol, p.span_slack)
    if ranchor in lwalk:
        return True
    end = max(lwalk, key=lambda h: (h.rend, h.rstart))
    if _flank_bp(lwalk, *right) >= p.min_flank_bp and \
            abs(end.sister_at_right() - rstart.sister_at_left()) <= p.near_dist:
        return True
    rwalk = _walk(hits, ranchor, False, p.carry_tol, p.span_slack)
    if lanchor in rwalk:
        return True
    start = min(rwalk, key=lambda h: (h.rstart, h.rend))
    return _flank_bp(rwalk, *left) >= p.min_flank_bp and \
        abs(lend.sister_at_right() - start.sister_at_left()) <= p.near_dist


def evaluate_unit(
    j: Junction, hits: List[Hit], unit: str, contigs: Set[str], p: SisterParams,
    flanks: Optional[Tuple[Tuple[int, int], Tuple[int, int]]] = None,
) -> UnitEvidence:
    """Status of one sister unit at junction *j* (see module docstring).

    *flanks* replaces ``junction_flanks(j, p.flank)`` (see ``refined_flanks``).
    """
    (l0, l1), (r0, r1) = flanks or junction_flanks(j, p.flank)
    use = [x for h in hits if h.primary and h.sister in contigs and h.identity >= p.min_identity
           for x in _split_at_inserts(h, ((l0, l1), (r0, r1)), p.min_flank_bp)
           if x.rend - x.rstart >= p.min_aln]
    lc = _best_contig(use, l0, l1, p.min_flank_bp)
    rc = _best_contig(use, r0, r1, p.min_flank_bp)
    ev = UnitEvidence(unit, "absent", lc or "", rc or "")
    if lc is None and rc is None:
        return ev

    lchain: List[Hit] = []
    rchain: List[Hit] = []
    if lc is not None:
        lanchor = _anchor(use, lc, l0, l1)
        lchain = _chain(use, lanchor, rightward=True, tol=p.chain_tol)
        ev.x_left = max(h.rend for h in lchain)
    if rc is not None:
        ranchor = _anchor(use, rc, r0, r1)
        rchain = _chain(use, ranchor, rightward=False, tol=p.chain_tol)
        ev.x_right = min(h.rstart for h in rchain)
    ev.identity = round(_chain_identity(lchain + rchain), 5)
    if lchain:
        ev.left_identity = round(_chain_identity(lchain), 5)
    if rchain:
        ev.right_identity = round(_chain_identity(rchain), 5)
    ev.same_genotype = ev.identity >= p.same_genotype_identity

    if lchain and rchain and lc == rc:
        lend = max(lchain, key=lambda h: (h.rend, h.rstart))
        rstart = min(rchain, key=lambda h: (h.rstart, h.rend))
        same_geno = ev.same_genotype
        connected = ranchor in lchain or lanchor in rchain
        collinear = lanchor.strand == ranchor.strand and (
            connected or abs(lend.diag() - rstart.diag()) <= p.carry_tol
            or _walks_across(use, lanchor, ranchor, lend, rstart, (l0, l1), (r0, r1), p))
        # at a copy switch, a sister holding one copy has both flanks on one
        # contig, as far apart as the repeated reference stretch is long
        near = j.kind != COPY_SWITCH and \
            abs(lend.sister_at_right() - rstart.sister_at_left()) <= p.near_dist
        if same_geno and (collinear or near):
            ev.status = "carries_same_genotype"
            return ev
        if collinear:
            ev.status = "carries"
            return ev
        if near:
            ev.status = "nearby"
            return ev

    # one side's sister chromosome resumes beyond the other side's whole run,
    # in line with this side: that run is an insertion relative to the sister
    if _resumes(use, lchain, j.right.qend - p.span_slack, True,
                j.right.qend - j.right.qstart + p.carry_tol) or \
            _resumes(use, rchain, j.left.qstart + p.span_slack, False,
                     j.left.qend - j.left.qstart + p.carry_tol):
        ev.status = "spans"
        return ev

    if lchain:
        end = max(lchain, key=lambda h: h.rend)
        s = end.sister_at_right()
        ev.left_continues = (end.slen - s if end.strand == "+" else s) >= p.min_extend
    if rchain:
        start = min(rchain, key=lambda h: h.rstart)
        s = start.sister_at_left()
        ev.right_continues = (s if start.strand == "+" else start.slen - s) >= p.min_extend
    ev.status = "contradicts" if (ev.left_continues or ev.right_continues) else "ends"
    return ev


def flank_identities(
    hits: List[Hit], contigs: Set[str], flanks: Tuple[Tuple[int, int], Tuple[int, int]],
    p: SisterParams,
) -> Tuple[Optional[float], Optional[float]]:
    """Chain identity of each flank to a unit's contigs, secondaries included.

    *hits* come from an alignment that keeps secondaries
    (``align_sister(copies=True)``), so a flank gets an identity to every
    unit holding a copy of it, not only to the one its primary alignment
    went to.  The flank's chain is built as in ``evaluate_unit``, on the
    unit's contig with the most aligned bp in the flank.
    """
    use = [h for h in hits if h.sister in contigs
           and h.identity >= p.min_identity and h.rend - h.rstart >= p.min_aln]
    out: List[Optional[float]] = []
    for (lo, hi), rightward in ((flanks[0], True), (flanks[1], False)):
        c = _best_contig(use, lo, hi, p.min_flank_bp)
        if c is None:
            out.append(None)
            continue
        chain = _chain(use, _anchor(use, c, lo, hi), rightward, p.chain_tol)
        out.append(round(_chain_identity(chain), 5))
    return out[0], out[1]


def copy_placement(
    units: Sequence[UnitEvidence], delta: float,
) -> Dict[str, str]:
    """Per sister with two or more units: whether the junction's two flanks
    are closest to one unit (``same``) or to different ones (``different``).

    A sister is an assembly, or the assemblies of one source
    (``UnitEvidence.assembly_source``: haplotypes of one run, ``derived``)
    when each of them has a single unit, keyed by their names joined with
    ``+``.  The
    closest unit of a flank is the one whose chain on that side has the
    highest identity, at least *delta* above every other unit of that
    sister with a chain there; a sister where either side has no such unit
    is left out.  The junction regions are aligned without secondary
    alignments, so within one assembly a flank aligns to one copy only, and
    to an arbitrary one where the copies are nearly identical; for an
    assembly with two or more units the identities must therefore come from
    an alignment that keeps secondaries (``flank_identities``, which
    ``identify`` uses), and without one the unit's identities are None.
    Assemblies of one source are aligned separately, so their primary
    identities can be compared.  At a copy switch, a sister holding the copies in
    separate units (``query_subgenome`` groups, or one copy per haplotype)
    puts the two flanks in different units when they come from different
    copies.
    """
    by_asm: Dict[str, List[UnitEvidence]] = defaultdict(list)
    for u in units:
        by_asm[u.assembly or u.unit].append(u)
    by_source: Dict[str, List[str]] = defaultdict(list)
    for asm, us in by_asm.items():
        by_source[us[0].assembly_source or asm].append(asm)
    groups: Dict[str, List[UnitEvidence]] = {}
    for asm, us in by_asm.items():
        if len(us) >= 2:
            groups[asm] = us
    for asms in by_source.values():
        if len(asms) >= 2 and all(len(by_asm[a]) == 1 for a in asms):
            groups["+".join(sorted(asms))] = [by_asm[a][0] for a in asms]

    def closest(us: List[UnitEvidence], attr: str) -> Optional[str]:
        vals = sorted(((getattr(u, attr), u.unit) for u in us if getattr(u, attr) is not None),
                      reverse=True)
        if not vals or (len(vals) > 1 and vals[0][0] - vals[1][0] < delta):
            return None
        return vals[0][1]

    out: Dict[str, str] = {}
    for key, us in sorted(groups.items()):
        left, right = closest(us, "left_identity"), closest(us, "right_identity")
        if left and right:
            out[key] = "same" if left == right else "different"
    return out


def copy_profile(
    hits_by_sister: Dict[str, List[Hit]], lo: int, hi: int, p: SisterParams,
) -> List[Tuple[int, int]]:
    """Median copies per sister along contig[lo:hi], in ``profile_bin`` bins.

    *hits_by_sister* are the alignments of the probe contig[lo:hi] itself,
    secondaries included (``align_sister(copies=True)``).  Each alignment at
    ``repeat_identity`` or more is one copy of the bins it covers.  Returns
    [(bin start, median copies)].
    """
    step = p.profile_bin
    n = max(0, (hi - lo + step - 1) // step)
    if n == 0 or not hits_by_sister:
        return []
    per_sister = []
    for sister in sorted(hits_by_sister):
        depth = [0] * n
        for h in hits_by_sister[sister]:
            if h.identity < p.repeat_identity:
                continue
            a = max(0, -(-(h.rstart - lo) // step))   # bins fully covered
            b = min(n, (h.rend - lo) // step)
            for i in range(a, b):
                depth[i] += 1
        per_sister.append(depth)
    return [(lo + i * step, median_low([d[i] for d in per_sister])) for i in range(n)]


def repeat_runs(
    profile: List[Tuple[int, int]], min_copies: int, min_len: int, step: int,
) -> List[Tuple[int, int, int]]:
    """Runs of bins at *min_copies* or more, at least *min_len* long.

    Returns [(start, end, median copies over the run)].
    """
    runs: List[Tuple[int, int, int]] = []
    cur: List[Tuple[int, int]] = []
    for pos, c in profile + [(None, 0)]:
        if pos is not None and c >= min_copies and (not cur or pos == cur[-1][0] + step):
            cur.append((pos, c))
            continue
        if cur and cur[-1][0] + step - cur[0][0] >= min_len:
            runs.append((cur[0][0], cur[-1][0] + step, median_low([x[1] for x in cur])))
        cur = [(pos, c)] if pos is not None and c >= min_copies else []
    return runs


_UNIT_ORDER = {
    "carries": 0, "nearby": 1, "carries_same_genotype": 2, "spans": 3,
    "contradicts": 4, "ends": 5, "absent": 6,
}


def unit_sort_key(ev: UnitEvidence) -> Tuple[int, str]:
    return (_UNIT_ORDER.get(ev.status, 9), ev.unit)


_NAME_RE = re.compile(re.escape(_SEP))


def split_region_name(name: str) -> Tuple[str, str, int]:
    asm, contig, start = _NAME_RE.split(name, maxsplit=2)
    return asm, contig, int(start)
