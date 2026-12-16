"""AGP files: reading, composition down to leaf components, lifting positions,
joins, and curator edits between two AGPs of one sequence set.

Coordinates are 0-based, half-open throughout (AGP's 1-based closed ranges are
converted on reading).

AGPs chain when one's components are another's objects: ``pretext-to-asm``
writes an AGP whose components are pieces of YaHS scaffolds, while YaHS's AGP
has contigs as components.  ``resolve()`` expresses every object of one AGP as
a run of *leaf* segments (components that are not an object of another AGP
given, or that are named in *stop*) and gaps, so that

* positions on the leaves (a Hi-C BAM aligned to contigs) lift to the objects
  (``Lift``), and
* two AGPs of one sequence set compare as adjacencies of oriented leaf ends
  (``joins()``, ``curator_edits()``).
"""
from __future__ import annotations

import hashlib
from bisect import bisect_right
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Set, Tuple, Union

from dnadis.utils.logging_config import get_logger

logger = get_logger("hic")


@dataclass(frozen=True)
class Seg:
    """A component range [cstart, cend) of *comp* at object range [start, end)."""

    start: int
    end: int
    comp: str
    cstart: int
    cend: int
    strand: str          # + or -


@dataclass(frozen=True)
class Gap:
    start: int
    end: int
    gap_type: str = "scaffold"
    linkage: str = "yes"
    evidence: str = ""


Part = Union[Seg, Gap]


@dataclass
class Agp:
    """Objects of one AGP file, in file order, each a list of parts tiling it."""

    objects: Dict[str, List[Part]]
    path: Optional[Path] = None
    sha1: str = ""

    def length(self, obj: str) -> int:
        parts = self.objects[obj]
        return parts[-1].end if parts else 0

    def lengths(self) -> Dict[str, int]:
        return {o: self.length(o) for o in self.objects}


def file_sha1(path: Path) -> str:
    h = hashlib.sha1()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def read_agp(path: Path) -> Agp:
    """Read an AGP (v2.0/2.1).  Raises ValueError when an object's parts do
    not tile it from position 1 or a component range does not match its
    object range."""
    path = Path(path)
    objects: Dict[str, List[Part]] = {}
    with open(path) as fh:
        for n, ln in enumerate(fh, 1):
            if not ln.strip() or ln.startswith("#"):
                continue
            f = ln.rstrip("\n").split("\t")
            if len(f) < 8:
                raise ValueError(f"{path}:{n}: fewer than 8 AGP columns")
            obj, beg, end, kind = f[0], int(f[1]), int(f[2]), f[4]
            parts = objects.setdefault(obj, [])
            expect = parts[-1].end if parts else 0
            if beg - 1 != expect or end < beg:
                raise ValueError(f"{path}:{n}: {obj} part {beg}-{end} does not follow "
                                 f"position {expect}")
            if kind in ("N", "U"):
                ev = f[8] if len(f) > 8 else ""
                parts.append(Gap(beg - 1, end, f[6], f[7], ev))
            else:
                if len(f) < 9:
                    raise ValueError(f"{path}:{n}: component line without orientation")
                cb, ce = int(f[6]), int(f[7])
                if ce - cb != end - beg:
                    raise ValueError(f"{path}:{n}: {obj} part {beg}-{end} and component "
                                     f"{f[5]}:{cb}-{ce} differ in length")
                strand = "-" if f[8] == "-" else "+"
                parts.append(Seg(beg - 1, end, f[5], cb - 1, ce, strand))
    return Agp(objects, path, file_sha1(path))


def check_lengths(agp: Agp, lengths: Dict[str, int], what: str) -> None:
    """Raise ValueError unless *agp*'s objects are exactly the sequences of
    *lengths* (an input FASTA), at the same lengths."""
    mine = agp.lengths()
    missing = sorted(set(lengths) - set(mine))
    extra = sorted(set(mine) - set(lengths))
    wrong = sorted(o for o in set(mine) & set(lengths) if mine[o] != lengths[o])
    if missing or extra or wrong:
        bits = []
        if missing:
            bits.append(f"{len(missing)} sequences without an object ({', '.join(missing[:3])})")
        if extra:
            bits.append(f"{len(extra)} objects not in the FASTA ({', '.join(extra[:3])})")
        if wrong:
            o = wrong[0]
            bits.append(f"{len(wrong)} of other length ({o}: {mine[o]:,} vs {lengths[o]:,})")
        raise ValueError(f"{what} {agp.path} does not describe the input FASTA: "
                         + "; ".join(bits))


# ---------------------------------------------------------------------------
# Composition
# ---------------------------------------------------------------------------
def _clip(parts: Sequence[Part], lo: int, hi: int) -> List[Part]:
    """*parts* within object range [lo, hi), shifted so that lo is 0."""
    out: List[Part] = []
    for p in parts:
        a, b = max(lo, p.start), min(hi, p.end)
        if a >= b:
            continue
        if isinstance(p, Gap):
            out.append(Gap(a - lo, b - lo, p.gap_type, p.linkage, p.evidence))
        elif p.strand == "+":
            out.append(Seg(a - lo, b - lo, p.comp, p.cstart + a - p.start,
                           p.cstart + b - p.start, "+"))
        else:
            out.append(Seg(a - lo, b - lo, p.comp, p.cend - (b - p.start),
                           p.cend - (a - p.start), "-"))
    return out


def _flip(parts: Sequence[Part], length: int) -> List[Part]:
    out: List[Part] = []
    for p in reversed(parts):
        if isinstance(p, Gap):
            out.append(Gap(length - p.end, length - p.start, p.gap_type, p.linkage, p.evidence))
        else:
            out.append(Seg(length - p.end, length - p.start, p.comp, p.cstart, p.cend,
                           "-" if p.strand == "+" else "+"))
    return out


def _shift(parts: Sequence[Part], d: int) -> List[Part]:
    out: List[Part] = []
    for p in parts:
        if isinstance(p, Gap):
            out.append(Gap(p.start + d, p.end + d, p.gap_type, p.linkage, p.evidence))
        else:
            out.append(Seg(p.start + d, p.end + d, p.comp, p.cstart, p.cend, p.strand))
    return out


def merge_contiguous(parts: Sequence[Part]) -> List[Part]:
    """Join consecutive segments that continue one component on one strand
    (pieces of one component split only by the AGP layers)."""
    out: List[Part] = []
    for p in parts:
        q = out[-1] if out else None
        if (isinstance(p, Seg) and isinstance(q, Seg) and q.comp == p.comp
                and q.strand == p.strand and q.end == p.start
                and ((p.strand == "+" and q.cend == p.cstart)
                     or (p.strand == "-" and p.cend == q.cstart))):
            out[-1] = Seg(q.start, p.end, p.comp, min(q.cstart, p.cstart),
                          max(q.cend, p.cend), p.strand)
        else:
            out.append(p)
    return out


def resolve(agp: Agp, lower: Sequence[Agp] = (),
            stop: Optional[Set[str]] = None) -> Dict[str, List[Part]]:
    """Every object of *agp* as leaf segments and gaps: a component that is an
    object of an AGP in *lower* (and not in *stop*) is replaced by that
    object's parts over the component range, recursively.

    An object may share its name with a component of its own: pretext-to-asm
    keeps the YaHS name for a scaffold the curator left alone, so a curated
    object ``scaffold_7`` has component ``scaffold_7``, the YaHS object.  So
    objects are told apart by their AGP (*agp* is level 0, ``lower[i]`` level
    i + 1), and a component is taken from the first AGP below its own that
    has it, else from any AGP not already on the path; only a name that
    returns to an object already being expanded is a cycle."""
    stop = stop or set()
    table: Dict[str, List[Tuple[int, List[Part]]]] = {}
    for level, a in enumerate(lower, 1):
        for obj, parts in a.objects.items():
            table.setdefault(obj, []).append((level, parts))
    memo: Dict[Tuple[int, str], List[Part]] = {}

    def pick(comp: str, level: int, seen: Tuple[Tuple[int, str], ...]):
        cands = table[comp]
        for lv, parts in cands:
            if lv > level:
                return lv, parts
        for lv, parts in cands:
            if (lv, comp) not in seen:
                return lv, parts
        raise ValueError(f"AGP objects form a cycle through {comp}")

    def expand(parts: Sequence[Part], level: int,
               seen: Tuple[Tuple[int, str], ...]) -> List[Part]:
        out: List[Part] = []
        for p in parts:
            if isinstance(p, Gap) or p.comp not in table or p.comp in stop:
                out.append(p)
                continue
            lv, sub_parts = pick(p.comp, level, seen)
            key = (lv, p.comp)
            if key in seen:
                raise ValueError(f"AGP objects form a cycle through {p.comp}")
            if key not in memo:
                memo[key] = expand(sub_parts, lv, seen + (key,))
            sub = _clip(memo[key], p.cstart, p.cend)
            if p.strand == "-":
                sub = _flip(sub, p.cend - p.cstart)
            out.extend(_shift(sub, p.start))
        return out

    return {obj: merge_contiguous(expand(parts, 0, ((0, obj),)))
            for obj, parts in agp.objects.items()}


def compose(agp: Agp, lower: Dict[str, List[Part]]) -> Dict[str, List[Part]]:
    """Every object of *agp* with each component that is an object of *lower*
    (already resolved) replaced by its parts over the component range: one
    level, so an object may keep the name of its component (a break AGP's
    unbroken contigs)."""
    out: Dict[str, List[Part]] = {}
    for obj, parts in agp.objects.items():
        res: List[Part] = []
        for p in parts:
            if isinstance(p, Gap) or p.comp not in lower:
                res.append(p)
                continue
            sub = _clip(lower[p.comp], p.cstart, p.cend)
            if p.strand == "-":
                sub = _flip(sub, p.cend - p.cstart)
            res.extend(_shift(sub, p.start))
        out[obj] = merge_contiguous(res)
    return out


def leaves(resolved: Dict[str, List[Part]]) -> Set[str]:
    return {p.comp for parts in resolved.values() for p in parts if isinstance(p, Seg)}


# ---------------------------------------------------------------------------
# Lifting leaf positions to objects
# ---------------------------------------------------------------------------
class Lift:
    """Maps positions on leaf sequences (e.g. a Hi-C BAM's references) to
    (object index, object position).

    *refs*: leaf name -> length (the BAM's references, in its order);
    *objects*: object names (the input FASTA's sequences); *resolved*: the
    objects as parts (``resolve()`` with ``stop`` = the refs), or None when
    the refs are the objects themselves.  In that case *lengths* (object ->
    length) keeps a reference whose length differs from its object's out:
    its positions would run past the object's end.
    """

    def __init__(self, refs: Dict[str, int], objects: Sequence[str],
                 resolved: Optional[Dict[str, List[Part]]] = None,
                 lengths: Optional[Dict[str, int]] = None):
        import numpy as np

        self.objects = list(objects)
        obj_idx = {o: i for i, o in enumerate(self.objects)}
        self.ref_names = list(refs)
        ref_idx = {r: i for i, r in enumerate(self.ref_names)}
        offsets = np.zeros(len(self.ref_names) + 1, dtype=np.int64)
        offsets[1:] = np.cumsum([refs[r] for r in self.ref_names])
        self.offsets = offsets
        rows = []      # key start, key end, object index, object start, strand
        if resolved is None:
            for r, i in ref_idx.items():
                if r in obj_idx and (lengths is None or lengths.get(r) == refs[r]):
                    rows.append((offsets[i], offsets[i + 1], obj_idx[r], 0, 1))
        else:
            for obj, parts in resolved.items():
                if obj not in obj_idx:
                    continue
                for p in parts:
                    if isinstance(p, Seg) and p.comp in ref_idx:
                        i = ref_idx[p.comp]
                        if p.cend > refs[p.comp]:
                            raise ValueError(f"AGP component {p.comp}:{p.cstart + 1}-{p.cend} "
                                             f"lies beyond its length ({refs[p.comp]:,})")
                        rows.append((offsets[i] + p.cstart, offsets[i] + p.cend,
                                     obj_idx[obj], p.start, 1 if p.strand == "+" else -1))
        rows.sort()
        kept = []
        for r in rows:
            if kept and r[0] < kept[-1][1]:
                logger.warning("A leaf range is placed in two objects; positions in it lift "
                               "to the first only")
                continue
            kept.append(r)
        arr = np.array(kept, dtype=np.int64).reshape(-1, 5)
        self.kstart, self.kend = arr[:, 0], arr[:, 1]
        self.kobj, self.kostart, self.kstrand = arr[:, 2], arr[:, 3], arr[:, 4]
        self.covered = sorted({self.ref_names[int(np.searchsorted(offsets, k, "right") - 1)]
                               for k in self.kstart})

    def lift(self, ref_ids, pos):
        """(object indexes, object positions) for arrays of reference indexes
        and 0-based positions; -1 where a position is in no object."""
        import numpy as np

        key = self.offsets[ref_ids] + pos
        if not len(self.kstart):
            none = np.full(len(key), -1, dtype=np.int64)
            return none, none.copy()
        i = np.searchsorted(self.kstart, key, side="right") - 1
        ok = (i >= 0)
        i = np.where(ok, i, 0)
        ok &= key < self.kend[i]
        d = key - self.kstart[i]
        opos = np.where(self.kstrand[i] > 0, self.kostart[i] + d,
                        self.kostart[i] + (self.kend[i] - self.kstart[i]) - 1 - d)
        return np.where(ok, self.kobj[i], -1), np.where(ok, opos, -1)


# ---------------------------------------------------------------------------
# Joins and curator edits
# ---------------------------------------------------------------------------
End = Tuple[str, int, str]   # (leaf, boundary position, 5 | 3)


def _exit(s: Seg) -> End:
    return (s.comp, s.cend, "3") if s.strand == "+" else (s.comp, s.cstart, "5")


def _entry(s: Seg) -> End:
    return (s.comp, s.cstart, "5") if s.strand == "+" else (s.comp, s.cend, "3")


@dataclass
class Join:
    """A boundary between two consecutive leaf segments of an object: the
    object range between them ([start, end), empty without a gap), the
    oriented leaf ends on each side, and the gap line(s) there."""

    obj: str
    start: int
    end: int
    left: End
    right: End
    gaps: List[Gap] = field(default_factory=list)

    @property
    def pos(self) -> int:
        return (self.start + self.end) // 2

    @property
    def gap_type(self) -> str:
        return self.gaps[0].gap_type if self.gaps else ""

    @property
    def evidence(self) -> str:
        return ";".join(dict.fromkeys(g.evidence for g in self.gaps if g.evidence))


def joins(resolved: Dict[str, List[Part]]) -> List[Join]:
    out: List[Join] = []
    for obj, parts in resolved.items():
        prev: Optional[Seg] = None
        gaps: List[Gap] = []
        for p in parts:
            if isinstance(p, Gap):
                if prev is not None:
                    gaps.append(p)
                continue
            if prev is not None:
                out.append(Join(obj, prev.end, p.start, _exit(prev), _entry(p), gaps))
            prev, gaps = p, []
    return out


def _near(a: End, b: End, tol: int) -> bool:
    return a[0] == b[0] and a[2] == b[2] and abs(a[1] - b[1]) <= tol


def same_adjacency(a: Join, b: Join, tol: int) -> bool:
    return ((_near(a.left, b.left, tol) and _near(a.right, b.right, tol))
            or (_near(a.left, b.right, tol) and _near(a.right, b.left, tol)))


@dataclass
class AgpEdit:
    """A curator join (an input join absent from the baseline) or a curator
    break (a baseline join absent from the input, or a cut inside a baseline
    segment).  *where* lists (input object, position) for each input end the
    edit concerns; *start*/*end* is the input range of a join's gap."""

    kind: str                  # curator_join | curator_break
    where: List[Tuple[str, int]]
    leaf_ends: List[End]
    snapped: str = ""          # curator_break: baseline_join | inside_segment
    start: Optional[int] = None
    end: Optional[int] = None
    obj: str = ""


def _seg_ends(resolved: Dict[str, List[Part]]) -> List[Tuple[End, str, int]]:
    """Every segment end: (leaf end, object, object position)."""
    out = []
    for obj, parts in resolved.items():
        for p in parts:
            if isinstance(p, Seg):
                out.append((_entry(p), obj, p.start))
                out.append((_exit(p), obj, p.end))
    return out


def curator_edits(inp: Dict[str, List[Part]], base: Dict[str, List[Part]],
                  tol: int) -> List[AgpEdit]:
    """Curator joins and breaks of *inp* relative to *base* (both resolved to
    the same leaves).  Leaf coordinates match within *tol* (PretextView cuts
    at map resolution; ``pretext-to-asm`` moves cuts to nearby gaps)."""
    ji, jb = joins(inp), joins(base)
    by_leaf_b: Dict[str, List[Join]] = {}
    for j in jb:
        by_leaf_b.setdefault(j.left[0], []).append(j)
        by_leaf_b.setdefault(j.right[0], []).append(j)
    by_leaf_i: Dict[str, List[Join]] = {}
    for j in ji:
        by_leaf_i.setdefault(j.left[0], []).append(j)
        by_leaf_i.setdefault(j.right[0], []).append(j)
    edits: List[AgpEdit] = []
    for j in ji:
        if not any(same_adjacency(j, b, tol) for b in by_leaf_b.get(j.left[0], [])):
            edits.append(AgpEdit("curator_join", [(j.obj, j.start), (j.obj, j.end)],
                                 [j.left, j.right], start=j.start, end=j.end, obj=j.obj))
    in_ends = _seg_ends(inp)
    for b in jb:
        if any(same_adjacency(b, j, tol) for j in by_leaf_i.get(b.left[0], [])):
            continue
        where = [(o, x) for e, o, x in in_ends
                 if _near(e, b.left, tol) or _near(e, b.right, tol)]
        edits.append(AgpEdit("curator_break", where, [b.left, b.right], "baseline_join"))
    # cuts inside baseline segments: input segment ends at no baseline segment end
    base_ends = [e for e, _, _ in _seg_ends(base)]
    by_leaf_e: Dict[str, List[End]] = {}
    for e in base_ends:
        by_leaf_e.setdefault(e[0], []).append(e)
    cuts: Dict[Tuple[str, int], List[Tuple[End, str, int]]] = {}
    for e, o, x in in_ends:
        if any(_near(e, f, tol) for f in by_leaf_e.get(e[0], [])):
            continue
        # the two input ends of one cut share the leaf position
        key = next((k for k in cuts if k[0] == e[0] and abs(k[1] - e[1]) <= tol), (e[0], e[1]))
        cuts.setdefault(key, []).append((e, o, x))
    for (leaf, pos), ends in sorted(cuts.items()):
        # a cut within tol of a baseline segment end (either side) is that
        # baseline join cut a little off it: snapped to it
        near = any(f[0] == leaf and abs(f[1] - pos) <= tol for f in by_leaf_e.get(leaf, []))
        edits.append(AgpEdit("curator_break", [(o, x) for _, o, x in ends],
                             [e for e, _, _ in ends],
                             "baseline_join" if near else "inside_segment"))
    return edits


def curator_join_ranges(edits: Iterable[AgpEdit]) -> Dict[str, List[Tuple[int, int]]]:
    """Input object -> ranges of curator joins."""
    out: Dict[str, List[Tuple[int, int]]] = {}
    for e in edits:
        if e.kind == "curator_join":
            out.setdefault(e.obj, []).append((e.start, e.end))
    return out


def write_edits(edits: Sequence[AgpEdit], path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".tmp")
    with tmp.open("w") as fh:
        fh.write("kind\tinput_ends\tinput_gap\tleaf_ends\tsnapped\n")
        for e in edits:
            where = ";".join(f"{o}:{x}" for o, x in e.where)
            gap = f"{e.obj}:{e.start}-{e.end}" if e.start is not None else ""
            leaf = ";".join(f"{l}:{p}:{s}" for l, p, s in e.leaf_ends)
            fh.write(f"{e.kind}\t{where}\t{gap}\t{leaf}\t{e.snapped}\n")
    tmp.replace(path)


def segment_index(resolved: Dict[str, List[Part]]):
    """obj -> sorted segment starts and segments, for ``bisect`` lookups."""
    out = {}
    for obj, parts in resolved.items():
        segs = [p for p in parts if isinstance(p, Seg)]
        out[obj] = ([s.start for s in segs], segs)
    return out


def segment_at(index, obj: str, pos: int) -> Optional[Seg]:
    starts, segs = index.get(obj, ([], []))
    i = bisect_right(starts, pos) - 1
    if i >= 0 and segs[i].start <= pos < segs[i].end:
        return segs[i]
    return None
