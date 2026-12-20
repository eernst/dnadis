"""Contig sets: an assignment of an assembly's contigs to lineage sets or haplotypes.

One FASTA can hold several close copies of each reference chromosome: two
lineage sets of one subgenome against a reference with one copy per
subgenome, or both haplotypes of one line.  Subgenome inference does not
split copies that close (``classifier.infer_query_subgenomes``), so every
copy would get one set and be scaffolded into one pseudomolecule.  A contig
set assignment (``--contig-sets``) replaces the inferred sets:

- ``FILE``: a TSV of contig and set label (``contig<TAB>set``; with a header
  line naming ``contig`` and ``set`` columns, those columns are read, so
  wider tables work too; an empty label, ``.``, ``NA``, ``none`` or
  ``unassigned`` puts a contig in no set);
- ``haplotypes``: the haplotype groups of the contig names
  (``--haplotype-pattern``, ``utils/haplotypes.py:haplotype_groups()``).

The names are those of the assembly's input FASTA.  An assembly scaffolded
from a broken or edited FASTA (``dnadis scaffold``) maps them through that
FASTA's AGP: an output sequence takes the set of its components when they
all share one.
"""
from __future__ import annotations

import csv
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

from dnadis.utils.logging_config import get_logger

logger = get_logger("contig_sets")

HAPLOTYPES = "haplotypes"
# Labels that put a contig in no set (compared in lower case): set tables
# often mark contigs left out of every set with a word rather than leaving
# the field empty.
NO_SET_LABELS = frozenset({"", ".", "na", "none", "unassigned"})


@dataclass
class ContigSets:
    """Set label per contig, and the labels in order (first seen first)."""

    of: Dict[str, str]
    labels: List[str]
    source: str = ""
    # Contigs listed in the source that are not in the assembly.
    missing: List[str] = field(default_factory=list)

    def get(self, contig: str) -> Optional[str]:
        return self.of.get(contig)

    def members(self, label: str) -> List[str]:
        return [c for c, s in self.of.items() if s == label]


def split_option(values: Optional[Sequence[str]]) -> Tuple[Optional[str], Dict[str, str]]:
    """``--contig-sets`` items as (value for every assembly, value per name).

    An item is ``NAME=VALUE`` or a bare ``VALUE``; VALUE is a file or
    ``haplotypes``.  Raises ValueError on two bare values or a name given twice.
    """
    default: Optional[str] = None
    per_name: Dict[str, str] = {}
    for item in values or []:
        item = str(item)
        name, sep, value = item.partition("=")
        if not sep:
            if default is not None and default != item:
                raise ValueError(f"--contig-sets: {default!r} and {item!r} both apply to "
                                 "every assembly; give NAME=... for each")
            default = item
            continue
        if not name or not value:
            raise ValueError(f"--contig-sets expects [NAME=]FILE or [NAME=]{HAPLOTYPES}, "
                             f"got {item!r}")
        if name in per_name and per_name[name] != value:
            raise ValueError(f"--contig-sets gives {name} twice ({per_name[name]}, {value})")
        per_name[name] = value
    return default, per_name


def check_option(values: Optional[Sequence[str]], names: Optional[Sequence[str]] = None) -> None:
    """Raise ValueError when the items do not parse, a NAME is not among
    *names* (when given), or a FILE does not exist."""
    default, per_name = split_option(values)
    if names is not None:
        unknown = sorted(set(per_name) - set(names))
        if unknown:
            raise ValueError(f"--contig-sets: no assembly {', '.join(unknown)} "
                             f"(assemblies: {', '.join(sorted(names))})")
    for value in [default, *per_name.values()]:
        if value is not None and value != HAPLOTYPES and not Path(value).is_file():
            raise ValueError(f"--contig-sets: {value}: no such file")


def spec_for(values: Optional[Sequence[str]], name: str) -> Optional[str]:
    """The ``--contig-sets`` value that applies to assembly *name*."""
    default, per_name = split_option(values)
    return per_name.get(name, default)


def read_tsv(path: Path) -> Tuple[Dict[str, str], List[str]]:
    """Contig -> set label, and the labels in order of first appearance.

    Lines starting with ``#`` and blank lines are skipped.  A first line with
    columns named ``contig`` and ``set`` is a header and selects those
    columns; otherwise the first two columns are read.  Rows with a label in
    :data:`NO_SET_LABELS` (empty, ``.``, ``NA``, ``none``, ``unassigned``; any
    case) put the contig in no set.  Raises ValueError for a
    contig given two labels or a row with fewer than two columns.
    """
    of: Dict[str, str] = {}
    labels: List[str] = []
    cols = (0, 1)
    first = True
    with open(path, newline="") as fh:
        for n, row in enumerate(csv.reader(fh, delimiter="\t"), 1):
            if not row or not "".join(row).strip() or row[0].startswith("#"):
                continue
            if first:
                first = False
                lower = [c.strip().lower() for c in row]
                if "contig" in lower and "set" in lower:
                    cols = (lower.index("contig"), lower.index("set"))
                    continue
            if len(row) <= max(cols):
                raise ValueError(f"{path}:{n}: expected contig and set columns")
            contig, label = row[cols[0]].strip(), row[cols[1]].strip()
            if not contig or label.lower() in NO_SET_LABELS:
                continue
            if contig in of and of[contig] != label:
                raise ValueError(f"{path}:{n}: {contig} is in sets {of[contig]} and {label}")
            of[contig] = label
            if label not in labels:
                labels.append(label)
    return of, labels


def lift_through_agp(of: Mapping[str, str], agp_path: Path) -> Dict[str, str]:
    """Set labels of an AGP's objects from those of its components.

    An object whose components all have one label takes it; one whose
    components have several labels, or none, gets none (logged).
    """
    from dnadis.hic.agp import Seg, read_agp

    agp = read_agp(Path(agp_path))
    out: Dict[str, str] = {}
    mixed: List[str] = []
    for obj, parts in agp.objects.items():
        labels = {of[p.comp] for p in parts if isinstance(p, Seg) and p.comp in of}
        if len(labels) == 1:
            out[obj] = labels.pop()
        elif len(labels) > 1:
            mixed.append(obj)
    if mixed:
        logger.warning(f"{agp_path}: {len(mixed)} sequence(s) join contigs of several "
                       f"sets and are in no set: {', '.join(mixed[:10])}"
                       + (" ..." if len(mixed) > 10 else ""))
    return out


def resolve(
    spec: Optional[str],
    lengths: Mapping[str, int],
    haplotype_pattern: str,
    agp: Optional[Path] = None,
) -> Optional[ContigSets]:
    """The contig sets of an assembly with sequences *lengths* (FASTA order).

    *spec* is the ``--contig-sets`` value for the assembly (None: no sets).
    *agp* maps input contigs (components) to the sequences of *lengths*
    (objects), for a FASTA made from the input by ``misjoin break`` or
    curation.  Returns None when the spec gives fewer than two sets on the
    assembly's sequences (logged), since one set separates nothing.
    """
    if not spec:
        return None
    if spec == HAPLOTYPES:
        from dnadis.utils.haplotypes import haplotype_groups

        source_lengths: Mapping[str, int] = lengths
        if agp is not None:
            # haplotypes come from the input names, the components of the AGP
            from dnadis.hic.agp import Seg, read_agp

            source_lengths = {}
            for parts in read_agp(Path(agp)).objects.values():
                for p in parts:
                    if isinstance(p, Seg):
                        source_lengths[p.comp] = max(source_lengths.get(p.comp, 0), p.cend)
        groups = haplotype_groups(source_lengths, haplotype_pattern)
        if not groups:
            logger.warning(f"--contig-sets {HAPLOTYPES}: contig names give fewer than two "
                           f"haplotypes holding >= 10% of the bp each (--haplotype-pattern "
                           f"{haplotype_pattern}); no contig sets")
            return None
        of = {c: f"h{g}" for g, names in groups.items() for c in names}
        labels = [f"h{g}" for g in groups]
        source = f"{HAPLOTYPES} ({haplotype_pattern})"
    else:
        of, labels = read_tsv(Path(spec))
        source = str(spec)
    missing: List[str] = []
    if agp is not None:
        of = lift_through_agp(of, Path(agp))
    else:
        missing = [c for c in of if c not in lengths]
    of = {c: s for c, s in of.items() if c in lengths}
    labels = [s for s in labels if s in set(of.values())]
    if len(labels) < 2:
        logger.warning(f"--contig-sets {source}: {len(labels)} set(s) on the assembly's "
                       "sequences; no contig sets")
        return None
    return ContigSets(of=of, labels=labels, source=source, missing=missing)


def log_summary(sets: ContigSets, lengths: Mapping[str, int]) -> None:
    total = sum(lengths.values()) or 1
    parts = []
    for label in sets.labels:
        names = sets.members(label)
        bp = sum(lengths.get(c, 0) for c in names)
        parts.append(f"{label} {len(names)} contigs, {bp / total:.1%} of bp")
    unlisted = [c for c in lengths if c not in sets.of]
    parts.append(f"no set {len(unlisted)} contigs")
    logger.info(f"Contig sets from {sets.source}: " + "; ".join(parts))
    if sets.missing:
        logger.warning(f"Contig sets: {len(sets.missing)} listed contig(s) not in the "
                       f"assembly: {', '.join(sets.missing[:10])}"
                       + (" ..." if len(sets.missing) > 10 else ""))
