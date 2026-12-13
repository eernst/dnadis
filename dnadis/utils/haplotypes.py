"""Haplotype groups of an assembly that holds both haplotypes in one FASTA.

hifiasm names the contigs of each haplotype ``h1tg…``/``h2tg…``; a FASTA
joining both haplotypes keeps those names.  Reads aligned to such a FASTA
split between the two haplotypes and align with MAPQ 0 wherever the
haplotypes are nearly identical, so the read evidence is taken from reads
aligned to each haplotype separately (``read_depth.align_haplotypes()``).
"""
from __future__ import annotations

import re
from typing import Dict, List, Mapping, Optional

DEFAULT_HAPLOTYPE_PATTERN = r"^h(\d+)tg"
# Each group holds at least this share of the assembly's bp: names of one
# haplotype that a primary or purged assembly can carry are not a split.
MIN_GROUP_FRACTION = 0.10


def compile_haplotype_pattern(pattern: str) -> re.Pattern:
    """The pattern as a regex with exactly one capture group (ValueError otherwise)."""
    try:
        rx = re.compile(pattern)
    except re.error as e:
        raise ValueError(f"invalid haplotype pattern {pattern!r}: {e}") from e
    if rx.groups != 1:
        raise ValueError(f"haplotype pattern {pattern!r} needs exactly one capture group "
                         f"(the haplotype label), has {rx.groups}")
    return rx


def haplotype_groups(
    lengths: Mapping[str, int],
    pattern: str = DEFAULT_HAPLOTYPE_PATTERN,
    min_fraction: float = MIN_GROUP_FRACTION,
) -> Optional[Dict[str, List[str]]]:
    """Contigs per haplotype label, or None when the assembly is not split.

    *lengths* maps contig names to lengths (in FASTA order).  A contig's
    label is the pattern's capture group (searched in the name).  Groups are
    returned only when at least two labels each hold ``min_fraction`` of the
    assembly's bp; contigs that match no label are left out of every group.
    Groups are ordered by label (numerically when the labels are numbers).
    """
    rx = compile_haplotype_pattern(pattern)
    groups: Dict[str, List[str]] = {}
    for name in lengths:
        m = rx.search(name)
        if m is not None:
            groups.setdefault(m.group(1), []).append(name)
    total = sum(lengths.values())
    if total <= 0:
        return None
    big = {g: names for g, names in groups.items()
           if sum(lengths[n] for n in names) >= min_fraction * total}
    if len(big) < 2:
        return None
    # Contigs of small groups count as unmatched (aligned with every group).
    return {g: big[g] for g in sorted(big, key=_label_key)}


def unmatched_contigs(lengths: Mapping[str, int], groups: Mapping[str, List[str]]) -> List[str]:
    """Contigs in no group, in FASTA order."""
    grouped = {n for names in groups.values() for n in names}
    return [n for n in lengths if n not in grouped]


def _label_key(label: str):
    return (0, int(label), "") if label.isdigit() else (1, 0, label)
