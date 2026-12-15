#!/usr/bin/env python3
"""Copy classes of contigs that are not chromosomes, and INSDC roles.

``classify_all_contigs()`` leaves contigs that duplicate assembled
chromosomes as ``chrom_debris`` and contigs without a chromosome placement as
``debris`` or ``unclassified``.  Once read depth and the own-assembly copy
evidence (``redundancy_*``, ``target_depth_ratio``, the pooled read support at
the bases where the copies differ) are attached, :func:`apply_copy_classes`
replaces those interim classes:

- copies become ``haplotypic_duplication``, ``false_duplication``,
  ``extra_copy`` or ``redundant`` (:func:`dnadis.detection.redundancy.classify_copy`);
- other contigs become ``unplaced``;
- a ``chrom_fragment`` (unique placement on the reference) changes only when
  it is a haplotypic or false duplication, and becomes a haplotypic
  duplication only of a contig assigned to its own reference chromosome.
"""
from __future__ import annotations

from collections import Counter
from typing import Dict, Iterable, Optional

from dnadis.detection.redundancy import (
    HAPLOTYPIC_MAX_DEPTH_SUM,
    HAPLOTYPIC_MIN_IDENTITY,
    SiteSupport,
    classify_copy,
)

INTERIM_CLASSES = frozenset({"chrom_debris", "debris", "unclassified"})
COPY_CLASSES = ("haplotypic_duplication", "false_duplication", "extra_copy", "redundant")
REMOVED_COPY_CLASSES = frozenset({"haplotypic_duplication", "false_duplication"})

# INSDC assembly roles (ENA chromosome / unlocalised lists; ToL curation
# removes haplotypic and false duplications and contamination).
INSDC_ROLES = ("chromosome", "unlocalized", "unplaced", "organelle", "removed")
_REMOVED = frozenset({"haplotypic_duplication", "false_duplication", "cobiont",
                      "organelle_fragment"})


def insdc_role(classification: str, is_chromosome_scale: bool = True) -> str:
    """INSDC role of a contig class.

    ``chrom_assigned`` is a chromosome when chromosome-scale, otherwise (a
    piece of a split copy) unlocalized on it, as is a ``chrom_fragment``.
    Complete and partial-set organelles are organelles.  Haplotypic and false
    duplications, cobionts and organelle fragments (organelle sequence outside
    the organelle genome) are removed.  Everything else is unplaced.
    """
    if classification == "chrom_assigned":
        return "chromosome" if is_chromosome_scale else "unlocalized"
    if classification == "chrom_fragment":
        return "unlocalized"
    if classification in ("organelle_complete", "organelle_partial"):
        return "organelle"
    if classification in _REMOVED:
        return "removed"
    return "unplaced"


def copy_hosts(classifications: Iterable) -> Dict[str, object]:
    """Per contig (input name), the chromosome contig named in its
    ``redundancy_target`` (that contig's new name)."""
    clfs = list(classifications)
    by_name = {c.new_name or c.original_name: c for c in clfs}
    out: Dict[str, object] = {}
    for c in clfs:
        host = by_name.get(c.redundancy_target or "")
        if host is not None:
            out[c.original_name] = host
    return out


def host_depth_ratios(classifications: Iterable) -> Dict[str, Optional[float]]:
    """Per contig (input name), the ``depth_ratio`` of the chromosome contig
    named in its ``redundancy_target`` (that contig's new name)."""
    return {name: host.depth_ratio for name, host in copy_hosts(classifications).items()}


def apply_copy_classes(
    classifications: Iterable,
    support: Optional[Dict[str, SiteSupport]] = None,
    has_depth: bool = False,
    min_identity: float = HAPLOTYPIC_MIN_IDENTITY,
    max_depth_sum: float = HAPLOTYPIC_MAX_DEPTH_SUM,
) -> Counter:
    """Replace the interim classes; returns (old, new) class transition counts."""
    support = support or {}
    classifications = list(classifications)
    hosts = copy_hosts(classifications)
    moves: Counter = Counter()
    for clf in classifications:
        src = clf.classification
        if src not in INTERIM_CLASSES and src != "chrom_fragment":
            continue
        sup = support.get(clf.original_name)
        host = hosts.get(clf.original_name)
        if sup is not None:
            clf.copy_sites = sup.as_text()
            clf.copy_verdict = sup.verdict
        cls = classify_copy(
            clf.redundancy_cov, clf.redundancy_identity,
            clf.depth_ratio, clf.target_depth_ratio,
            verdict=sup.verdict if sup is not None else None,
            min_identity=min_identity, max_depth_sum=max_depth_sum,
            has_depth=has_depth,
            host_depth_ratio=host.depth_ratio if host is not None else None,
        )
        if (cls == "haplotypic_duplication" and src == "chrom_fragment"
                and (host is None or host.assigned_ref_id != clf.assigned_ref_id)):
            # Half-depth single-copy loci of two chromosomes (gametologs in
            # the heterogametic sex, paralogs) also add up to one chromosomal
            # depth and look allelic in the pooled reads; a fragment placed
            # on another reference chromosome than its copy is kept.
            cls = "extra_copy"
        if src == "chrom_fragment":
            new = cls if cls in REMOVED_COPY_CLASSES else src
        elif src == "chrom_debris":
            # A duplicate by the phase-6 alignment, without one window that
            # covers it (split across targets or windows).
            new = cls or "redundant"
        else:
            new = cls or "unplaced"
        if new != src:
            clf.classification = new
            # Confidence of a copy class: high when the reads at the
            # substitutions decided it, medium on depth alone, low without
            # read depth.  Unplaced keeps the interim class's confidence.
            if new in ("haplotypic_duplication", "false_duplication"):
                clf.classification_confidence = (
                    "high" if clf.copy_verdict
                    else "medium" if has_depth and clf.depth_ratio is not None
                    else "low")
            elif new == "extra_copy":
                clf.classification_confidence = "medium"
            elif new == "redundant":
                clf.classification_confidence = "low"
        moves[(src, new)] += 1
    return moves
