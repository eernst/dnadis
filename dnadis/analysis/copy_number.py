"""Single-copy read depth and collapsed copies.

An assembler that treats two copies of a chromosome as alleles (homeologs or
haplotypes a percent or so apart) can keep only one of them in the primary
contigs.  The copy it keeps then carries the reads of both: it sits at about
twice the depth of the chromosomes assembled once, and the assembly looks
complete for that chromosome although one copy is missing.

The depth of one copy is not the median over chromosome contigs: when about
half the chromosome sequence is collapsed, that median falls on the collapsed
group or between the groups.  :func:`single_copy_depth` takes the lowest
group of chromosome-contig depths instead.  :func:`collapsed_bp` then counts,
per contig, the sequence in bins at ``COLLAPSED_MIN_RATIO`` or more of that
depth.  Collapsed repeats (rDNA arrays, satellites, transposon families) count
too, and so do stretches where two haplotypes are identical and both map to
the one assembled; a copy of a chromosome is called collapsed only when at
least ``COLLAPSED_COPY_FRAC`` of its length is.
"""
from __future__ import annotations

import gzip
import re
import math
import statistics
from pathlib import Path
from collections import defaultdict
from typing import TYPE_CHECKING, Dict, Iterable, List, Optional, Set, Tuple

from dnadis.utils.logging_config import get_logger
from dnadis.utils.reference_utils import is_nuclear_chromosome, is_sex_chromosome

if TYPE_CHECKING:
    from dnadis.models import ContigClassification

logger = get_logger("copy_number")

# Contig depths split into separate groups where consecutive depths (sorted)
# differ by more than this in log2 (about 1.3-fold).  Copies at 1x and 2x are
# a log2 step of 1 apart; depth medians of one group differ by a few percent.
BASELINE_GROUP_LOG2 = 0.4
# The single-copy group is the lowest one holding at least this share of the
# contig bp, so a few half-depth haplotype contigs do not set it.
BASELINE_MIN_SHARE = 0.25
# Depth bins (median of the depth windows in each) are collapsed at this
# multiple of single-copy depth or above.
COLLAPSED_MIN_RATIO = 1.5
COLLAPSED_BIN_BP = 10_000
# A copy of a chromosome is collapsed when this fraction of its length is in
# collapsed bins.  Collapsed copies reach 0.5-0.95; single copies stayed at or
# below 0.34 in 25 assemblies of one species.
COLLAPSED_COPY_FRAC = 0.5


def depth_groups(depths: Iterable[Tuple[float, int]]) -> List[List[Tuple[float, int]]]:
    """(depth, bp) pairs, sorted by depth and split at log2 steps > BASELINE_GROUP_LOG2."""
    pairs = sorted((d, n) for d, n in depths if d and d > 0 and n > 0)
    groups: List[List[Tuple[float, int]]] = []
    for d, n in pairs:
        if not groups or math.log2(d / groups[-1][-1][0]) > BASELINE_GROUP_LOG2:
            groups.append([])
        groups[-1].append((d, n))
    return groups


def single_copy_depth(depths: Iterable[Tuple[float, int]]) -> Optional[float]:
    """Median depth of the lowest group holding >= BASELINE_MIN_SHARE of the bp.

    ``depths`` are (median depth, length) of the chromosome contigs.  With one
    group (no collapsed copies) this is the median of all of them.  None when
    no contig has depth.
    """
    groups = depth_groups(depths)
    total = sum(n for g in groups for _, n in g)
    for g in groups:
        if sum(n for _, n in g) >= BASELINE_MIN_SHARE * total:
            return statistics.median(d for d, _ in g)
    return None


def collapsed_bp(
    regions_bed: Path,
    single_depth: float,
    contigs: Optional[Set[str]] = None,
    min_ratio: float = COLLAPSED_MIN_RATIO,
    bin_bp: int = COLLAPSED_BIN_BP,
) -> Dict[str, int]:
    """Per contig, bp in bins whose median window depth is >= min_ratio x single_depth.

    ``regions_bed`` is mosdepth's ``regions.bed.gz`` (windows sorted by
    position within each contig).  Windows are binned by ``start // bin_bp``;
    a bin's bp are the bp of its windows.  Contigs with no collapsed bin get 0;
    ``contigs`` limits the contigs read (all when None).
    """
    out: Dict[str, int] = {}
    threshold = min_ratio * single_depth

    def flush(contig: Optional[str], depths: List[float], bp: int) -> None:
        if contig is None or not depths:
            return
        out.setdefault(contig, 0)
        if statistics.median(depths) >= threshold:
            out[contig] += bp

    cur: Optional[str] = None
    cur_bin = -1
    depths: List[float] = []
    bp = 0
    with gzip.open(regions_bed, "rt") as fh:
        for line in fh:
            parts = line.split("\t")
            if len(parts) < 4:
                continue
            contig = parts[0]
            if contigs is not None and contig not in contigs:
                continue
            start, end, depth = int(parts[1]), int(parts[2]), float(parts[3])
            b = start // bin_bp
            if contig != cur or b != cur_bin:
                flush(cur, depths, bp)
                cur, cur_bin, depths, bp = contig, b, [], 0
            depths.append(depth)
            bp += end - start
    flush(cur, depths, bp)
    return out


def _chrom_sort_key(ref_id: str) -> Tuple[int, str]:
    """chr2A before chr10A."""
    m = re.match(r"\D*(\d+)(.*)", ref_id)
    return (int(m.group(1)), m.group(2)) if m else (1 << 30, ref_id)


def copy_groups(
    anchors: List["ContigClassification"],
) -> Dict[Optional[int], List["ContigClassification"]]:
    """One chromosome's chrom_assigned contigs grouped into copies by ref_copy.

    Contigs without a ref_copy are left out unless none has one; then they
    are taken as one copy.
    """
    copies: Dict[Optional[int], List["ContigClassification"]] = defaultdict(list)
    placed = [c for c in anchors if c.ref_copy is not None]
    for c in placed or anchors:
        copies[c.ref_copy].append(c)
    return copies


def n_collapsed_copies(anchors: List["ContigClassification"]) -> int:
    """Copies of one chromosome with >= COLLAPSED_COPY_FRAC of their length collapsed.

    Each such copy holds two or more copies of the chromosome assembled as
    one.  0 without read depth (collapsed_bp None).
    """
    n = 0
    for members in copy_groups(anchors).values():
        length = sum(c.contig_len for c in members)
        collapsed = sum(c.collapsed_bp or 0 for c in members)
        if length and collapsed >= COLLAPSED_COPY_FRAC * length:
            n += 1
    return n


def annotate_copy_number(
    classifications: List["ContigClassification"],
    regions_bed: Optional[Path],
) -> Optional[float]:
    """Set depth_ratio and collapsed_bp on every contig with read depth.

    Single-copy depth comes from the chromosome-scale chrom_assigned contigs
    (all chrom_assigned when none is chromosome-scale).  collapsed_bp needs
    mosdepth's window depths (``regions_bed``); without them it stays None.
    Logs the depth groups when there is more than one, the chromosome
    sequence at collapsed depth, and warns naming the chromosomes with a
    collapsed copy.  Returns single-copy depth, or None.
    """
    chrom_assigned = [c for c in classifications
                      if c.classification == "chrom_assigned" and c.depth_median]
    # Sex chromosomes are left out: in the heterogametic sex both are at half
    # autosomal depth, and large ones would make the lowest group.
    autosomal = [c for c in chrom_assigned
                 if not is_sex_chromosome(c.assigned_ref_id or "")] or chrom_assigned
    depths = [(c.depth_median, c.contig_len) for c in autosomal if c.is_chromosome_scale]
    if not depths:
        depths = [(c.depth_median, c.contig_len) for c in autosomal]
    baseline = single_copy_depth(depths)
    if not baseline:
        return None
    groups = depth_groups(depths)
    if len(groups) > 1:
        medians = [statistics.median(d for d, _ in g) for g in groups]
        rank = medians.index(baseline) + 1
        logger.info(
            f"Single-copy depth {baseline:.1f}x: group {rank} of {len(groups)} of chromosome "
            f"contig depths ({', '.join(f'{m:.1f}x' for m in medians)}), the lowest holding "
            f">= {BASELINE_MIN_SHARE:.0%} of their bp"
        )
    for clf in classifications:
        if clf.depth_median is not None:
            clf.depth_ratio = clf.depth_median / baseline
    if regions_bed is None or not regions_bed.exists():
        return baseline

    collapsed = collapsed_bp(regions_bed, baseline)
    for clf in classifications:
        if clf.depth_median is not None:
            clf.collapsed_bp = collapsed.get(clf.original_name, 0)
    chrom = [c for c in classifications
             if c.classification in ("chrom_assigned", "chrom_fragment")]
    chrom_bp = sum(c.contig_len for c in chrom)
    if chrom_bp:
        chrom_collapsed = sum(c.collapsed_bp or 0 for c in chrom)
        logger.info(
            f"{chrom_collapsed / 1e6:.1f} Mb ({chrom_collapsed / chrom_bp:.1%}) of chromosome "
            f"sequence at >= {COLLAPSED_MIN_RATIO}x single-copy depth"
        )
    by_ref: Dict[str, List["ContigClassification"]] = defaultdict(list)
    for c in chrom:
        if (c.classification == "chrom_assigned" and c.assigned_ref_id
                and is_nuclear_chromosome(c.assigned_ref_id)):
            by_ref[c.assigned_ref_id].append(c)
    collapsed_refs = {r: n for r in sorted(by_ref, key=_chrom_sort_key)
                      if (n := n_collapsed_copies(by_ref[r]))}
    if collapsed_refs:
        logger.warning(
            f"{sum(collapsed_refs.values())} chromosome copies on {len(collapsed_refs)} "
            f"reference chromosomes are collapsed ({COLLAPSED_COPY_FRAC:.0%} or more at >= "
            f"{COLLAPSED_MIN_RATIO}x "
            "single-copy depth): copies assembled as one, or amplified sequence. "
            + ", ".join(collapsed_refs)
        )
    return baseline
