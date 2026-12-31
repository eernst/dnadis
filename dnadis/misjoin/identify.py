"""``dnadis misjoin identify``: candidate breaks from dnadis outputs.

Per target assembly:

1. Junctions: switches between reference chromosomes along a contig, and
   switches between two copies of one chromosome (a reference stretch that
   occurs twice along the contig), from ``<asm>.macro_blocks.tsv``
   (``junctions.py``; ``junction_type`` ``chromosome_switch`` or
   ``copy_switch``); with Hi-C, also drops of cis contacts inside a contig
   (``drops.py``; ``hic_drop``, called apart from the others).
2. Sister evidence (when the results folder, or ``--sister-results``, holds
   other assemblies): the junction neighbourhoods are aligned against every
   other assembly's chromosome contigs (``sisters.py``).
3. Read evidence (optional, ``--bam``): split-read clusters and spanning
   reads at each break (``reads.py``).
4. A call per junction and one output row per break.

Calls (``call`` column) and the default ``action``:

``misjoin`` (break)
    No sister unit carries the join and at least ``min_contradict`` units
    contradict it.
``repeat_misjoin`` (break)
    As ``misjoin``, where the sequence at the junction is shared by both
    sides (their sister chains overlap) or is, or borders, a repeat with
    ``repeat_min_copies`` or more copies per sister.  Two rows, one per edge
    of that segment: a swap through a repeat needs both edges broken.
``insertion`` (review)
    Sisters run straight across the other side's (short) run: a segment
    present here and absent from the sisters at this place.
``sister_supported`` (keep)
    At least one sister unit of another genotype carries the same join (or
    holds both sides near each other on one contig): a
    structural variant shared with that sister (or a segment placed
    differently by the reference's lineage), not a misjoin.
``genotype_specific`` (review)
    No unit of another genotype carries the join, ``min_genotype_carriers``
    or more units of the same genotype do, and none of the same genotype
    contradicts it.  Assemblies of one genotype are not independent tests
    (built from the same reads, or one derived from another's contigs), but
    when all of them agree the join may be a structural variant of that
    genotype; when one of them contradicts it, it is called on the
    contradicting units as usual.  A same-genotype unit whose contigs
    hold other sequence beyond one flank only does not contradict when its
    chain on the other side stops ``min_extend`` or more short of the
    closest other sisters' (flag ``same_genotype_lacks_sequence``): one that
    did not assemble a copy of a duplicated segment matches a flank to
    another copy, and its contig on the other side starts where the missing
    copy ends.  The primary and haplotype contigs of one hifiasm run are not
    sisters of each other (``derived``).
``unresolved`` (review)
    Sisters neither carry nor contradict the join often enough.
``reference_only`` (review)
    No sister evidence: the reference alone cannot tell a misjoin from a
    structural variant, or from a segment whose location differs between
    the reference's lineage and the assembly's.
``hic_only`` (review)
    A ``hic_drop`` candidate without sister evidence.

A telomere repeat array of ``telomere_min_bp`` or more near the break whose
chromosome end faces the break (``telomere_side``) means a chromosome end
lies inside the contig.  It moves a single break to the array's outer edge
and is flagged ``interstitial_telomere``; it changes neither the call nor
its confidence, since a real fusion of two chromosome ends carries such an
array too.

Units are counted once per source: the units of assemblies derived from one
another (``derived``) that share a status count as one.

A copy switch is called like a chromosome switch, but is broken without
reads only when sister assemblies put its two flanks on different copies
(below): a segmental duplication present only in this assembly is
contradicted by sisters lacking it just as a join of two copies is, so
otherwise a ``break`` becomes ``review`` (flag ``copy_unconfirmed``), and
reads that split it break it.  The identity of each
side to the reference is reported (``left_identity``/``right_identity``):
copies of different lineages often differ in divergence from the reference,
which supports a switch but is not needed for one.  Sister assemblies that
hold the copies in separate units (or haplotypes of one run, one copy
each) say whether the two flanks are closest to
different copies (``different_copy_sisters``, flag
``flanks_on_different_copies`` when none puts them on one copy) or to one
(``same_copy_sisters``, flag ``flanks_on_one_copy`` when none puts them on
different copies), see ``sisters.copy_placement``; for an assembly with
two or more units, each flank's identity to every unit comes from a second
alignment of the copy-switch regions that keeps secondaries
(``_copy_switch_hits``).

A short run of another chromosome (contig extent under ``max_insert_bp``)
between two runs of one chromosome gives two junctions; a break at either
would cut that chromosome, so a ``misjoin`` call there becomes
``insertion`` (review, flag ``short_insert``), unless the break is at a
scaffold gap.  Between two copies of one chromosome such runs are dropped
and the copy switch spans them (``junctions.bridge_copy_switches``).  A run within the other side's extent on the contig (flag
``nested_runs``: a macro block of the outer chromosome reaches across it)
is an insertion in that block; its junction, and the junction at its other
edge where the outer chromosome resumes, are not broken without reads.
``high`` confidence needs
units that ``end`` at the junction to be at most a tenth of the units with
evidence.  When both sides' runs are sparse (aligned over less than
``min_side_density`` of their extent on the contig: scattered repeat hits
in a knob, satellite or transposon-rich region, not chromosome segments),
a ``break`` becomes ``review`` (flag ``sparse_sides``), as it does when a
side is piled onto a short stretch of reference (flag ``piled_side``,
``junctions.py``: a repeat array, or a region the reference holds
collapsed), except at a scaffold gap; reads can still confirm the break.

Reads override the action when they are clear (``reads.py``).  A clipped-end
cluster of ``min_split`` or more reads that are at least ``min_split_share``
of the reads at its position, with fewer than two spanning reads, gives
``break``, except that a ``sister_supported`` join goes to ``review``;
``min_spanning`` spanning reads give ``keep`` when no break has a cluster of
``min_split`` or more reads that are at least ``min_mixed_share`` of the
reads there, with a confidence from the reads: ``high`` with no cluster of
``min_split`` reads at any break, ``medium`` with a smaller share.  The
spanning reads of a single break run through every point of its interval;
when none of them crosses some window of it that reads are long enough to
cross (``reads.py:crossable_width()``) and are split in, as at a join
through a repeat that another contig shares, they decide nothing (flag
``reads_uncrossed``), and when fewer than ``min_spanning`` do, the ``keep``
is ``medium``.  The interval can lie beside the switch, so reads keep a join
only when ``min_spanning`` of them also run through every point between the
two sides' macro blocks, chance dips in read depth aside.  Else the interval
is widened over the points they do not (``widen_uncrossed()``, flag
``reads_uncrossed_flanks``) and the reads decide nothing: the call rests on
the sisters and Hi-C.  When all those points lie at one scaffold gap, the
break moves to the gap; when only some do, or reads are split elsewhere
between the blocks, the call is held for review.
Such a cluster with spanning reads (two or more for a cluster above
``min_split_share``, ``min_spanning`` for a smaller one) turns a ``break``
into ``review`` (flag ``reads_mixed``).
When reads leave a shared segment at one edge only, while ``min_spanning``
run through the other edge and fewer than two cover the segment, the
segment belongs to the side the reads run into: only the split edge is
broken, at the cluster (a ``misjoin``, flag ``reads_one_edge``).

At a scaffold gap (flag ``scaffold_gap``) a ``break`` becomes ``review``
unless ``break_scaffold_gaps``: the scaffolder made that join, and reads do
not test it, so with ``break_scaffold_gaps`` it is ``medium`` at most.  When
Hi-C contradicts it too, ``apply_hic()`` breaks it at ``high`` with or
without ``break_scaffold_gaps``; ``keep_scaffold_gaps`` keeps every gap.

A ``break`` that reads did not confirm rests on sister assemblies alone,
which cannot tell a misjoin from a structural variant only this assembly
carries; ``apply_read_power()`` makes it ``medium`` at most, ``high`` only
when no read at any MAPQ crosses the join where a real join would have
crossing reads (flag ``reads_absent``), and ``review`` when reads at MAPQ
>= 1 cross it (``reads_span_low_mapq``).  How many reads a real join would
have comes from windows of the break's shape in the contig's own flanks
(``reads.read_power()``), so it follows the local depth and read lengths;
reads must place at the break's anchors about as uniquely as at those
windows, else reads cannot test it (``reads_uninformative``).
``misjoin break`` applies only ``high`` breaks by default.
"""
from __future__ import annotations

import csv
import hashlib
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, field, replace
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Set, Tuple

from dnadis.detection.telomere import DEFAULT_TELOMERE_MOTIF, telomere_arrays
from dnadis.misjoin import drops
from dnadis.misjoin import hic as mh
from dnadis.misjoin import reads as rd
from dnadis.misjoin import sisters as sis
from dnadis.misjoin.junctions import (
    COPY_SWITCH,
    HIC_DROP,
    Block,
    Junction,
    find_junctions,
    find_partners,
    is_homeolog_switch,
    read_macro_blocks,
    read_reference_lengths,
)
from dnadis.utils.io_utils import open_maybe_gzip
from dnadis.utils.logging_config import get_logger
from dnadis.utils.sequence_utils import reverse_complement

logger = get_logger("misjoin")

COLUMNS = [
    "assembly", "contig", "contig_len", "junction_id", "break_id",
    "break_pos", "break_lo", "break_hi", "break_kind", "junction_type",
    "call", "action", "confidence",
    "left_ref", "left_ref_pos", "left_strand", "left_aligned_bp",
    "left_contig_start", "left_contig_end", "left_identity",
    "right_ref", "right_ref_pos", "right_strand", "right_aligned_bp",
    "right_contig_start", "right_contig_end", "right_identity",
    "ref_gap_start", "ref_gap_end", "ref_repeat_start", "ref_repeat_end", "ref_repeat_bp",
    "core_type", "core_start", "core_end", "core_copies", "tandem_start", "tandem_end",
    "telomere_side", "telomere_start", "telomere_end", "telomere_bp",
    "n_sister_units", "n_carry", "n_nearby", "n_carry_same_genotype", "n_spans", "n_contradict",
    "n_ends", "n_absent",
    "carriers", "nearby", "same_genotype_carriers", "contradictors",
    "different_copy_sisters", "same_copy_sisters",
    "reads_split", "reads_split_pos", "reads_split_through", "reads_spanning",
    "reads_spanning_any_mapq", "expected_spanning", "p_no_spanning",
    "partner_junction",
    *mh.misjoin_columns(mh.HicSettings().evidence.windows),
    "flags", "evidence",
]


@dataclass
class IdentifyParams:
    min_block_bp: int = 10_000
    min_side_bp: int = 50_000
    min_copy_repeat_bp: int = 1_000_000
    min_copy_repeat_frac: float = 0.5
    min_copy_side_bp: int = 500_000
    min_contradict: int = 2
    shared_min_bp: int = 1_000
    repeat_min_copies: int = 3
    partner_max_ref_dist: int = 1_000_000
    max_probe_bp: int = 150_000
    partner_identity: float = 0.99
    repeat_edge_tol: int = 2_000
    telomere_motif: str = DEFAULT_TELOMERE_MOTIF
    telomere_min_bp: int = 1_000
    telomere_window: int = 20_000
    min_genotype_carriers: int = 2
    max_insert_bp: int = 300_000
    min_side_density: float = 0.1
    ref_span_gate: bool = True
    hic_candidates: bool = True
    # precaution (see apply_read_power)
    break_scaffold_gaps: bool = False
    keep_scaffold_gaps: bool = False
    low_mapq_hold: int = 3
    min_expected_reads: float = 3.0
    absence_max_p: float = 0.05
    anchor_min_ratio: float = 0.8
    power_windows: int = 20
    power_min_windows: int = 5
    power_reach: int = 250_000
    power_anchor_bp: int = 5_000
    sisters: sis.SisterParams = field(default_factory=sis.SisterParams)
    reads: rd.ReadParams = field(default_factory=rd.ReadParams)
    hic: mh.HicSettings = field(default_factory=mh.HicSettings)


def check_params(p: IdentifyParams) -> None:
    """Raise ValueError for settings that cannot give sound calls."""
    if p.break_scaffold_gaps and p.keep_scaffold_gaps:
        raise ValueError("--break-scaffold-gaps and --keep-scaffold-gaps exclude each other")
    if p.power_windows < p.power_min_windows:
        raise ValueError(f"--power-windows ({p.power_windows}) must be at least "
                         f"{p.power_min_windows}, the control windows a read test needs")
    for flag, v in (("--absence-max-p", p.absence_max_p),
                    ("--anchor-min-ratio", p.anchor_min_ratio)):
        if not 0 <= v <= 1:
            raise ValueError(f"{flag} ({v}) must be between 0 and 1")
    r = p.reads
    if not 0 <= r.min_mixed_share <= r.min_split_share <= 1:
        raise ValueError(f"--min-mixed-share ({r.min_mixed_share}) must be between 0 and "
                         f"--min-split-share ({r.min_split_share}), which must be at most 1")
    if p.min_expected_reads < 0:
        raise ValueError(f"--min-expected-reads ({p.min_expected_reads}) must not be negative")
    if p.power_reach <= 0:
        raise ValueError(f"--power-reach ({p.power_reach}) must be positive")
    if p.hic.evidence.drop_min_side < 2 * p.hic.index.fine_bin:
        raise ValueError(f"--hic-candidate-min-side ({p.hic.evidence.drop_min_side:,}) must be "
                         f"at least two Hi-C bins ({2 * p.hic.index.fine_bin:,} bp)")
    if 0 < p.min_copy_repeat_bp <= p.sisters.carry_tol:
        # a sister holding one copy would chain the two flanks as one
        raise ValueError(
            f"the copy-switch repeat ({p.min_copy_repeat_bp:,} bp) must be longer than "
            f"the diagonal drift allowed along a sister contig that carries a join "
            f"({p.sisters.carry_tol:,} bp)")


@dataclass
class Break:
    pos: int
    lo: int
    hi: int
    kind: str          # single | shared_left_edge | shared_right_edge
    tandem: Optional[Tuple[int, int]] = None   # tandem array at the break


@dataclass
class JunctionCall:
    assembly: str
    junction: Junction
    call: str
    action: str
    confidence: str
    breaks: List[Break]
    units: List[sis.UnitEvidence] = field(default_factory=list)
    core: Optional[Tuple[str, int, int]] = None      # (type, start, end)
    core_copies: Optional[int] = None
    reads: List[Optional[rd.ReadEvidence]] = field(default_factory=list)
    partner: str = ""
    flags: List[str] = field(default_factory=list)
    telomere: Optional[Tuple[str, int, int, int]] = None   # (side, start, end, run bp)
    kept_edge: Optional[Tuple[int, int]] = None   # reads_one_edge: (position, reads through)
    copy_placement: Dict[str, str] = field(default_factory=dict)   # sister -> same | different
    power: List[Optional[rd.ReadPower]] = field(default_factory=list)   # per break
    hic: List = field(default_factory=list)       # per break: hic.evidence.PointEvidence
    agp_edit: str = ""                             # curator_join | curator_break
    hic_drop: object = None                        # hic.evidence.Drop of a hic_drop junction
    # reads_uncrossed_flanks: the stretches between the flanks that too few
    # reads run through, and the break interval before it was widened over
    # them or moved to a scaffold gap (None: neither)
    uncrossed: List[Tuple[int, int]] = field(default_factory=list)
    sister_interval: Optional[Tuple[int, int]] = None

    @property
    def beside_gap(self) -> bool:
        """Whether the wrong join can be at a scaffold gap between the flanks
        or elsewhere between them (``widen_uncrossed()``): the breaks are
        still the sisters', which reads run through, and are not cut."""
        return bool(self.uncrossed) and self.sister_interval is None


# ---------------------------------------------------------------------------
# Decision
# ---------------------------------------------------------------------------
def _status(units: Sequence[sis.UnitEvidence], status: str) -> List[sis.UnitEvidence]:
    return [u for u in units if u.status == status]


def _votes(units: Sequence[sis.UnitEvidence]) -> int:
    """Units counted once per source (assemblies derived from one another)."""
    return len({u.source or u.unit for u in units})


def _lacks_sequence(
    u: sis.UnitEvidence, units: Sequence[sis.UnitEvidence], p: sis.SisterParams,
) -> bool:
    """A same-genotype unit that continues past one flank only and whose
    chain on the other side stops ``min_extend`` or more short of where the
    closest other sisters' chains reach (one stray source dropped).  A unit
    that did not assemble one copy of a duplicated segment matches a flank
    to another copy, which continues into other sequence, while its contig
    on the other side starts where the missing copy ends: it lacks that
    sequence rather than contradicting the join.  A unit whose contig stops
    where the other sisters' do (a chromosome end, a break in a repeat)
    still contradicts.  Without other stopping sisters it contradicts."""
    if not u.same_genotype or u.left_continues == u.right_continues:
        return False
    attr, largest = ("x_left", True) if u.right_continues else ("x_right", False)
    others = [o for o in sis.closest_stops(units, attr, p.close_identity_delta)
              if not o.same_genotype]
    per: Dict[str, int] = {}
    for o in others:
        v = getattr(o, attr)
        k = o.source or o.unit
        per[k] = v if k not in per else (max(per[k], v) if largest else min(per[k], v))
    reach = sis._robust(per, largest)
    if reach is None:
        return False
    mine = getattr(u, attr)
    if mine is None:
        return True
    short = reach - mine if largest else mine - reach
    return short >= p.min_extend


def _same_genotype_contradictions(
    contra: Sequence[sis.UnitEvidence], units: Sequence[sis.UnitEvidence],
    p: sis.SisterParams,
) -> Tuple[List[sis.UnitEvidence], List[sis.UnitEvidence]]:
    """Same-genotype contradicting units split into those that count and
    those that lack sequence the other sisters hold (``_lacks_sequence``)."""
    same = [u for u in contra if u.same_genotype]
    lacking = [u for u in same if _lacks_sequence(u, units, p)]
    return [u for u in same if all(u is not x for x in lacking)], lacking


def locate_breaks(
    j: Junction, units: Sequence[sis.UnitEvidence], shared_min_bp: int,
    close_delta: float = sis.SisterParams.close_identity_delta,
) -> Tuple[List[Break], Optional[Tuple[str, int, int]]]:
    """Break position(s) from the sister chain ends of non-carrying units.

    Each non-carrying sister shows how far the left side's chromosome runs
    (its chain end) and where the right side's begins; the furthest left
    chain end and the earliest right chain start bound the break.  A
    divergent sister's chain stops early, which the furthest and earliest
    absorb, or runs on past the join along the other homeolog or a repeat
    copy.  A chain end of a sister that is not among the closest to the
    contig (``sis.closest_stops``) therefore counts only up to the closest
    sisters' switch: a left chain end not past their earliest right chain
    start, a right chain start not before their furthest left chain end.
    Falls back to the reference junction interval (``switch_interval``)
    without sister chains.  Returns (breaks, core) where core is the segment
    between (``gap``) or shared by (``shared``) the two sides' chains.
    """
    close_l = sis.closest_stops(units, "x_left", close_delta)
    close_r = sis.closest_stops(units, "x_right", close_delta)
    xr_close = min((u.x_right for u in close_r), default=None)
    xl_close = max((u.x_left for u in close_l), default=None)
    stops = [u for u in units if u.status in ("contradicts", "ends")]
    xl_all = sorted(
        u.x_left for u in stops if u.x_left is not None
        and (u in close_l or xr_close is None or u.x_left <= xr_close))
    xr_all = sorted(
        u.x_right for u in stops if u.x_right is not None
        and (u in close_r or xl_close is None or u.x_right >= xl_close))
    start, end = sis.switch_interval(j)
    if not xl_all and not xr_all:
        mid = (start + end) // 2
        return [Break(mid, start, end, "single")], None
    if not xr_all:
        xl = xl_all[-1]
        return [Break(xl, min(xl, end), max(xl, end), "single")], None
    if not xl_all:
        xr = xr_all[0]
        return [Break(xr, min(start, xr), max(start, xr), "single")], None
    xl, xr = xl_all[-1], xr_all[0]
    if xr < xl and xl - xr >= shared_min_bp:
        return [
            Break(xr, xr, xr, "shared_left_edge"),
            Break(xl, xl, xl, "shared_right_edge"),
        ], ("shared", xr, xl)
    lo, hi = min(xl, xr), max(xl, xr)
    core = ("gap", lo, hi) if hi - lo >= shared_min_bp else None
    return [Break((lo + hi) // 2, lo, hi, "single")], core


def _repeat_copies(
    core: Tuple[str, int, int], repeats: Sequence[Tuple[int, int, int]], min_frac: float = 0.5,
) -> Optional[int]:
    """Copies of the repeat runs covering at least *min_frac* of *core*, or None."""
    lo, hi = core[1], core[2]
    near = [r for r in repeats if r[0] < hi and r[1] > lo]
    covered = sum(min(hi, r[1]) - max(lo, r[0]) for r in near)
    if hi > lo and covered >= min_frac * (hi - lo):
        return max(r[2] for r in near)
    return None


def edge_window(b: Break, runs: Sequence[Tuple[int, int, int]],
                flank: int) -> Optional[Tuple[int, int]]:
    """Where reads must run to count as through a shared-segment edge: the
    edge, widened outwards over repeat runs that reach to within *flank* of
    it (reads from copies missing from the assembly align there with a high
    MAPQ); None for other breaks."""
    if b.kind == "shared_left_edge":
        out = [r[0] for r in runs if r[0] < b.pos and r[1] >= b.pos - flank]
        return (min([b.pos] + out), b.pos)
    if b.kind == "shared_right_edge":
        out = [r[1] for r in runs if r[1] > b.pos and r[0] <= b.pos + flank]
        return (b.pos, max([b.pos] + out))
    return None


def _edges(lo: int, hi: int) -> List[Break]:
    return [Break(lo, lo, lo, "shared_left_edge"), Break(hi, hi, hi, "shared_right_edge")]


def place_breaks(
    j: Junction,
    units: Sequence[sis.UnitEvidence],
    repeats: Sequence[Tuple[int, int, int]],
    shared: Optional[Tuple[int, int]],
    gaps: Sequence[Tuple[int, int]],
    p: IdentifyParams,
) -> Tuple[List[Break], Optional[Tuple[str, int, int]], Optional[int]]:
    """Break positions, the segment at the junction, and its copies per sister.

    In order of precedence:

    * a scaffold gap (run of N) in or within ``repeat_edge_tol`` of the break
      interval: the join is a scaffolding join; one break at the gap;
    * *shared*: the segment this contig shares with its reciprocal partner
      at the junction (a swap through a repeat copy): breaks at both edges;
    * the sister chains (``locate_breaks``); a segment between or shared by
      them that is at least half covered by repeat runs (*repeats*) is cut
      out with a break at each edge.
    """
    breaks, core = locate_breaks(j, units, p.shared_min_bp, p.sisters.close_identity_delta)
    lo = min(b.lo for b in breaks)
    hi = max(b.hi for b in breaks)
    tol = p.repeat_edge_tol
    near_gaps = [g for g in gaps if g[0] < hi + tol and g[1] > lo - tol]
    if near_gaps:
        mid = (lo + hi) // 2
        g = min(near_gaps, key=lambda g: (abs((g[0] + g[1]) // 2 - mid), g[0]))
        return [Break(g[0], g[0], g[1], "scaffold_gap")], ("scaffold_gap", g[0], g[1]), None
    if shared is not None:
        core = ("partner_shared", shared[0], shared[1])
        return _edges(*shared), core, _repeat_copies(core, repeats)
    if core is None:
        return breaks, None, None
    copies = _repeat_copies(core, repeats)
    if core[0] == "gap" and copies is not None:
        core = ("repeat", core[1], core[2])
        breaks = _edges(core[1], core[2])
    return breaks, core, copies


def decide(
    asm: str,
    j: Junction,
    units: List[sis.UnitEvidence],
    p: IdentifyParams,
    repeats: Sequence[Tuple[int, int, int]] = (),
    shared: Optional[Tuple[int, int]] = None,
    gaps: Sequence[Tuple[int, int]] = (),
) -> JunctionCall:
    """Call one junction from its sister-unit evidence (see ``place_breaks``).

    *repeats* are runs of sequence around the break with a median of
    ``repeat_min_copies`` or more copies per sister: (start, end, copies).
    """
    units = sorted(units, key=sis.unit_sort_key)
    carry = _status(units, "carries") + _status(units, "nearby")
    contra = _status(units, "contradicts")
    spans = _status(units, "spans")
    ends = _status(units, "ends")
    present = [u for u in units if u.status != "absent"]
    same_carry = _status(units, "carries_same_genotype")
    same_contra, lacking = _same_genotype_contradictions(contra, units, p.sisters)
    breaks, core, copies = place_breaks(j, units, repeats, shared, gaps, p)

    if carry:
        call, action = "sister_supported", "keep"
        confidence = "high" if _votes(carry) >= 2 else "medium"
    elif _votes(same_carry) >= p.min_genotype_carriers and not same_contra:
        call, action, confidence = "genotype_specific", "review", "low"
    elif not present:
        call, action, confidence = "reference_only", "review", "low"
    elif spans and _votes(spans) >= _votes(contra):
        call, action, confidence = "insertion", "review", "low"
    elif _votes(contra) >= p.min_contradict:
        call = "repeat_misjoin" if len(breaks) == 2 else "misjoin"
        action = "break"
        both_sides = any(u.left_continues for u in contra) and any(u.right_continues for u in contra)
        few_ends = 10 * _votes(ends) <= _votes(present)
        confidence = ("high" if _votes(contra) >= 3 and both_sides and not spans and few_ends
                      else "medium")
    else:
        call, action, confidence = "unresolved", "review", "low"
    jc = JunctionCall(asm, j, call, action, confidence, breaks, units, core, copies)
    if lacking:
        jc.flags.append("same_genotype_lacks_sequence")
    if j.kind == COPY_SWITCH:
        jc.copy_placement = sis.copy_placement(units, p.sisters.close_identity_delta)
        placed = set(jc.copy_placement.values())
        if placed == {"different"}:
            jc.flags.append("flanks_on_different_copies")
        elif placed == {"same"}:
            jc.flags.append("flanks_on_one_copy")
        if action == "break" and placed != {"different"}:
            # a duplication private to this assembly is contradicted by every
            # sister just as a join of two copies is; only flanks on different
            # copies (or reads, applied later) tell them apart
            jc.action, jc.confidence = "review", "low"
            jc.flags.append("copy_unconfirmed")
    if is_homeolog_switch(j):
        jc.flags.append("homeolog_switch")
    if sis.nested(j):
        _mark_nested(jc)
    if core and core[0] == "scaffold_gap":
        _mark_scaffold_gap(jc, p)
    if _side_density(j.left) < p.min_side_density and _side_density(j.right) < p.min_side_density:
        # neither side is a chromosome segment: scattered repeat hits (knobs,
        # satellite or transposon-rich regions) that the reference places on
        # several chromosomes
        jc.flags.append("sparse_sides")
        if action == "break":
            jc.action, jc.confidence = "review", "low"
    if j.left.piled or j.right.piled:
        # copies of a short reference repeat, or a region the reference
        # holds collapsed: the side's chromosome is not placed.  At a
        # scaffold gap the join is a scaffolding join whatever the side holds
        jc.flags.append("piled_side")
        if action == "break" and "scaffold_gap" not in jc.flags:
            jc.action, jc.confidence = "review", "low"
    return jc


def _mark_scaffold_gap(jc: JunctionCall, p: IdentifyParams) -> None:
    """The break is at a scaffold gap, a join the scaffolder made: left to it
    unless ``break_scaffold_gaps`` asks for it (or Hi-C contradicts it too,
    ``hic.apply_hic()``)."""
    jc.flags.append("scaffold_gap")
    if jc.action == "break" and not p.break_scaffold_gaps:
        jc.action, jc.confidence = "review", "low"


def _mark_nested(jc: JunctionCall) -> None:
    """The outer chromosome's macro block reaches across the inner run: an
    insertion in it, broken only on read evidence."""
    if "nested_runs" not in jc.flags:
        jc.flags.append("nested_runs")
    if jc.action == "break":
        jc.action, jc.confidence = "review", "low"


def mark_nested_edges(calls: Sequence[JunctionCall]) -> None:
    """Mark the other edge of a nested run (*calls*: the junctions in contig
    order): the junction between the inner run and the outer chromosome's
    next run, which lies inside the macro block that reaches across."""
    for a, b in zip(calls, calls[1:]):
        ja, jb = a.junction, b.junction
        if ja.contig != jb.contig or jb.index != ja.index + 1:
            continue
        # right run nested in the left one; the left chromosome resumes after it
        if ja.right.qend <= ja.left.qend and jb.right.ref_id == ja.left.ref_id:
            _mark_nested(b)
        # left run nested in the right one; the right chromosome precedes it
        if jb.left.qstart >= jb.right.qstart and ja.left.ref_id == jb.right.ref_id:
            _mark_nested(a)


def _side_density(s) -> float:
    """Aligned fraction of a side's run on the contig."""
    return s.aligned_bp / max(1, s.qend - s.qstart)


def mark_short_inserts(calls: Sequence[JunctionCall], max_bp: int) -> None:
    """Turn misjoin calls around a short run between two runs of one chromosome
    into insertions (*calls*: the junctions in contig order).  Breaks at
    scaffold gaps are kept: cutting both gaps lifts a scaffolded contig out.
    Copy switches are left alone: the run between two of them is a copy of
    that chromosome, not an insert in it."""
    for a, b in zip(calls, calls[1:]):
        ja, jb = a.junction, b.junction
        mid = ja.right
        if (ja.contig != jb.contig or jb.index != ja.index + 1
                or ja.left.ref_id != jb.right.ref_id or mid.qend - mid.qstart >= max_bp
                or COPY_SWITCH in (ja.kind, jb.kind)):
            continue
        for jc in (a, b):
            if jc.call in ("misjoin", "repeat_misjoin") and "scaffold_gap" not in jc.flags:
                jc.call, jc.action, jc.confidence = "insertion", "review", "low"
            if "short_insert" not in jc.flags:
                jc.flags.append("short_insert")


def mark_tandem(jc: JunctionCall, seq: Optional[str], p: rd.ReadParams) -> None:
    """Record the tandem array at each break (scaffold gaps excepted): at
    its position, else at an end of its interval, where sister alignments
    stop at an array the junction lies in."""
    if seq is None:
        return
    for b in jc.breaks:
        if b.kind != "scaffold_gap":
            for x in dict.fromkeys((b.pos, b.lo, b.hi)):
                b.tandem = rd.tandem_run(seq, x, p)
                if b.tandem:
                    break
    if any(b.tandem for b in jc.breaks):
        jc.flags.append("tandem_repeat")


def mark_telomere(jc: JunctionCall, seq: Optional[str], p: IdentifyParams) -> None:
    """Record a chromosome end at the junction: a telomere array facing the break.

    The array places a single break at its outer edge; it does not change
    the call or its confidence, since a real fusion of two chromosome ends
    carries one too.  Arrays of ``telomere_min_bp`` run bp within ``telomere_window`` of the
    break interval count when their chromosome end points at it: a ``+``
    array ending at or before the interval end closes the left side
    (``left``), a ``-`` array starting at or after the interval start opens
    the right side (``right``); one of each facing each other is ``both``.
    At a widened interval (``widen_uncrossed()``) only arrays whose
    chromosome end lies where reads do not run through count.
    """
    if seq is None or not p.telomere_motif:
        return
    lo = min(b.lo for b in jc.breaks)
    hi = max(b.hi for b in jc.breaks)
    s, e = max(0, lo - p.telomere_window), min(len(seq), hi + p.telomere_window)
    arrays = [a for a in telomere_arrays(seq[s:e], p.telomere_motif, offset=s)
              if a[2] >= p.telomere_min_bp]
    if jc.sister_interval is not None:
        arrays = [a for a in arrays if any(
            x <= (a[1] if a[3] == "+" else a[0]) <= y for x, y in jc.uncrossed)]
    # nearest to the break on each side
    left = max((a for a in arrays if a[3] == "+" and a[1] <= hi), key=lambda a: a[1], default=None)
    right = min((a for a in arrays if a[3] == "-" and a[0] >= lo), key=lambda a: a[0], default=None)
    if left and right and left[1] > right[0]:
        # interleaved arrays: keep the longer one
        left, right = (left, None) if left[2] >= right[2] else (None, right)
    if left and right:
        side, edge = "both", left[1]
        jc.telomere = ("both", left[0], right[1], left[2] + right[2])
    elif left:
        side, edge = "left", left[1]
        jc.telomere = ("left", left[0], left[1], left[2])
    elif right:
        side, edge = "right", right[0]
        jc.telomere = ("right", right[0], right[1], right[2])
    else:
        return
    jc.flags.append("interstitial_telomere")
    # only the position: real fusions of chromosome ends carry such arrays too
    if len(jc.breaks) == 1 and jc.breaks[0].kind == "single":
        b = jc.breaks[0]
        if b.lo <= edge <= b.hi:
            b.pos = edge


def junction_read_params(p: IdentifyParams) -> rd.ReadParams:
    """Read parameters with ``rejoin_max_gap`` below ``min_side_bp``: a read
    that skips part of the contig and rejoins it runs through, so it must
    not skip a whole junction side (a misjoined insert)."""
    gap = max(0, min(p.reads.rejoin_max_gap, p.min_side_bp - 1))
    return replace(p.reads, rejoin_max_gap=gap)


def _split_bounds(breaks: Sequence[Break]) -> List[Optional[Tuple[Optional[int], Optional[int]]]]:
    """Where each break may take its split-read cluster from: the two edges
    of a segment each keep to their half, so a cluster at one edge cannot
    move both breaks to one position."""
    if len(breaks) != 2:
        return [None] * len(breaks)
    mid = (breaks[0].pos + breaks[1].pos) // 2
    return [(None, mid), (mid + 1, None)]


def _one_split_edge(jc: JunctionCall, evs: Sequence[Optional[rd.ReadEvidence]],
                    p: rd.ReadParams) -> Optional[int]:
    """The index of the one edge of a shared segment that reads leave, when
    ``min_spanning`` reads run through the other edge and fewer than two
    cover the whole segment; else None."""
    if len(jc.breaks) != 2 or len(evs) != 2 or any(e is None for e in evs):
        return None
    if any(b.kind not in ("shared_left_edge", "shared_right_edge") for b in jc.breaks):
        return None
    split = [e.split_supported(p) and e.split_pos is not None for e in evs]
    if sum(split) != 1:
        return None
    i = split.index(True)
    other = evs[1 - i]
    if max(e.spanning for e in evs) >= 2 or (other.edge_through or 0) < p.min_spanning:
        return None
    return i


def _confirmed(jc: JunctionCall) -> None:
    # independent assemblies carry the join: reads ending at it may come
    # from a second arrangement in the sample, so it is not broken
    if jc.call == "sister_supported":
        jc.action, jc.confidence = "review", "low"
    else:
        jc.action, jc.confidence = "break", "high"


def apply_reads(jc: JunctionCall, evs: List[Optional[rd.ReadEvidence]], p: rd.ReadParams) -> None:
    """Refine positions and override the action from read evidence."""
    jc.reads = evs
    one = _one_split_edge(jc, evs, p)
    if one is not None:
        # reads leave the segment at one edge and run through the other: the
        # segment belongs to the side they run into, and only the split edge
        # is a join to undo
        b, e = jc.breaks[one], evs[one]
        jc.kept_edge = (jc.breaks[1 - one].pos, evs[1 - one].edge_through)
        b.pos = e.split_pos
        b.lo, b.hi = min(b.lo, b.pos), max(b.hi, b.pos)
        jc.breaks, jc.reads = [b], [e]
        if jc.call == "repeat_misjoin":
            jc.call = "misjoin"
        _confirmed(jc)
        jc.flags.append("reads_one_edge")
        return
    # reads end at scaffold gaps whether or not the join is right
    seen = [e for b, e in zip(jc.breaks, evs) if e is not None and b.kind != "scaffold_gap"]
    if not seen:
        return
    split = all(e.split_supported(p) for e in seen)
    span = max(e.spanning for e in seen)
    if (split and span >= 2) or (span >= p.min_spanning and any(e.split_mixed(p) for e in seen)):
        # reads both leave and cross the junction (two haplotypes, or reads
        # from another copy of a repeat): the break is not confirmed, and
        # neither is the join
        if jc.action == "break":
            jc.action = "review"
            jc.confidence = "low"
        jc.flags.append("reads_mixed")
        return
    for b, e in zip(jc.breaks, evs):
        if b.kind != "scaffold_gap" and e and e.split_pos is not None and e.split_supported(p):
            b.pos = e.split_pos
            b.lo, b.hi = min(b.lo, b.pos), max(b.hi, b.pos)
    if split:
        _confirmed(jc)
        jc.flags.append("reads_split")
    elif span >= p.min_spanning:
        if any(e.uncrossed for e in seen):
            # reads run through every point of the interval, but none from
            # one side to the other: a shared repeat looks like that too
            jc.flags.append("reads_uncrossed")
            return
        if jc.action != "keep":
            # the reads decide the join, so they set the confidence: lower
            # where a few reads leave it (below min_mixed_share), or where
            # few cross part of its interval
            jc.confidence = ("medium" if any(
                e.split_reads >= p.min_split
                or (e.window_reads is not None and e.window_reads < p.min_spanning)
                for e in seen) else "high")
        jc.action = "keep"
        jc.flags.append("reads_span")


def _reads_would_keep(jc: JunctionCall, evs: List[Optional[rd.ReadEvidence]],
                      p: rd.ReadParams) -> bool:
    """Whether ``apply_reads()`` would turn *jc* into a ``keep``."""
    if jc.action == "keep":
        return False
    trial = replace(jc, breaks=[replace(b) for b in jc.breaks], flags=list(jc.flags))
    apply_reads(trial, evs, p)
    return trial.action == "keep"


def widen_uncrossed(
    bam, jc: JunctionCall, seq: Optional[str], gaps: Sequence[Tuple[int, int]],
    keep_out: Sequence[Tuple[int, int]], p: rd.ReadParams, params: IdentifyParams,
) -> bool:
    """Whether fewer than ``min_spanning`` reads run through some stretch
    between the flanks of *jc* (flag ``reads_uncrossed_flanks``); its break
    interval is then widened over every such stretch.

    The sisters' chain ends place the break interval, and in sequence whose
    copies differ between sisters (a satellite array on either chromosome)
    a chain can run on past the switch, or start before it.  The interval
    then lies beside the switch, where reads run through correct sequence.
    Reads therefore show the join only when they run through every point
    from the left side's last block to the right side's first
    (``sis.switch_interval``), the break interval included.  A stretch that
    contiguous sequence of that length would hold with a chance above
    ``absence_max_p`` (``rd.stretch_chance()``, clear of *keep_out*, the other
    junctions' intervals) is a dip in read depth, or lies beside a scaffold
    gap outside the flanks, and does not count, unless ``cross_min_cut`` or
    more reads are split at one place in it: at a dip reads just end.

    The widened interval is a single break, placed in the middle of the
    longest stretch, or at a telomere array's outer edge in one.

    Reads do not run through a scaffold gap whatever the join is.  When they
    run through everything between the flanks but one, a wrong join can only
    be there: the break moves to the gap (``scaffold_gap``, with the rules
    of such breaks).  The stretch at a gap reaches ``flank`` past it,
    where reads that end there stop counting, and may reach
    ``repeat_edge_tol`` further, as in ``place_breaks()``.  With a gap and
    any other such stretch, or ``cross_min_cut`` or more reads split at one
    place away from the gaps (at a join through a repeat that another contig
    shares, reads run through every point, those of each side to the far edge
    of the repeat), nothing says which of them holds the join: the break
    stays where it was and is held for review (``JunctionCall.beside_gap``).

    *jc* changes only after the last read of *bam*, so an error leaves it as
    it was."""
    j = jc.junction
    lo, hi = sis.switch_interval(j)
    b_lo, b_hi = min(b.lo for b in jc.breaks), max(b.hi for b in jc.breaks)
    lo, hi = min(lo, b_lo), max(hi, b_hi)

    def by_chance(s: int, e: int) -> bool:
        if any(g[0] <= e and g[1] > s for g in gaps):
            return False
        cuts = rd.split_clusters(bam, j.contig, s, e, p, bounds=(s, e))
        if cuts and len({n for _, n in cuts[0][1]}) >= p.cross_min_cut:
            return False
        chance = rd.stretch_chance(bam, j.contig, j.contig_len, s, e, lo, hi, p, gaps, keep_out)
        return chance is not None and chance > params.absence_max_p

    runs = [r for r in rd.uncrossed_stretches(bam, j.contig, lo, hi, p) if not by_chance(*r)]
    if not runs:
        return False
    new_lo, new_hi = min(b_lo, runs[0][0]), max(b_hi, runs[-1][1])
    between = [g for g in gaps if g[0] < new_hi and g[1] > new_lo]
    reach = p.flank + params.repeat_edge_tol
    at = [g for g in between if g[0] - reach <= runs[0][0] and runs[-1][1] <= g[1] + reach]
    if at and any(
            len({n for _, n in ends}) >= p.cross_min_cut
            and not any(g[0] - reach <= x <= g[1] + reach for g in gaps)
            for x, ends in rd.split_clusters(bam, j.contig, lo, hi, p)):
        at = []
    jc.flags.append("reads_uncrossed_flanks")
    jc.uncrossed = runs
    if between and not at:
        if jc.action == "break":
            jc.action, jc.confidence = "review", "low"
        return True
    jc.sister_interval = (b_lo, b_hi)
    if at:
        mid = (b_lo + b_hi) // 2
        g = min(at, key=lambda g: (abs((g[0] + g[1]) // 2 - mid), g[0]))
        jc.breaks = [Break(g[0], g[0], g[1], "scaffold_gap")]
        jc.core, jc.core_copies = ("scaffold_gap", g[0], g[1]), None
        _mark_scaffold_gap(jc, params)
    else:
        a, b = max(runs, key=lambda r: r[1] - r[0])
        jc.breaks = [Break((a + b) // 2, new_lo, new_hi, "single")]
    if jc.call == "repeat_misjoin":
        jc.call = "misjoin"
    jc.flags = [f for f in jc.flags if f not in ("tandem_repeat", "interstitial_telomere")]
    jc.telomere = None
    mark_tandem(jc, seq, p)
    mark_telomere(jc, seq, params)
    return True


def use_reads(
    bam, jc: JunctionCall, evs: List[Optional[rd.ReadEvidence]], seq: Optional[str],
    repeats: Sequence[Tuple[int, int, int]], gaps: Sequence[Tuple[int, int]],
    keep_out: Sequence[Tuple[int, int]], p: rd.ReadParams, params: IdentifyParams, name: str,
) -> None:
    """Let the reads decide *jc* (``apply_reads()``), unless they would keep
    a join they do not run through between its flanks (``widen_uncrossed()``):
    they then decide nothing, neither for the join nor, in an interval widened
    over sequence they do run through, against it."""
    if jc.hic_drop is None and _reads_would_keep(jc, evs, p):
        try:
            uncrossed = widen_uncrossed(bam, jc, seq, gaps, keep_out, p, params)
        except Exception as e:  # e.g. a damaged block of the alignment
            logger.warning(f"{name} {jc.junction.junction_id}: reads between the flanks not "
                           f"read, so reads not used: {e}")
            return
        if uncrossed:
            if jc.sister_interval is not None:
                evs = _call_read_evidence(bam, jc, repeats, p, name, [*gaps, *keep_out]) or []
            jc.reads = evs
            return
    apply_reads(jc, evs, p)


_READ_CONFIRMED = ("reads_split", "reads_one_edge")


def _needs_power(jc: JunctionCall, hic_on: bool) -> bool:
    """Read power is measured at a sisters' ``break`` that reads did not
    confirm, and, with Hi-C, at a ``misjoin`` held for ``review`` that a
    Hi-C contradiction would break (``hic.HIC_LIFTS``), so that the
    low-MAPQ hold applies to it too.  Not at a scaffold gap: reads do not
    cross N; nor at a break whose place a gap leaves open
    (``JunctionCall.beside_gap``), which Hi-C does not lift."""
    if "scaffold_gap" in jc.flags or jc.beside_gap or any(f in jc.flags for f in _READ_CONFIRMED):
        return False
    if jc.action == "break":
        return True
    return (hic_on and jc.action == "review" and jc.call in ("misjoin", "repeat_misjoin")
            and any(f in jc.flags for f in mh.HIC_LIFTS))


def mark_low_mapq_span(jc: JunctionCall, p: IdentifyParams) -> None:
    """Flag ``reads_span_low_mapq`` when ``low_mapq_hold`` or more reads at
    MAPQ >= 1 cross every break (*jc.power*).  Set before ``apply_hic()``,
    which then does not lift the call to ``break``, and taken by
    ``apply_read_power()``, which sends a ``break`` to ``review``, Hi-C
    contradiction or not."""
    powers = jc.power
    if (powers and len(powers) == len(jc.breaks) and all(w is not None for w in powers)
            and all(w.crossing_low >= p.low_mapq_hold for w in powers)
            and "reads_span_low_mapq" not in jc.flags):
        jc.flags.append("reads_span_low_mapq")


def apply_read_power(jc: JunctionCall, read_evidence: bool, p: IdentifyParams) -> None:
    """Final confidence of a ``break`` that reads did not decide.

    A break confirmed by split reads (``reads_split``, ``reads_one_edge``)
    keeps its confidence, and so does one that Hi-C contradicts, unless
    reads at low MAPQ span it (``reads_span_low_mapq``, below).  A break at
    a scaffold gap on sisters alone (only with ``break_scaffold_gaps``) is
    not tested by reads, so it is ``medium`` at most, its ``scaffold_gap``
    flag saying why.  Every other break rests on sister assemblies alone,
    which cannot tell a misjoin from a structural variant private to this
    assembly, so it is ``medium`` at most, with a flag saying what the reads
    showed (*jc.power*, one ``ReadPower`` per break, from
    ``reads.read_power()``):

    * ``no_read_evidence``: no usable alignment (*read_evidence* False: none
      given, or one that could not be opened or was aligned to another
      assembly);
    * ``reads_span_low_mapq``: ``low_mapq_hold`` or more reads at MAPQ >= 1
      cross every break: the joined sequence is in the reads, placed with
      a low MAPQ (sequence another contig shares), so the break goes to
      ``review``;
    * ``reads_uninformative``: at some break a real join would have fewer
      than ``min_expected_reads`` crossing reads (the window is wider than
      most reads, or depth there is low), fewer than ``power_min_windows``
      control windows were found, or reads place at its anchors less
      uniquely than at the controls (``anchor_min_ratio``);
    * ``reads_absent``: no read at any MAPQ crosses any break, and at each
      the chance of that at a real join (``ReadPower.p_none``) is at most
      ``absence_max_p``: ``high``, but ``medium`` at an interval widened by
      ``widen_uncrossed()``: reads do run through the sisters' interval, and
      the missing ones may be a dip in read depth beside a real join;
    * ``reads_inconclusive``: otherwise (a few reads cross, or their absence
      is not unlikely enough).
    """
    if jc.action != "break" or any(f in jc.flags for f in _READ_CONFIRMED):
        return
    mark_low_mapq_span(jc, p)
    if "reads_span_low_mapq" in jc.flags:
        # the joined sequence is in the reads, placed at low MAPQ: held even
        # when Hi-C contradicts the join (Hi-C at low MAPQ is just as blind)
        jc.action, jc.confidence = "review", "low"
        return
    if mh.HIC_CONFIRMED in jc.flags:
        return
    cap = {"high": "medium"}
    if "scaffold_gap" in jc.flags:
        jc.confidence = cap.get(jc.confidence, jc.confidence)
        return
    if not read_evidence:
        jc.confidence = cap.get(jc.confidence, jc.confidence)
        jc.flags.append("no_read_evidence")
        return
    powers = jc.power
    if not powers or len(powers) != len(jc.breaks) or any(w is None for w in powers):
        jc.confidence = cap.get(jc.confidence, jc.confidence)
        jc.flags.append("reads_uninformative")
        return
    if any(w.expected < p.min_expected_reads or len(w.controls) < p.power_min_windows
           or not w.anchors_unique(p.anchor_min_ratio) for w in powers):
        jc.confidence = cap.get(jc.confidence, jc.confidence)
        jc.flags.append("reads_uninformative")
    elif all(w.crossing_any == 0 and w.p_none <= p.absence_max_p for w in powers):
        jc.confidence = ("high" if jc.sister_interval is None
                         else cap.get(jc.confidence, jc.confidence))
        jc.flags.append("reads_absent")
    else:
        jc.confidence = cap.get(jc.confidence, jc.confidence)
        jc.flags.append("reads_inconclusive")


def break_power(
    bam, jc: JunctionCall, seq: Optional[str], gaps: Sequence[Tuple[int, int]],
    others: Sequence[Tuple[int, int]], p: IdentifyParams, name: str,
) -> List[Optional[rd.ReadPower]]:
    """``reads.read_power()`` at each break of *jc*, measured as its read
    evidence is (``_call_read_evidence``): a single break over its interval,
    a segment edge across the whole segment.  Control windows keep out of
    scaffold gaps, the other junctions' intervals (*others*) and tandem
    arrays."""
    j = jc.junction
    rp = junction_read_params(p)
    is_repeat = None
    if seq is not None:
        def is_repeat(s: int, e: int) -> bool:
            step = max(rp.tandem_bin, (e - s) // 8)
            return any(rd._tandem_bin(seq, x, rp) for x in range(s, max(s + 1, e), step))
    out: List[Optional[rd.ReadPower]] = []
    # both edges of a shared segment are measured across the whole segment
    done: Dict[Tuple, Optional[rd.ReadPower]] = {}
    try:
        for b in jc.breaks:
            segment = b.kind != "single" and jc.core is not None
            span = (jc.core[1], jc.core[2]) if segment else (b.lo, b.hi)
            key = (span, b.tandem, segment)
            if key not in done:
                done[key] = rd.read_power(
                    bam, j.contig, j.contig_len, span[0], span[1], rp, b.tandem, segment,
                    list(gaps) + list(others), p.power_windows, p.power_reach,
                    p.power_anchor_bp, is_repeat)
            out.append(done[key])
    except Exception as e:  # e.g. a contig missing from the alignment
        logger.warning(f"{name} {j.junction_id}: expected crossing reads not measured: {e}")
        return [None] * len(jc.breaks)
    return out


# ---------------------------------------------------------------------------
# Rows
# ---------------------------------------------------------------------------
def _fmt(v) -> str:
    if v is None:
        return ""
    if isinstance(v, float):
        return f"{v:.4f}"
    return str(v)


def _evidence_text(jc: JunctionCall) -> str:
    parts = []
    j = jc.junction
    if j.kind == HIC_DROP:
        parts.append(drops.evidence_text(jc.hic_drop))
    if j.kind == COPY_SWITCH and j.repeat is not None:
        r = j.repeat
        ident = ""
        if j.left.identity is not None and j.right.identity is not None:
            ident = (f"; identity to the reference {j.left.identity:.3f} left, "
                     f"{j.right.identity:.3f} right")
        parts.append(f"copy switch: {j.left.ref_id} {r.ref_start:,}-{r.ref_end:,} on both sides "
                     f"({r.bp:,} bp shared){ident}")
    if jc.copy_placement:
        diff = [a for a, v in jc.copy_placement.items() if v == "different"]
        same = [a for a, v in jc.copy_placement.items() if v == "same"]
        parts.append(f"sisters with separate copies: {len(diff)} put the flanks on different "
                     f"copies, {len(same)} on one")
    if jc.units:
        n = {s: len(_status(jc.units, s)) for s in sis._UNIT_ORDER}
        parts.append(
            f"sister units: {n['carries']} carry, {n['nearby']} nearby, "
            f"{n['carries_same_genotype']} carry (same genotype), {n['spans']} span, "
            f"{n['contradicts']} contradict, {n['ends']} end, "
            f"{n['absent']} absent"
        )
    else:
        parts.append("no sister evidence" if j.kind == HIC_DROP else "reference only")
    if "same_genotype_lacks_sequence" in jc.flags:
        parts.append("a same-genotype contradiction not counted: one side stops short "
                     "of the other sisters' chains")
    if jc.core:
        kind, lo, hi = jc.core
        what = {"shared": "shared by both sides", "gap": "between the sides",
                "repeat": "repeat between the sides",
                "partner_shared": "shared with the partner junction's contig",
                "scaffold_gap": "scaffold gap"}[kind]
        cp = f", {jc.core_copies} copies per sister" if jc.core_copies is not None else ""
        parts.append(f"{hi - lo:,} bp {what}{cp}")
    for t, inside in dict.fromkeys((b.tandem, b.tandem[0] <= b.pos <= b.tandem[1])
                                   for b in jc.breaks if b.tandem):
        where = "at the break" if inside else "at an end of the break interval"
        parts.append(f"{t[1] - t[0]:,} bp tandem array {where}")
    if jc.telomere:
        side, lo, hi, bp = jc.telomere
        what = {"left": "ends the left side", "right": "starts the right side",
                "both": "on both sides, facing each other"}[side]
        parts.append(f"telomere array ({bp:,} bp of repeats) {what}")
    seen = [e for e in jc.reads if e is not None]
    if seen:
        parts.append("reads: " + "; ".join(
            f"{e.split_reads} split ({e.split_through} through), {e.spanning} spanning"
            + (f" ({e.window_reads} across the least crossed {e.window_bp:,} bp where reads are split)"
               if e.window_reads is not None else "")
            + (f", {e.edge_through} through the edge"
               if e.edge_through is not None and jc.kept_edge is None else "")
            + (" (clipped" + (f" at {e.clipped_pos:,}" if e.clipped_pos is not None else "")
               + f" but not split: {e.split_insert} rejoin the contig, "
               f"{e.split_repeat} end in repeat copies)"
               if e.split_insert or e.split_repeat else "")
            for e in seen))
    if jc.uncrossed:
        lo, hi = max(jc.uncrossed, key=lambda r: r[1] - r[0])
        parts.append(f"too few reads run through {lo:,}-{hi:,} between the flanks, so the reads "
                     f"decide nothing")
        if jc.beside_gap:
            parts.append("a scaffold gap there is not the only place a wrong join can be")
        else:
            lo, hi = jc.sister_interval
            parts.append((f"break moved to the scaffold gap in it from {lo:,}-{hi:,}"
                          if "scaffold_gap" in jc.flags else
                          f"break interval widened over it from {lo:,}-{hi:,}"))
    if jc.kept_edge:
        pos, n = jc.kept_edge
        parts.append(f"other edge of the segment ({pos:,}) not broken: {n} reads run through it")
    hic = mh.evidence_text(jc)
    if hic:
        parts.append(hic)
    if jc.agp_edit:
        parts.append(jc.agp_edit.replace("_", " ") + " in the AGP")
    return "; ".join(parts)


def call_rows(jc: JunctionCall) -> List[Dict[str, str]]:
    j = jc.junction
    units = jc.units
    names = lambda st: ",".join(u.unit for u in _status(units, st))  # noqa: E731
    rows = []
    multi = len(jc.breaks) > 1
    for i, b in enumerate(jc.breaks):
        ev = jc.reads[i] if i < len(jc.reads) else None
        pw = jc.power[i] if i < len(jc.power) else None
        row = {
            "assembly": jc.assembly,
            "contig": j.contig,
            "contig_len": j.contig_len,
            "junction_id": j.junction_id,
            "break_id": f"{j.junction_id}{'ab'[i]}" if multi else j.junction_id,
            "break_pos": b.pos,
            "break_lo": b.lo,
            "break_hi": b.hi,
            "break_kind": b.kind,
            "junction_type": j.kind,
            "call": jc.call,
            "action": jc.action,
            "confidence": jc.confidence,
            "left_ref": j.left.ref_id,
            "left_ref_pos": j.left.ref_pos,
            "left_strand": j.left.strand,
            "left_aligned_bp": j.left.aligned_bp,
            "left_contig_start": j.left.qstart,
            "left_contig_end": j.left.qend,
            "left_identity": j.left.identity,
            "right_ref": j.right.ref_id,
            "right_ref_pos": j.right.ref_pos,
            "right_strand": j.right.strand,
            "right_aligned_bp": j.right.aligned_bp,
            "right_contig_start": j.right.qstart,
            "right_contig_end": j.right.qend,
            "right_identity": j.right.identity,
            "ref_gap_start": j.start,
            "ref_gap_end": j.end,
            "ref_repeat_start": j.repeat.ref_start if j.repeat else None,
            "ref_repeat_end": j.repeat.ref_end if j.repeat else None,
            "ref_repeat_bp": j.repeat.bp if j.repeat else None,
            "core_type": jc.core[0] if jc.core else None,
            "core_start": jc.core[1] if jc.core else None,
            "core_end": jc.core[2] if jc.core else None,
            "core_copies": jc.core_copies,
            "tandem_start": b.tandem[0] if b.tandem else None,
            "tandem_end": b.tandem[1] if b.tandem else None,
            "telomere_side": jc.telomere[0] if jc.telomere else None,
            "telomere_start": jc.telomere[1] if jc.telomere else None,
            "telomere_end": jc.telomere[2] if jc.telomere else None,
            "telomere_bp": jc.telomere[3] if jc.telomere else None,
            "n_sister_units": len(units),
            "n_carry": len(_status(units, "carries")),
            "n_nearby": len(_status(units, "nearby")),
            "n_carry_same_genotype": len(_status(units, "carries_same_genotype")),
            "n_spans": len(_status(units, "spans")),
            "n_contradict": len(_status(units, "contradicts")),
            "n_ends": len(_status(units, "ends")),
            "n_absent": len(_status(units, "absent")),
            "carriers": names("carries"),
            "nearby": names("nearby"),
            "same_genotype_carriers": names("carries_same_genotype"),
            "contradictors": names("contradicts"),
            "different_copy_sisters": ",".join(
                a for a, v in jc.copy_placement.items() if v == "different"),
            "same_copy_sisters": ",".join(a for a, v in jc.copy_placement.items() if v == "same"),
            "reads_split": ev.split_reads if ev else None,
            "reads_split_pos": ev.split_pos if ev else None,
            "reads_split_through": ev.split_through if ev and ev.split_pos is not None else None,
            "reads_spanning": ev.spanning if ev else None,
            "reads_spanning_any_mapq": pw.crossing_any if pw else None,
            "expected_spanning": f"{pw.expected:.1f}" if pw else None,
            "p_no_spanning": f"{pw.p_none:.3g}" if pw else None,
            "partner_junction": jc.partner,
            **mh.misjoin_values(jc, i, mh.HicSettings().evidence.windows),
            "flags": ",".join(jc.flags),
            "evidence": _evidence_text(jc),
        }
        rows.append({k: _fmt(row[k]) for k in COLUMNS})
    return rows


def write_tsv(rows: List[Dict[str, str]], path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".tmp")
    with tmp.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLUMNS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    tmp.replace(path)


# ---------------------------------------------------------------------------
# Sequences of junction contigs
# ---------------------------------------------------------------------------
def _stream_fasta(path: Path, names) -> Dict[str, str]:
    out: Dict[str, str] = {}
    name, buf = None, []
    with open_maybe_gzip(Path(path), "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if name in names:
                    out[name] = "".join(buf)
                name, buf = line[1:].split()[0], []
            elif name in names:
                buf.append(line.strip())
    if name in names:
        out[name] = "".join(buf)
    return out


def load_contig_sequences(
    a: sis.AssemblyOutputs, contigs: set, fasta: Optional[Path],
) -> Dict[str, str]:
    """Input-orientation sequences of *contigs* (original names).

    From the input FASTA when given; otherwise from the class FASTAs, which
    hold every contig under its output name, reverse-complemented when the
    contig summary says ``reversed``.
    """
    if fasta is not None:
        seqs = _stream_fasta(fasta, contigs)
    else:
        rows = {r["original_name"]: r for r in sis.read_contig_summary(a.contig_summary)
                if r.get("original_name") in contigs}
        by_new = {r["contig"]: orig for orig, r in rows.items()}
        seqs = {}
        for fa in a.class_fastas():
            for new, s in _stream_fasta(fa, set(by_new) - {k for k, v in by_new.items() if v in seqs}).items():
                orig = by_new[new]
                seqs[orig] = reverse_complement(s) if rows[orig].get("reversed") == "yes" else s
    missing = sorted(contigs - set(seqs))
    if missing:
        raise ValueError(f"{a.name}: sequence not found for {', '.join(missing[:5])}"
                         + (" ..." if len(missing) > 5 else ""))
    return seqs


# ---------------------------------------------------------------------------
# Driver
# ---------------------------------------------------------------------------
@dataclass
class IdentifyInputs:
    targets: Dict[str, sis.AssemblyOutputs]
    sisters: Dict[str, sis.AssemblyOutputs]
    fastas: Dict[str, Path] = field(default_factory=dict)
    bams: Dict[str, Path] = field(default_factory=dict)
    cram_reference: Optional[Path] = None
    derived: Dict[str, Set[str]] = field(default_factory=dict)   # assembly -> assemblies sharing its contigs
    hic: Dict[str, mh.HicInputs] = field(default_factory=dict)   # assembly -> Hi-C BAM and AGPs


def discover_read_alignments(
    targets: Dict[str, sis.AssemblyOutputs],
    fastas: Dict[str, Path],
    given: Dict[str, Path],
) -> Dict[str, Path]:
    """Read alignments the dnadis run kept for targets without one in *given*.

    Per target, the per-haplotype alignment (both haplotypes in one FASTA),
    else the depth alignment, kept in ``<name>_classification/read_depth/``
    (``--keep-depth-bam``), indexed.  With a FASTA for the target in *fastas*,
    only an alignment the run's record ties to that FASTA is used; without
    one, ``identify()`` still drops an alignment whose contig lengths differ.
    """
    from dnadis.analysis.read_depth import (
        HAPLOTYPE_BAM, alignment_assembly,
    )
    found: Dict[str, Path] = {}
    for name, a in targets.items():
        if name in given:
            continue
        d = a.directory / f"{name}_classification" / "read_depth"
        for bam in (d / HAPLOTYPE_BAM, d / "aligned_reads.sorted.bam"):
            if not (bam.exists() and (Path(str(bam) + ".bai").exists()
                                      or Path(str(bam) + ".csi").exists())):
                continue
            if name in fastas:
                recorded = alignment_assembly(bam)
                if recorded != str(Path(fastas[name]).resolve()):
                    logger.info(f"{name}: {bam} was aligned to "
                                f"{recorded or 'an unrecorded FASTA'}, not {fastas[name]}; "
                                f"not used")
                    continue
            logger.info(f"{name}: reads from the dnadis run's alignment {bam}")
            found[name] = bam
            break
    return found


def _run_alignments(
    plan: List[Tuple[str, Path, Path]],
    sisters: Dict[str, sis.SisterAssembly],
    threads: int,
    jobs: int,
    copies: bool,
    executor=None,
    cluster_config=None,
) -> Dict[str, Path]:
    """Run (sister, query FASTA, PAF) alignments, *jobs* at a time.

    With a SLURM executor (``cluster_config.enabled``), each alignment is a
    job sized on the sister's chromosome FASTA.  A sister whose alignment
    fails is logged and left out of the result; when every alignment fails
    (no minimap2, say), RuntimeError is raised, since calls without any
    sister would read as no sister holding the chromosomes.
    """
    if executor is not None and cluster_config is not None and cluster_config.enabled:
        from dnadis.utils.resource_estimation import estimate_sister_alignment_resources

        futs = {}
        for name, query, paf in plan:
            spec = estimate_sister_alignment_resources(sisters[name].chrs_fasta, cluster_config)
            futs[name] = executor.submit(sis.align_sister, query, sisters[name].chrs_fasta,
                                         paf, spec.cores, copies, resource_spec=spec)
        return _collect(futs, copies)
    per_job = max(1, threads // max(1, jobs))
    with ThreadPoolExecutor(max_workers=max(1, jobs)) as ex:
        futs = {name: ex.submit(sis.align_sister, query, sisters[name].chrs_fasta, paf,
                                per_job, copies)
                for name, query, paf in plan}
        return _collect(futs, copies)


def _collect(futs, copies: bool = False) -> Dict[str, Path]:
    """Results of the sister alignments that finished; the failed ones are
    named in one error (a warning for the *copies* pass, whose complete
    failure only leaves copy placement uncalled)."""
    out: Dict[str, Path] = {}
    errors = []
    for name in sorted(futs):
        try:
            out[name] = futs[name].result()
        except Exception as e:
            logger.warning(f"Alignment to sister {name} failed; it is left out: {e}")
            errors.append(e)
    if futs and not out:
        raise RuntimeError(f"every sister alignment failed (first error: {errors[0]})")
    if errors:
        failed = sorted(set(futs) - set(out))
        log = logger.warning if copies else logger.error
        log(f"{'Copy-switch alignments' if copies else 'Alignments'} to {len(failed)} of "
            f"{len(futs)} sisters failed ({', '.join(failed)}); they are left out")
    return out


def _query_files(
    sisters: Dict[str, sis.SisterAssembly],
    regions: List[sis.Region],
    seqs: Dict[Tuple[str, str], str],
    work_dir: Path,
    stem: str,
    derived: Optional[Dict[str, Set[str]]] = None,
) -> List[Tuple[str, Path, Path]]:
    """Per sister: the query FASTA (regions of the other assemblies) and PAF path.

    A sister gets the regions of the other assemblies whose junctions involve
    a subgenome it has, except those of assemblies it is derived from or
    that derive from it (*derived*); sisters with the same set share one
    query file.
    Query files and PAFs are named by the set of regions, so runs with other
    targets sharing the work folder never reuse each other's alignments.
    """
    work_dir.mkdir(parents=True, exist_ok=True)
    (work_dir / "paf").mkdir(exist_ok=True)
    files: Dict[Tuple[str, ...], Tuple[Path, str]] = {}
    plan = []
    for name in sorted(sisters):
        sgs = sisters[name].subgenomes
        mine = [r for r in regions if r.assembly != name
                and sis.holds_subgenome(sgs, r.subgenomes)
                and name not in (derived or {}).get(r.assembly, ())]
        if not mine:
            continue
        key = tuple(r.name for r in mine)
        if key not in files:
            tag = hashlib.sha1("\n".join(key).encode()).hexdigest()[:12]
            path = work_dir / f"{stem}.{tag}.fa"
            sis.write_regions_fasta(mine, seqs, path)
            files[key] = (path, tag)
        path, tag = files[key]
        plan.append((name, path, work_dir / "paf" / f"{stem}.{tag}.{name}.paf.gz"))
    return plan


def read_gaps(path: Path) -> Dict[str, List[Tuple[int, int]]]:
    """contig -> scaffold gaps (``<asm>.gaps.bed``; empty when absent)."""
    out: Dict[str, List[Tuple[int, int]]] = {}
    if not path.exists():
        return out
    with path.open() as fh:
        for line in fh:
            f = line.split("\t")
            if len(f) >= 3 and not line.startswith(("#", "track")):
                out.setdefault(f[0], []).append((int(f[1]), int(f[2])))
    return out


def _partner_segments(
    junctions: Dict[str, List[Junction]],
    partners: Dict[str, Dict[str, str]],
    probe_of: Dict[Tuple[str, str], str],
    interval_of: Dict[Tuple[str, str], Tuple[int, int]],
    probes: Dict[str, sis.Region],
    seqs: Dict[Tuple[str, str], str],
    work_dir: Path,
    params: IdentifyParams,
) -> Dict[Tuple[str, str], Tuple[int, int]]:
    """Segment each pair of partner junctions shares at the break.

    The probes (break interval +- ``probe_flank``) of the two partner
    contigs are aligned to each other; the longest alignment at
    ``partner_identity`` or more, at least ``shared_min_bp`` long and within
    ``repeat_edge_tol`` of both break intervals, is the shared segment.
    Partners need not be reciprocal (each junction names its closest one):
    every pair is aligned once, and a junction takes the segment of the
    pair with its own partner.
    """
    out: Dict[Tuple[str, str], Tuple[int, int]] = {}
    tol = params.repeat_edge_tol
    for name in sorted(partners):
        mine = partners[name]
        for jid, pid in sorted({tuple(sorted(x)) for x in mine.items()}):
            a, b = (name, jid), (name, pid)
            if a not in probe_of or b not in probe_of:
                continue
            pa, pb = probes[probe_of[a]], probes[probe_of[b]]
            hits = sis.align_pair(seqs[(name, pa.contig)][pa.start:pa.end],
                                  seqs[(name, pb.contig)][pb.start:pb.end],
                                  work_dir / "partners", f"{name}.{jid}.{pid}".replace(":", "_"))
            (alo, ahi), (blo, bhi) = interval_of[a], interval_of[b]
            best = None
            for qs, qe, ts, te, ident in hits:
                qs, qe, ts, te = qs + pa.start, qe + pa.start, ts + pb.start, te + pb.start
                if ident < params.partner_identity or qe - qs < params.shared_min_bp:
                    continue
                if not (qs < ahi + tol and qe > alo - tol and ts < bhi + tol and te > blo - tol):
                    continue
                if best is None or (qe - qs, -qs) > (best[1] - best[0], -best[0]):
                    best = (qs, qe, ts, te)
            if best:
                if mine.get(jid) == pid:
                    out[a] = (best[0], best[1])
                if mine.get(pid) == jid:
                    out[b] = (best[2], best[3])
    return out


def _sister_units(
    name: str, j: Junction, sister_asms: Dict[str, sis.SisterAssembly],
    region_hits: Dict[str, List[sis.Hit]], p: sis.SisterParams,
    derived: Optional[Dict[str, Set[str]]] = None,
    copy_hits: Optional[Dict[str, List[sis.Hit]]] = None,
) -> List[sis.UnitEvidence]:
    """Evidence of every eligible sister unit (``SisterAssembly.covers``);
    assemblies derived from the target's contigs, or it from theirs, are
    skipped, and units of assemblies derived from one another share a source.

    At a copy switch, the flank identities of the units of an assembly with
    two or more units come from *copy_hits* (sister -> the region's
    alignments with secondaries, ``sis.flank_identities``) and are None for
    a sister missing from it: primary alignments put a flank on one copy
    only, an arbitrary one where the copies are nearly identical."""
    skip = {name} | (derived or {}).get(name, set())
    source = sis.sources(sister_asms, derived or {})
    sides = [(j.left.ref_id, j.left.subgenome), (j.right.ref_id, j.right.subgenome)]
    units = []
    inputs = []
    for sname in sorted(sister_asms):
        if sname in skip:
            continue
        s = sister_asms[sname]
        h = region_hits.get(sname, [])
        for label, contigs in sorted(s.units(j.subgenomes).items()):
            if s.covers(label, sides, p.min_chrom_frac):
                ev = sis.evaluate_unit(j, h, label, contigs, p)
                ev.source = source[sname] + label[len(sname):]
                ev.assembly, ev.assembly_source = sname, source[sname]
                units.append(ev)
                inputs.append((h, label, contigs))
    # flanks either side of the switch the stopping units show; a unit that
    # finds no contig on a side it had one on keeps its first evaluation
    flanks = sis.refined_flanks(j, units, p.flank, p.min_flank_bp, p.close_identity_delta)
    if flanks is not None:
        for i, (h, label, contigs) in enumerate(inputs):
            ev = sis.evaluate_unit(j, h, label, contigs, p, flanks=flanks)
            old = units[i]
            if (ev.left_contig or not old.left_contig) and (ev.right_contig or not old.right_contig):
                ev.source, ev.assembly, ev.assembly_source = (
                    old.source, old.assembly, old.assembly_source)
                units[i] = ev
    if j.kind == COPY_SWITCH:
        _copy_identities(j, units, [c for _, _, c in inputs], flanks, copy_hits, p)
    return units


def _copy_identities(
    j: Junction, units: List[sis.UnitEvidence], contigs: List[Set[str]],
    flanks: Optional[Tuple[Tuple[int, int], Tuple[int, int]]],
    copy_hits: Optional[Dict[str, List[sis.Hit]]], p: sis.SisterParams,
) -> None:
    """Flank identities of the units of each assembly with two or more units,
    from *copy_hits* (see ``_sister_units``).  All units of an assembly are
    measured on the same flanks: the refined ones, unless a unit with a
    contig on a side finds none there, then the junction's own."""
    n_units = Counter(u.assembly for u in units)
    by_asm: Dict[str, List[int]] = {}
    for i, u in enumerate(units):
        if n_units[u.assembly] >= 2:
            by_asm.setdefault(u.assembly, []).append(i)
    for asm, idx in by_asm.items():
        for i in idx:
            units[i].left_identity = units[i].right_identity = None
        if copy_hits is None or asm not in copy_hits:
            continue
        for f in [flanks, sis.junction_flanks(j, p.flank)] if flanks else [
                sis.junction_flanks(j, p.flank)]:
            got = [sis.flank_identities(copy_hits[asm], contigs[i], f, p) for i in idx]
            if f is not flanks or all(
                    (li is not None or not units[i].left_contig)
                    and (ri is not None or not units[i].right_contig)
                    for i, (li, ri) in zip(idx, got)):
                break
        for i, (li, ri) in zip(idx, got):
            units[i].left_identity, units[i].right_identity = li, ri


def _call_read_evidence(
    bam, jc: JunctionCall, repeats: Sequence[Tuple[int, int, int]], p: rd.ReadParams, name: str,
    keep_out: Sequence[Tuple[int, int]] = (),
) -> Optional[List[Optional[rd.ReadEvidence]]]:
    """Read evidence at each break of *jc*; None when the reads cannot be
    used.  *keep_out*: scaffold gaps and the other junctions' intervals on
    the contig, where reads end whatever *jc* is."""
    j = jc.junction
    evs = []
    try:
        for b, bounds in zip(jc.breaks, _split_bounds(jc.breaks)):
            # a single break: reads through every point of its interval;
            # a repeat break: reads across the whole shared segment
            segment = b.kind != "single" and jc.core is not None
            span = (jc.core[1], jc.core[2]) if segment else (b.lo, b.hi)
            edge = edge_window(b, repeats, p.flank)
            evs.append(rd.read_evidence(bam, j.contig, b.lo, b.hi, span[0], span[1],
                                        p, b.tandem, segment, bounds, edge, keep_out))
    except Exception as e:  # e.g. a contig missing from the alignment
        logger.warning(f"{name} {j.junction_id}: reads not used: {e}")
        return None
    return evs


def _other_intervals(jc: JunctionCall, calls: Sequence[JunctionCall]) -> List[Tuple[int, int]]:
    """Break intervals (with their segments) of the other junctions on *jc*'s
    contig: control windows for its expected read count keep out of them."""
    out = []
    for o in calls:
        if o is jc or o.junction.contig != jc.junction.contig:
            continue
        lo = min([b.lo for b in o.breaks] + ([o.core[1]] if o.core else []))
        hi = max([b.hi for b in o.breaks] + ([o.core[2]] if o.core else []))
        out.append((lo, hi))
    return out


def _warn_low_mapq(name: str, calls: Sequence[JunctionCall], floor: float = 0.2,
                   haplotypes: bool = False) -> None:
    """Warn when reads place with a low MAPQ around the breaks generally (two
    haplotypes in one FASTA, say): expected read counts are then near 0 and
    every such break is ``reads_uninformative``.  *haplotypes*: the contig
    names give haplotypes and the reads were aligned to all of them at once."""
    shares = sorted(w.control_share for jc in calls for w in jc.power
                    if w is not None and w.control_share is not None)
    if len(shares) >= 3 and shares[len(shares) // 2] < floor:
        hint = ("; the contig names give two haplotypes: align the reads to each "
                "haplotype separately (dnadis --haplotype-alignment, whose alignment "
                "misjoin identify finds in the results folder)" if haplotypes else "")
        logger.warning(
            f"{name}: around the breaks, a median {shares[len(shares) // 2]:.0%} of reads "
            f"align with MAPQ >= the read threshold; reads cannot test these joins (two "
            f"copies of the sequence in the assembly, such as both haplotypes in one "
            f"FASTA, put reads at MAPQ 0){hint}")


def _haplotypes_in_one_alignment(bam) -> bool:
    """Whether *bam*'s contig names give two or more haplotypes (default
    pattern) while it is not a per-haplotype alignment (each read aligned once
    over all of them)."""
    from dnadis.analysis.read_depth import HAPLOTYPE_BAM
    from dnadis.utils.haplotypes import haplotype_groups
    try:
        fn = bam.filename
        if Path(fn.decode() if isinstance(fn, bytes) else fn).name == HAPLOTYPE_BAM:
            return False
        return haplotype_groups(dict(zip(bam.references, bam.lengths))) is not None
    except (AttributeError, TypeError, ValueError):
        return False


def _copy_switch_hits(
    junctions: Dict[str, List[Junction]],
    regions: List[sis.Region],
    sister_asms: Dict[str, sis.SisterAssembly],
    seqs: Dict[Tuple[str, str], str],
    work_dir: Path,
    threads: int,
    jobs: int,
    derived: Dict[str, Set[str]],
    executor=None,
    cluster_config=None,
) -> Dict[str, Dict[str, List[sis.Hit]]]:
    """sister -> region name -> alignments with secondaries, for the regions
    of copy switches and the sisters holding their subgenomes in two or
    more units (see ``_sister_units``).  A failed alignment leaves the
    sister out, so its copy placement is not called."""
    found = (sis.region_for(regions, name, j) for name, js in junctions.items()
             for j in js if j.kind == COPY_SWITCH)
    wanted = list({r.name: r for r in found if r is not None}.values())
    multi = {n: s for n, s in sister_asms.items() if len(s.units(sorted(s.subgenomes))) >= 2}
    if not wanted or not multi:
        return {}
    plan = _query_files(multi, wanted, seqs, work_dir, "copies", derived)
    if not plan:
        return {}
    logger.info(f"Aligning {len(wanted)} copy-switch regions to {len(plan)} sister "
                f"assemblies with secondaries")
    try:
        pafs = _run_alignments(plan, multi, threads, jobs, copies=True,
                               executor=executor, cluster_config=cluster_config)
    except RuntimeError as e:
        logger.warning(f"Copy-switch alignments failed; copy placement is not called: {e}")
        return {}
    by_name = {r.name: r for r in wanted}
    return {name: sis.parse_sister_paf(paf, by_name) for name, paf in pafs.items()}



def _with_drops(calls: List[JunctionCall], dcalls: List[JunctionCall]) -> List[JunctionCall]:
    """*calls* in their order, each contig's Hi-C drop calls (by position)
    after its last one; drops of contigs without a reference junction last."""
    by_contig: Dict[str, List[JunctionCall]] = {}
    for jc in sorted(dcalls, key=lambda jc: (jc.junction.contig, jc.junction.start)):
        by_contig.setdefault(jc.junction.contig, []).append(jc)
    last = {jc.junction.contig: i for i, jc in enumerate(calls)}
    out: List[JunctionCall] = []
    for i, jc in enumerate(calls):
        out.append(jc)
        if last[jc.junction.contig] == i:
            out.extend(by_contig.pop(jc.junction.contig, []))
    for c in sorted(by_contig):
        out.extend(by_contig[c])
    return out


def identify(
    inputs: IdentifyInputs,
    work_dir: Path,
    params: IdentifyParams,
    threads: int = 4,
    jobs: int = 1,
    use_sisters: bool = True,
    contigs: Optional[Dict[str, Set[str]]] = None,
    executor=None,
    cluster_config=None,
    out_dirs: Optional[Dict[str, Path]] = None,
) -> Dict[str, List[JunctionCall]]:
    """Call every junction of every target assembly.

    *contigs* (assembly -> input contig names) limits the calls to those
    contigs and the contigs of their partner junctions (``find_partners``),
    so a call on a listed contig is the one an unrestricted run makes: every
    junction on a listed contig is kept, since short inserts and nested runs
    are judged from a contig's neighbouring junctions, and a partner's
    shared segment can set two breaks.  *executor*/*cluster_config* submit
    the sister alignments as SLURM jobs (see ``_run_alignments``).

    With Hi-C or AGP inputs (*inputs.hic*), the AGP joins count as scaffold
    gaps, junctions at curator joins are kept, and Hi-C verdicts apply
    (``hic.py``); ``<name>.hic_joins.tsv``, ``<name>.hic_ends.tsv`` and
    ``<name>.agp_edits.tsv`` go to *out_dirs* (default: each assembly's
    folder).  With a Hi-C BAM and ``params.hic_candidates``, drops of cis
    contacts inside contigs are proposed as junctions too (``drops.py``);
    their calls follow their contig's others (``_with_drops()``).
    """
    check_params(params)
    junctions: Dict[str, List[Junction]] = {}
    partners: Dict[str, Dict[str, str]] = {}
    blocks_of: Dict[str, Dict[str, List[Block]]] = {}
    scanned: Dict[str, Optional[Set[str]]] = {}
    for name in sorted(inputs.targets):
        a = inputs.targets[name]
        _, chromosomes = read_reference_lengths(a.directory.parent)
        blocks_of[name] = read_macro_blocks(a.macro_blocks, chromosomes)
        js = find_junctions(blocks_of[name],
                            params.min_block_bp, params.min_side_bp, params.ref_span_gate,
                            params.min_copy_repeat_bp, params.min_copy_side_bp,
                            params.min_copy_repeat_frac, params.max_insert_bp)
        scanned[name] = None
        if contigs is not None:
            keep = set(contigs.get(name, set()))
            by_id = {j.junction_id: j for j in js}
            # the partners of listed junctions (a shared segment sets breaks)
            keep |= {by_id[pid].contig for jid, pid in find_partners(
                js, params.partner_max_ref_dist).items() if by_id[jid].contig in keep}
            js = [j for j in js if j.contig in keep]
            scanned[name] = keep
        junctions[name] = js
        partners[name] = find_partners(js, params.partner_max_ref_dist)
        n_copy = sum(j.kind == COPY_SWITCH for j in js)
        logger.info(f"{name}: {len(js)} junctions ({n_copy} copy switches) in "
                    f"{len({j.contig for j in js})} contigs")

    gaps = {name: read_gaps(inputs.targets[name].path("gaps.bed")) for name in junctions}
    gaps_bed = {name: {c: list(g) for c, g in gs.items()} for name, gs in gaps.items()}
    hic: Dict[str, mh.AssemblyHic] = {}
    for name in junctions:
        hi = inputs.hic.get(name)
        if hi is None or (hi.bam is None and hi.agp is None):
            continue
        out_dir = (out_dirs or {}).get(name, inputs.targets[name].directory)
        hic[name] = mh.prepare(name, inputs.targets[name].directory, hi, params.hic, threads,
                               executor, cluster_config, out_dir=out_dir, work_dir=work_dir)
        for c, gs in hic[name].join_gaps().items():
            gaps[name].setdefault(c, []).extend(gs)

    # Hi-C drops inside contigs: junctions of their own
    drop_js: Dict[str, List[Junction]] = {}
    drop_of: Dict[str, Dict[str, object]] = {}
    if params.hic_candidates:
        for name in sorted(hic):
            ah = hic[name]
            if ah.evidence is None:
                continue
            scan = drops.scan_contigs(
                sis.read_contig_summary(inputs.targets[name].contig_summary), scanned[name])
            drop_js[name], drop_of[name] = drops.propose(
                ah.evidence, ah.lengths, blocks_of[name], junctions[name], gaps[name],
                params.repeat_edge_tol, scan)
            n_low = sum(d.pairs == "any_mapq" for d in drop_of[name].values())
            logger.info(f"{name}: {len(drop_js[name])} Hi-C contact drops inside contigs "
                        f"away from reference junctions ({n_low} from pairs at any MAPQ)")

    sister_asms: Dict[str, sis.SisterAssembly] = {}
    if use_sisters:
        for name in sorted(inputs.sisters):
            s = sis.load_sister(inputs.sisters[name], params.min_block_bp)
            if s is not None:
                sister_asms[name] = s
    has_sisters = any(set(sister_asms) - {t} for t in junctions)

    units: Dict[Tuple[str, str], List[sis.UnitEvidence]] = {}
    repeats: Dict[Tuple[str, str], List[Tuple[int, int, int]]] = {}
    shared: Dict[Tuple[str, str], Tuple[int, int]] = {}
    seqs: Dict[Tuple[str, str], str] = {}
    for name in junctions:
        wanted = {j.contig for j in junctions[name] + drop_js.get(name, [])}
        if wanted:
            got = load_contig_sequences(inputs.targets[name], wanted, inputs.fastas.get(name))
            seqs.update({(name, c): s for c, s in got.items()})

    def sister_pass(js_by: Dict[str, List[Junction]], stem: str, probe_stem: str,
                    what: str, with_partners: bool) -> None:
        """Sister units of every junction of *js_by*, and the repeat copies
        (and, *with_partners*, partner segments) around their breaks."""
        sp = params.sisters
        regions = sis.build_regions(js_by, sp.flank)
        plan = _query_files(sister_asms, regions, seqs, work_dir, stem, inputs.derived)
        logger.info(f"Aligning {len(regions)} {what} to {len(plan)} sister assemblies")
        pafs = _run_alignments(plan, sister_asms, threads, jobs, copies=False,
                               executor=executor, cluster_config=cluster_config)
        # a sister whose alignment failed would count as absent everywhere
        for failed in {n for n, _, _ in plan} - set(pafs):
            sister_asms.pop(failed, None)
        by_name = {r.name: r for r in regions}
        hits = {name: sis.parse_sister_paf(paf, by_name) for name, paf in pafs.items()}
        copy_hits = _copy_switch_hits(js_by, regions, sister_asms, seqs, work_dir,
                                      threads, jobs, inputs.derived, executor, cluster_config)

        # sister units per junction; probes around the break for repeat copies
        probes: List[sis.Region] = []
        probe_of: Dict[Tuple[str, str], str] = {}
        interval_of: Dict[Tuple[str, str], Tuple[int, int]] = {}
        for name, js in js_by.items():
            for j in js:
                region = sis.region_for(regions, name, j)
                rh = {s: hits[s].get(region.name, []) for s in hits} if region else {}
                key = (name, j.junction_id)
                ch = None
                if region and j.kind == COPY_SWITCH:
                    ch = {s: copy_hits[s].get(region.name, []) for s in copy_hits}
                units[key] = _sister_units(name, j, sister_asms, rh, sp, inputs.derived, ch)
                if any(u.status in ("carries", "nearby") for u in units[key]):
                    continue
                breaks, core = locate_breaks(j, units[key], params.shared_min_bp,
                                             sp.close_identity_delta)
                lo = min([b.lo for b in breaks] + ([core[1]] if core else []))
                hi = max([b.hi for b in breaks] + ([core[2]] if core else []))
                interval_of[key] = (lo, hi)
                lo, hi = max(0, lo - sp.probe_flank), min(j.contig_len, hi + sp.probe_flank)
                if hi - lo > params.max_probe_bp:
                    continue
                r = sis.Region(f"probe{sis._SEP}{name}{sis._SEP}{j.contig}{sis._SEP}{lo}-{hi}",
                               name, j.contig, lo, hi, j.subgenomes)
                if r.name not in {x.name for x in probes}:
                    probes.append(r)
                probe_of[key] = r.name
        if probes:
            plan = _query_files(sister_asms, probes, seqs, work_dir, probe_stem, inputs.derived)
            logger.info(f"Counting sister copies around {len(probes)} breaks")
            pafs = _run_alignments(plan, sister_asms, threads, jobs, copies=True,
                                   executor=executor, cluster_config=cluster_config)
            by_name = {r.name: r for r in probes}
            probe_hits = {name: sis.parse_sister_paf(paf, by_name) for name, paf in pafs.items()}
            for key, pname in probe_of.items():
                pr = by_name[pname]
                skip = {key[0]} | inputs.derived.get(key[0], set())
                per_sister = {s: h.get(pname, []) for s, h in probe_hits.items()
                              if s not in skip and sis.holds_subgenome(
                                  sister_asms[s].subgenomes, pr.subgenomes)}
                prof = sis.copy_profile(per_sister, pr.start, pr.end, sp)
                repeats[key] = sis.repeat_runs(prof, params.repeat_min_copies,
                                               params.shared_min_bp, sp.profile_bin)
            if with_partners:
                shared.update(_partner_segments(js_by, partners, probe_of, interval_of,
                                                by_name, seqs, work_dir, params))

    if has_sisters and any(junctions.values()):
        sister_pass(junctions, "regions", "probes", "junction regions", True)
    if has_sisters and any(drop_js.values()):
        try:
            sister_pass(drop_js, "hic_regions", "hic_probes", "Hi-C drop regions", False)
        except RuntimeError as e:
            logger.warning(f"Sister alignments of the Hi-C drops failed; they are called "
                           f"without sisters: {e}")

    read_params = junction_read_params(params)
    out: Dict[str, List[JunctionCall]] = {}
    for name, js in junctions.items():
        bam = None
        if name in inputs.bams:
            try:
                bam = rd.open_alignments(inputs.bams[name], inputs.cram_reference)
            except Exception as e:
                logger.warning(f"{name}: cannot open {inputs.bams[name]}; calls without "
                               f"reads: {e}")
        if bam is not None:
            # reads aligned to another assembly can share contig names
            # (hifiasm ptg000001l...); its lengths tell them apart
            wrong = sorted({j.contig for j in js + drop_js.get(name, [])
                            if j.contig in bam.references
                            and bam.get_reference_length(j.contig) != j.contig_len})
            if wrong:
                logger.warning(f"{name}: {inputs.bams[name]} was not aligned to this "
                               f"assembly ({', '.join(wrong[:3])}: other lengths); "
                               f"calls without reads")
                bam.close()
                bam = None
        with_reads = bam is not None
        calls = []
        for j in js:
            key = (name, j.junction_id)
            jc = decide(name, j, units.get(key, []), params, repeats.get(key, []),
                        shared.get(key), gaps[name].get(j.contig, []))
            jc.partner = partners[name].get(j.junction_id, "")
            mark_tandem(jc, seqs.get((name, j.contig)), params.reads)
            mark_telomere(jc, seqs.get((name, j.contig)), params)
            calls.append(jc)
        mark_short_inserts(calls, params.max_insert_bp)
        mark_nested_edges(calls)
        dcalls = []
        for j in drop_js.get(name, []):
            key = (name, j.junction_id)
            jc = decide(name, j, units.get(key, []), params, repeats.get(key, []),
                        None, gaps[name].get(j.contig, []))
            jc.hic_drop = drop_of[name].get(j.junction_id)
            drops.mark(jc, jc.hic_drop)
            mark_tandem(jc, seqs.get((name, j.contig)), params.reads)
            mark_telomere(jc, seqs.get((name, j.contig)), params)
            dcalls.append(jc)
        if bam is not None:
            # intervals change only once every call has its evidence, which
            # keeps out of the other calls' intervals
            read_evs = []
            for jc in calls + dcalls:
                key = (name, jc.junction.junction_id)
                j_gaps = gaps[name].get(jc.junction.contig, [])
                others = _other_intervals(jc, calls if jc.hic_drop is None else calls + dcalls)
                evs = _call_read_evidence(bam, jc, repeats.get(key, []), read_params, name,
                                          j_gaps + others)
                read_evs.append((jc, evs, repeats.get(key, []), j_gaps, others))
            for jc, evs, reps, j_gaps, others in read_evs:
                if evs is not None:
                    use_reads(bam, jc, evs, seqs.get((name, jc.junction.contig)), reps, j_gaps,
                              others, read_params, params, name)
            hic_on = name in hic and hic[name].evidence is not None
            for jc in calls:
                if _needs_power(jc, hic_on):
                    jc.power = break_power(
                        bam, jc, seqs.get((name, jc.junction.contig)),
                        gaps[name].get(jc.junction.contig, []),
                        _other_intervals(jc, calls), params, name)
            for jc in dcalls:
                if _needs_power(jc, False):
                    jc.power = break_power(
                        bam, jc, seqs.get((name, jc.junction.contig)),
                        gaps[name].get(jc.junction.contig, []),
                        _other_intervals(jc, calls + dcalls), params, name)
            for jc in calls + dcalls:
                mark_low_mapq_span(jc, params)
            _warn_low_mapq(name, calls + dcalls, haplotypes=_haplotypes_in_one_alignment(bam))
            bam.close()
        ah = hic.get(name)
        if ah is not None and ah.evidence is not None:
            rows = mh.test_points(calls, ah, gaps_bed[name], params.repeat_edge_tol)
            for jc in calls:
                mh.apply_hic(jc, params.keep_scaffold_gaps)
            n = {v: sum(r.evidence is not None and r.evidence.verdict == v for r in rows)
                 for v in ("supports", "contradicts", "uninformative")}
            n_rows = len(rows)
            if dcalls:
                # Hi-C proposed these: its verdicts are reported, not applied
                mh.test_points(dcalls, ah, gaps_bed[name], params.repeat_edge_tol, joins=False)
                rows = sorted(rows + mh.call_rows_of(dcalls, HIC_DROP),
                              key=lambda r: (r.seq, r.start))
            logger.info(f"{name}: Hi-C at {n_rows} input joins: {n['supports']} supported, "
                        f"{n['contradicts']} contradicted, {n['uninformative']} uninformative")
        for jc in calls:
            apply_read_power(jc, with_reads, params)
            mh.apply_curator(jc, ah, params.repeat_edge_tol)
            mh.mark_curator_breaks(jc, ah, params.repeat_edge_tol)
        for jc in dcalls:
            apply_read_power(jc, with_reads, params)
            drops.apply_precaution(jc)
            mh.apply_curator(jc, ah, params.repeat_edge_tol)
            mh.mark_curator_breaks(jc, ah, params.repeat_edge_tol)
        if ah is not None and ah.evidence is not None:
            # after the read rules and curator edits: rows show the final calls
            out_dir = (out_dirs or {}).get(name, inputs.targets[name].directory)
            mh.write_joins_tsv(name, rows, ah, out_dir / f"{name}.hic_joins.tsv")
            mh.write_ends_tsv(name, ah, out_dir / f"{name}.hic_ends.tsv")
        if dcalls:
            n_break = sum(jc.action == "break" for jc in dcalls)
            logger.info(f"{name}: {len(dcalls)} Hi-C drop calls, {n_break} broken on read "
                        f"evidence")
        out[name] = _with_drops(calls, dcalls)
    return out
