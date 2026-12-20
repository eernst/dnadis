"""Misjoin candidates where Hi-C cis contacts drop inside a contig.

Junctions (``junctions.py``) come from switches between reference
chromosomes along a contig's macro blocks, so a misjoined segment that
barely aligns to the reference (a head of another lineage's chromosome
with a few tens of kb aligned over several hundred kb, say) gives none.
With a Hi-C contact index (``--hic``), every input sequence is scanned for
drops of cis contacts (``hic.evidence.HicEvidence.scan_drops``, as YaHS
contig error correction finds them), and each drop is proposed as a
junction of type ``hic_drop`` (ids ``<contig>:h<n>``), then tested by
sisters and reads like any other.

* **Where.** In contigs of nuclear classes (not organelle, rDNA, cobiont or
  circular-element contigs: ``NOT_SCANNED``), inside the stretches between
  gaps and AGP joins only (those
  joins are tested in ``hic_joins.tsv``), at least ``drop_min_side`` from
  either end of the stretch, and not within the smallest Hi-C window of a
  reference junction's interval on the same contig (that junction is tested
  there already).
* **Sides.** Each side is the contig from the drop to the nearest gap,
  junction interval or other drop.  Its chromosome is the reference
  chromosome with the most macro-block bp on it (any block size: such a
  head often carries 10-30 kb of its source chromosome); a side with no
  macro block has none (empty ``ref_id``), and sisters of every subgenome
  test it.
* **Calls.** ``decide()`` as for any junction; a candidate with no sister
  evidence is ``hic_only`` (rather than ``reference_only``).
* **Precaution.** Hi-C proposed the candidate, so its own contradiction does
  not confirm a break (no ``hic_contradicts``, so ``apply_read_power()``
  does not take it as confirmed): a ``break`` stands only on reads that
  split it (``reads_split``, ``reads_one_edge``) or, when sisters contradict
  it, on reads absent where they would cross a real join
  (``reads_absent``).  Any other ``break`` goes to ``review`` (flag
  ``hic_drop_unconfirmed``): YaHS contig error correction alone cuts
  continuous sequence that dozens of reads span.

Candidates are kept apart from the reference junctions throughout (their
own sister query files, Hi-C pass and read-power windows), so the calls of
the reference junctions do not change; partners, borrowed read verdicts,
short inserts and nested runs concern reference junctions only.
"""
from __future__ import annotations

from typing import Dict, List, Optional, Sequence, Tuple

from dnadis.hic import evidence as he
from dnadis.misjoin import sisters as sis
from dnadis.misjoin.junctions import (
    ANY_SUBGENOME,
    HIC_DROP,
    Block,
    Junction,
    Side,
    _end_pos,
    _start_pos,
    weighted_identity,
)

# classes whose contigs are not scanned: not nuclear sequence, and their own
# structure (organelle recombination, rDNA arrays, another genome) is no
# misjoin of the assembly's chromosomes
NOT_SCANNED = frozenset({"organelle_complete", "organelle_partial", "organelle_fragment",
                         "rDNA", "cobiont", "circular_element"})
FLAG = "hic_drop"
FLAG_LOW_MAPQ = "hic_drop_low_mapq"
FLAG_UNCONFIRMED = "hic_drop_unconfirmed"
HIC_ONLY = "hic_only"
_READ_CONFIRMED = ("reads_split", "reads_one_edge")


def _junction_interval(j: Junction) -> Tuple[int, int]:
    s0, e0 = sis.switch_interval(j)
    return min(j.start, s0), max(j.end, e0)


def _side(blocks: Sequence[Block], lo: int, hi: int, left: bool) -> Side:
    """The side of a drop over the contig's [lo, hi)."""
    inside = [b for b in blocks if lo <= (b.qstart + b.qend) / 2 < hi]
    aligned = sum(b.union_bp for b in inside)
    per: Dict[str, int] = {}
    for b in inside:
        per[b.ref_id] = per.get(b.ref_id, 0) + b.union_bp
    if not per:
        return Side(ref_id="", subgenome=ANY_SUBGENOME, ref_pos=None, strand="",
                    aligned_bp=0, qstart=lo, qend=hi, ref_start=None, ref_end=None)
    ref = max(per, key=lambda r: (per[r], r))
    mine = [b for b in inside if b.ref_id == ref]
    near = (max(mine, key=lambda b: (b.qend, b.union_bp, b.qstart)) if left
            else min(mine, key=lambda b: (b.qstart, -b.union_bp, b.qend)))
    return Side(
        ref_id=ref, subgenome=near.subgenome,
        ref_pos=_end_pos(near) if left else _start_pos(near), strand=near.strand,
        aligned_bp=aligned, qstart=lo, qend=hi,
        ref_start=min(b.ref_start for b in mine), ref_end=max(b.ref_end for b in mine),
        identity=weighted_identity(mine),
    )


def propose(
    ev: he.HicEvidence,
    lengths: Dict[str, int],
    blocks: Dict[str, List[Block]],
    junctions: Sequence[Junction],
    gaps: Dict[str, List[Tuple[int, int]]],
    edge_tol: int,
    contigs: Optional[set] = None,
) -> Tuple[List[Junction], Dict[str, he.Drop]]:
    """Hi-C drop junctions of one assembly, and the drop of each (by
    junction id).  *gaps*: per sequence, its gaps and AGP joins; *junctions*:
    the reference junctions; *contigs* limits the scan."""
    exclude = {s: list(g) for s, g in gaps.items()}
    window = ev.p.windows[0]
    cache: Dict = {}
    out: List[Junction] = []
    drops: Dict[str, he.Drop] = {}
    by_contig: Dict[str, List[Junction]] = {}
    for j in junctions:
        by_contig.setdefault(j.contig, []).append(j)
    for seq in ev.idx.names:
        if contigs is not None and seq not in contigs:
            continue
        found = ev.scan_drops(seq, gaps.get(seq, []), edge_tol, exclude, cache)
        held = [_junction_interval(j) for j in by_contig.get(seq, [])]
        found = [d for d in found
                 if not any(d.lo <= e + window and d.hi >= s - window for s, e in held)]
        if not found:
            continue
        length = lengths.get(seq, ev.idx.lengths[ev.idx.seq_index(seq)])
        # sides end at gaps, reference junction intervals and other drops
        marks = sorted([x for g in gaps.get(seq, []) for x in g]
                       + [x for iv in held for x in iv]
                       + [x for d in found for x in (d.lo, d.hi)])
        for n, d in enumerate(found, start=1):
            lo = max([0] + [x for x in marks if x < d.lo])
            hi = min([length] + [x for x in marks if x > d.hi])
            bs = blocks.get(seq, [])
            j = Junction(contig=seq, contig_len=length, index=n,
                         left=_side(bs, lo, d.lo, left=True),
                         right=_side(bs, d.hi, hi, left=False),
                         start=d.lo, end=d.hi, kind=HIC_DROP)
            out.append(j)
            drops[j.junction_id] = d
    return out, drops


def scan_contigs(summary_rows: Sequence[dict], keep: Optional[set] = None) -> set:
    """Contigs (original names) to scan: those of a class not in
    ``NOT_SCANNED``, within *keep* when given."""
    out = {r["original_name"] for r in summary_rows
           if r.get("original_name") and r.get("classification") not in NOT_SCANNED}
    return out if keep is None else out & set(keep)


def mark(jc, drop: Optional[he.Drop]) -> None:
    """Flags and call name of a drop junction's call, after ``decide()``."""
    jc.flags.insert(0, FLAG)
    if drop is not None and drop.pairs == "any_mapq":
        jc.flags.insert(1, FLAG_LOW_MAPQ)
    if jc.call == "reference_only":
        jc.call = HIC_ONLY


def apply_precaution(jc) -> None:
    """After ``apply_read_power()``: a drop's ``break`` stands only on reads
    (split reads, or reads absent where sisters contradict the join)."""
    if jc.action != "break":
        return
    if any(f in jc.flags for f in _READ_CONFIRMED):
        return
    if "reads_absent" in jc.flags and jc.call in ("misjoin", "repeat_misjoin"):
        return
    jc.action, jc.confidence = "review", "low"
    jc.flags.append(FLAG_UNCONFIRMED)


def evidence_text(drop: Optional[he.Drop]) -> str:
    if drop is None:
        return ""
    what = "unique" if drop.pairs == "unique" else "any-MAPQ (flanks placed at low MAPQ)"
    return (f"Hi-C cis contacts drop at {drop.lo:,}-{drop.hi:,}: {drop.n} {what} pairs cross "
            f"within {drop.h // 1000} kb vs {drop.expected:.0f} expected, {drop.n_long} within "
            f"{drop.h_long // 1000} kb vs {drop.expected_long:.0f}")
