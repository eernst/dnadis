"""Hi-C and AGP evidence for misjoin calls (``identify()``).

Per target assembly with ``--hic`` and/or ``--assembly-agp``:

* the assembly AGP (resolved through ``--assembly-agp-baseline`` and
  ``--hic-agp`` down to leaf components) gives the input joins: every
  boundary between two leaf segments, with or without a gap line.  They join
  the scaffold gaps of ``gaps.bed`` in break placement, and are tested for
  Hi-C support;
* against ``--assembly-agp-baseline`` it gives curator joins and breaks
  (``agp.curator_edits()``, written to ``<name>.agp_edits.tsv``).  A junction
  whose break lies at a curator join is kept (``high``, flag
  ``curator_join``);
* the Hi-C BAM gives a contact index (``hic.contacts``, cached in the misjoin
  work folder as ``hic/<name>.<bam>.contacts.npz``) and per break and join a verdict
  (``hic.evidence``), applied by ``apply_hic()``, and the tables
  ``<name>.hic_joins.tsv`` and ``<name>.hic_ends.tsv``.
"""
from __future__ import annotations

import csv
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

from dnadis.hic import agp as ag
from dnadis.hic import contacts as hc
from dnadis.hic import evidence as he
from dnadis.utils.logging_config import get_logger

logger = get_logger("misjoin")

HIC_DIR = "hic"


@dataclass
class HicInputs:
    """Per assembly: the Hi-C BAM and the AGPs (any may be None)."""

    bam: Optional[Path] = None
    hic_agp: Optional[Path] = None
    agp: Optional[Path] = None
    baseline: Optional[Path] = None


@dataclass
class HicSettings:
    index: hc.IndexParams = field(default_factory=hc.IndexParams)
    evidence: he.HicParams = field(default_factory=he.HicParams)
    agp_snap_bp: int = 50_000


@dataclass
class AssemblyHic:
    name: str
    lengths: Dict[str, int]
    joins: List[ag.Join] = field(default_factory=list)
    edits: List[ag.AgpEdit] = field(default_factory=list)
    curator_joins: Dict[str, List[Tuple[int, int]]] = field(default_factory=dict)
    evidence: Optional[he.HicEvidence] = None

    def join_gaps(self) -> Dict[str, List[Tuple[int, int]]]:
        out: Dict[str, List[Tuple[int, int]]] = {}
        for j in self.joins:
            out.setdefault(j.obj, []).append((j.start, j.end))
        return out


def input_lengths(contig_summary: Path) -> Dict[str, int]:
    """Input sequence -> length, from ``contig_summary.tsv`` (original names)."""
    out: Dict[str, int] = {}
    with open(contig_summary) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            name = row.get("original_name") or row["contig"]
            out[name] = int(row["length"])
    return out


def bam_references(bam: Path) -> Dict[str, int]:
    import pysam

    with pysam.AlignmentFile(str(bam), "rb", check_sq=False) as b:
        return dict(zip(b.references, b.lengths))


def make_lift(refs: Dict[str, int], lengths: Dict[str, int], inp: HicInputs,
              agps: Dict[str, ag.Agp]) -> Tuple[ag.Lift, List[str]]:
    """The lift from the BAM's references to the input sequences, and the
    SHA-1s of the AGPs it uses.  Without ``--hic-agp``, references that are
    the input sequences (same lengths) are used as they are; otherwise the
    first AGP among ``--hic-agp`` and ``--assembly-agp`` is resolved through
    the others down to the BAM's references."""
    objects = list(lengths)
    if inp.hic_agp is None:
        same = [r for r in refs if r in lengths and refs[r] == lengths[r]]
        if same and len(same) >= 0.5 * len(lengths):
            same_set = set(same)
            left = [o for o in objects if o not in same_set]
            if left:
                logger.warning(f"{len(left)} input sequences are not references of the Hi-C "
                               f"BAM with the same length ({', '.join(left[:3])}); they get no "
                               f"Hi-C contacts")
            return ag.Lift(refs, objects, lengths=lengths), []
    tops = [k for k in ("hic_agp", "agp") if k in agps]
    if not tops:
        raise ValueError("the Hi-C BAM's references are not the input sequences; give "
                         "--hic-agp (or --assembly-agp) mapping them to the input")
    top = agps[tops[0]]
    lower = [a for k, a in agps.items() if k != tops[0]]
    resolved = ag.resolve(top, lower, stop=set(refs))
    missing = sorted(o for o in objects if o not in resolved)
    if missing:
        raise ValueError(f"{top.path} has no object for {len(missing)} input sequences "
                         f"({', '.join(missing[:3])})")
    lift = ag.Lift(refs, objects, resolved)
    unused = ag.leaves({o: resolved[o] for o in objects}) - set(refs)
    if unused:
        logger.warning(f"{len(unused)} AGP components are not references of the Hi-C BAM "
                       f"({', '.join(sorted(unused)[:3])}); pairs there are not counted")
    return lift, [a.sha1 for a in agps.values()]


def read_agps(inp: HicInputs) -> Dict[str, ag.Agp]:
    """The AGPs given, keyed ``agp``, ``baseline``, ``hic_agp`` in that order
    (the order of the SHA-1s in the contact index's cache key)."""
    return {k: ag.read_agp(getattr(inp, k)) for k in ("agp", "baseline", "hic_agp")
            if getattr(inp, k) is not None}


def resolved_for_edits(agps: Dict[str, ag.Agp]) -> Tuple[Dict[str, List[ag.Part]],
                                                         Optional[Dict[str, List[ag.Part]]]]:
    """``--assembly-agp`` and ``--assembly-agp-baseline`` resolved to common
    leaves (the curated AGP through the baseline: pretext-to-asm writes its
    components as YaHS scaffolds), for ``ag.joins()`` and ``ag.curator_edits()``;
    the baseline is None when not given."""
    resolved = ag.resolve(agps["agp"], [a for k, a in agps.items() if k != "agp"])
    base = (ag.resolve(agps["baseline"], [a for k, a in agps.items()
                                          if k not in ("agp", "baseline")])
            if "baseline" in agps else None)
    return resolved, base


def lift_agps(agps: Dict[str, ag.Agp]) -> Dict[str, ag.Agp]:
    """The AGPs ``make_lift()`` composes: the baseline only with ``--assembly-agp``."""
    return {k: a for k, a in agps.items() if k != "baseline" or "agp" in agps}


def prepare(name: str, directory: Path, inp: HicInputs, s: HicSettings,
            threads: int = 4, executor=None, cluster_config=None,
            out_dir: Optional[Path] = None, work_dir: Optional[Path] = None) -> AssemblyHic:
    """AGP joins, curator edits (written to *out_dir*, default *directory*)
    and the contact index of one assembly (cached in *work_dir*/hic, default
    *directory*/<name>_classification/hic)."""
    lengths = input_lengths(directory / f"{name}.contig_summary.tsv")
    ah = AssemblyHic(name, lengths)
    agps = read_agps(inp)
    if "agp" in agps:
        ag.check_lengths(agps["agp"], lengths, "--assembly-agp")
        resolved, base = resolved_for_edits(agps)
        ah.joins = ag.joins(resolved)
        logger.info(f"{name}: {len(ah.joins)} joins in {inp.agp}")
        if base is not None:
            ah.edits = ag.curator_edits(resolved, base, s.agp_snap_bp)
            ah.curator_joins = ag.curator_join_ranges(ah.edits)
            ag.write_edits(ah.edits, (out_dir or directory) / f"{name}.agp_edits.tsv")
            n_j = sum(e.kind == "curator_join" for e in ah.edits)
            logger.info(f"{name}: {n_j} curator joins and {len(ah.edits) - n_j} curator breaks "
                        f"against {inp.baseline}")
    elif "baseline" in agps:
        logger.warning(f"{name}: --assembly-agp-baseline without --assembly-agp; ignored")
    if inp.bam is not None:
        refs = bam_references(inp.bam)
        lift, sha1s = make_lift(refs, lengths, inp, lift_agps(agps))
        cache_dir = (Path(work_dir) / HIC_DIR if work_dir is not None
                     else directory / f"{name}_classification" / HIC_DIR)
        cache = cache_dir / f"{name}.{Path(inp.bam).stem}.contacts.npz"
        args = (cache, inp.bam, lift, [lengths[o] for o in lift.objects], sha1s, s.index,
                threads, name)
        if (executor is not None and cluster_config is not None and cluster_config.enabled
                and not hc.cache_current(*args[:6])):
            from dnadis.utils.resource_estimation import estimate_hic_index_resources

            spec = estimate_hic_index_resources(inp.bam, sum(lengths.values()), cluster_config)
            args = args[:6] + (spec.cores,) + args[7:]
            index = executor.submit(hc.load_or_build, *args, resource_spec=spec).result()
        else:
            index = hc.load_or_build(*args)
        ah.evidence = he.HicEvidence(index, s.evidence)
    return ah


# ---------------------------------------------------------------------------
# Rules
# ---------------------------------------------------------------------------
HIC_CONFIRMED = "hic_contradicts"
# precautions that sisters cannot settle and an independent contradiction
# from Hi-C can: a private duplication or SV, a repeat-dense side, a nested run
HIC_LIFTS = ("copy_unconfirmed", "sparse_sides", "piled_side", "nested_runs")
_READS_JOINED = ("reads_span", "reads_mixed", "reads_span_low_mapq")


def junction_verdict(evs: Sequence[Optional[he.PointEvidence]]) -> str:
    got = [e for e in evs if e is not None]
    if not got:
        return ""
    if any(e.verdict == he.VERDICT_SUPPORTS for e in got):
        return he.VERDICT_SUPPORTS
    if len(got) == len(evs) and all(e.verdict == he.VERDICT_CONTRADICTS for e in got):
        return he.VERDICT_CONTRADICTS
    return he.VERDICT_UNINFORMATIVE


def apply_hic(jc, keep_scaffold_gaps: bool = False) -> None:
    """Hi-C rules for one junction call (after reads, before
    ``apply_read_power()``):

    * sisters contradict (``misjoin``/``repeat_misjoin``) and Hi-C
      contradicts with power: ``break``, ``high`` (flag ``hic_contradicts``,
      which ``apply_read_power()`` takes as confirmation).  This also undoes
      the precautions sisters cannot settle (``copy_unconfirmed``,
      ``sparse_sides``, ``piled_side``, ``nested_runs``) unless reads show the
      joined sequence, and a scaffold gap's ``review`` (the scaffolder's
      join, which sisters alone do not break) unless ``keep_scaffold_gaps``;
    * Hi-C supports: never ``break``: a ``break`` becomes ``review`` (a
      lineage structural variant), ``keep`` when reads span it;
    * a ``sister_supported`` (or read-kept) join that Hi-C contradicts goes
      to ``review``;
    * a call held for a scaffold gap between its flanks
      (``JunctionCall.beside_gap``) stays in ``review``: the wrong join can be
      at the gap or elsewhere between them;
    * other calls are only flagged; an uninformative Hi-C changes nothing.
    """
    v = junction_verdict(jc.hic)
    if not v:
        return
    if v == he.VERDICT_UNINFORMATIVE:
        jc.flags.append("hic_uninformative")
        return
    if v == he.VERDICT_SUPPORTS:
        jc.flags.append("hic_supports")
        if jc.action == "break":
            jc.action, jc.confidence = ("keep", "medium") if "reads_span" in jc.flags else (
                "review", "low")
        return
    jc.flags.append(HIC_CONFIRMED)
    if jc.call in ("misjoin", "repeat_misjoin"):
        reads_joined = any(f in jc.flags for f in _READS_JOINED)
        at_gap = "scaffold_gap" in jc.flags
        if jc.action == "break":
            jc.confidence = "high"
        elif jc.action == "review" and not reads_joined and not jc.beside_gap and (
                (at_gap and not keep_scaffold_gaps)
                or (not at_gap and any(f in jc.flags for f in HIC_LIFTS))):
            jc.action, jc.confidence = "break", "high"
        elif jc.action == "keep":
            jc.action, jc.confidence = "review", "low"
    elif jc.action == "keep":
        jc.action, jc.confidence = "review", "low"


def apply_curator(jc, ah: Optional[AssemblyHic], tol: int) -> None:
    """A junction with a break at a curator join is kept (``high``)."""
    if ah is None or not ah.curator_joins:
        return
    ranges = ah.curator_joins.get(jc.junction.contig, [])
    if not any(b.lo <= e + tol and b.hi >= s - tol for b in jc.breaks for s, e in ranges):
        return
    contradicted = jc.call in ("misjoin", "repeat_misjoin")
    jc.action, jc.confidence = "keep", "high"
    jc.agp_edit = "curator_join"
    jc.flags.append("curator_join")
    if contradicted:
        jc.flags.append("curator_join_contradicted")
        logger.warning(f"{jc.assembly} {jc.junction.junction_id}: sisters contradict a curator "
                       f"join; kept")


def mark_curator_breaks(jc, ah: Optional[AssemblyHic], tol: int) -> None:
    if ah is None:
        return
    for e in ah.edits:
        if e.kind == "curator_break" and any(
                o == jc.junction.contig and any(b.lo - tol <= x <= b.hi + tol for b in jc.breaks)
                for o, x in e.where):
            jc.agp_edit = jc.agp_edit or "curator_break"


# ---------------------------------------------------------------------------
# Points
# ---------------------------------------------------------------------------
@dataclass
class JoinRow:
    seq: str
    start: int
    end: int
    kind: str                    # agp_join | gap
    join: Optional[ag.Join] = None
    curator: str = ""
    call: object = None          # JunctionCall at this join
    break_index: int = 0
    evidence: Optional[he.PointEvidence] = None


def _join_rows(ah: AssemblyHic, gaps_bed: Dict[str, List[Tuple[int, int]]]) -> List[JoinRow]:
    rows: List[JoinRow] = []
    if ah.joins:
        cur = ah.curator_joins
        for j in ah.joins:
            c = "curator_join" if any(s <= j.end and e >= j.start for s, e in cur.get(j.obj, [])) else ""
            rows.append(JoinRow(j.obj, j.start, j.end, "agp_join", j, c))
    else:
        for seq, gs in gaps_bed.items():
            rows.extend(JoinRow(seq, s, e, "gap") for s, e in gs)
    return sorted(rows, key=lambda r: (r.seq, r.start))


def test_points(calls: Sequence, ah: AssemblyHic,
                gaps_bed: Dict[str, List[Tuple[int, int]]], tol: int,
                joins: bool = True) -> List[JoinRow]:
    """Hi-C evidence at every break of *calls* (``jc.hic``) and, with
    *joins*, every input join; returns the join rows, those at a junction
    break carrying its call.

    A junction break's window may use its side runs (it tests the switch
    between the two chromosomes); a join's window stops at the neighboring
    joins and breaks, so that it tests that join alone."""
    ev = ah.evidence
    rows = _join_rows(ah, gaps_bed) if joins else []
    points: List[he.Point] = []
    # junction breaks
    for jc in calls:
        j = jc.junction
        jc.hic = [None] * len(jc.breaks)
        for i, b in enumerate(jc.breaks):
            pos = b.pos if b.kind != "scaffold_gap" else (b.lo + b.hi) // 2
            points.append(he.Point(j.contig, pos, max(0, pos - j.left.qstart),
                                   max(0, j.right.qend - pos), (id(jc), i)))
            for r in rows:
                if r.seq == j.contig and r.call is None and r.start <= b.hi + tol \
                        and r.end >= b.lo - tol and b.kind == "scaffold_gap":
                    r.call, r.break_index = jc, i
    # joins not at a junction break: room up to the neighboring tested points
    marks: Dict[str, List[int]] = {}
    for p in points:
        marks.setdefault(p.seq, []).append(p.pos)
    for r in rows:
        marks.setdefault(r.seq, []).append((r.start + r.end) // 2)
    for v in marks.values():
        v.sort()
    for n, r in enumerate(rows):
        if r.call is not None:
            continue
        pos = (r.start + r.end) // 2
        m = marks.get(r.seq, [])
        left = max([x for x in m if x < pos], default=0)
        right = min([x for x in m if x > pos], default=ah.lengths.get(r.seq, pos))
        points.append(he.Point(r.seq, pos, pos - left, right - pos, ("join", n)))
    gaps: Dict[str, List[Tuple[int, int]]] = {}
    for seq, gs in gaps_bed.items():
        gaps.setdefault(seq, []).extend(gs)
    for seq, gs in ah.join_gaps().items():
        gaps.setdefault(seq, []).extend(gs)
    by_key = {e.point.key: e for e in ev.evaluate(points, gaps)}
    by_id = {id(jc): jc for jc in calls}
    for key, e in by_key.items():
        if key[0] == "join":
            rows[key[1]].evidence = e
        else:
            by_id[key[0]].hic[key[1]] = e
    for r in rows:
        if r.call is not None:
            r.evidence = r.call.hic[r.break_index]
    return rows


def call_rows_of(calls: Sequence, kind: str) -> List[JoinRow]:
    """One row per break of *calls* (tested by ``test_points``), for
    ``hic_joins.tsv``."""
    return [JoinRow(jc.junction.contig, b.lo, b.hi, kind, call=jc, break_index=i,
                    evidence=jc.hic[i] if i < len(jc.hic) else None)
            for jc in calls for i, b in enumerate(jc.breaks)]


# ---------------------------------------------------------------------------
# Tables
# ---------------------------------------------------------------------------
def _w(e: Optional[he.PointEvidence], w: int) -> Optional[he.WindowEvidence]:
    return e.window(w) if e is not None else None


def window_tag(w: int) -> str:
    return f"{w // 1_000_000}mb" if w % 1_000_000 == 0 else f"{w // 1000}kb"


def misjoin_columns(windows: Sequence[int]) -> List[str]:
    cols = ["hic_verdict"]
    for w in windows:
        t = window_tag(w)
        cols += [f"hic_window_{t}", f"hic_n_{t}", f"hic_n_low_{t}", f"hic_expected_{t}",
                 f"hic_p05_{t}"]
    return cols + ["hic_left_partner", "hic_right_partner", "agp_edit"]


def misjoin_values(jc, i: int, windows: Sequence[int]) -> Dict[str, object]:
    e = jc.hic[i] if i < len(jc.hic) else None
    out: Dict[str, object] = {"hic_verdict": e.verdict if e else None,
                              "hic_left_partner": e.left_partner if e else None,
                              "hic_right_partner": e.right_partner if e else None,
                              "agp_edit": jc.agp_edit or None}
    for w in windows:
        t, x = window_tag(w), _w(e, w)
        out[f"hic_window_{t}"] = x.h if x and x.h else None
        out[f"hic_n_{t}"] = x.n if x else None
        out[f"hic_n_low_{t}"] = x.n_low if x else None
        out[f"hic_expected_{t}"] = f"{x.expected:.1f}" if x and x.expected is not None else None
        out[f"hic_p05_{t}"] = f"{x.p05:.1f}" if x and x.p05 is not None else None
    return out


def evidence_text(jc) -> str:
    v = junction_verdict(jc.hic)
    if not v:
        return ""
    bits = []
    for e in jc.hic:
        if e is None:
            continue
        ws = [f"{window_tag(w.window)}: {w.n} pairs"
              + (f" vs {w.expected:.0f} expected" if w.expected is not None else "")
              + f" ({w.verdict})" for w in e.windows if w.n is not None]
        if ws:
            bits.append(", ".join(ws))
    return f"Hi-C {v}" + (": " + "; ".join(bits) if bits else "")


def write_joins_tsv(name: str, rows: Sequence[JoinRow], ah: AssemblyHic, path: Path) -> None:
    windows = ah.evidence.p.windows
    cols = ["assembly", "seq", "seq_len", "start", "end", "kind", "gap_type", "agp_evidence",
            "curator", "junction_id", "break_id", "call", "action", "hic_verdict"]
    for w in windows:
        t = window_tag(w)
        cols += [f"window_{t}", f"n_{t}", f"n_low_{t}", f"expected_{t}", f"p05_{t}",
                 f"ratio_{t}", f"n_controls_{t}", f"flank_ratio_{t}", f"verdict_{t}"]
    cols += ["left_partner", "right_partner", "flags"]
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".tmp")
    with tmp.open("w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            e = r.evidence
            jc = r.call
            vals = [name, r.seq, ah.lengths.get(r.seq, ""), r.start, r.end, r.kind,
                    r.join.gap_type if r.join else "", r.join.evidence if r.join else "",
                    r.curator, jc.junction.junction_id if jc else "",
                    (f"{jc.junction.junction_id}{'ab'[r.break_index]}" if jc and len(jc.breaks) > 1
                     else jc.junction.junction_id) if jc else "",
                    jc.call if jc else "", jc.action if jc else "",
                    e.verdict if e else ""]
            for w in windows:
                x = _w(e, w)
                vals += ([x.h, x.n, x.n_low, he.fmt_ratio(x.expected), he.fmt_ratio(x.p05),
                          he.fmt_ratio(x.ratio), x.n_controls, he.fmt_ratio(x.flank_ratio),
                          x.verdict] if x else [""] * 9)
            vals += [e.left_partner if e else "", e.right_partner if e else "",
                     ",".join(e.flags) if e else ""]
            fh.write("\t".join("" if v is None else str(v) for v in vals) + "\n")
    tmp.replace(path)


def write_ends_tsv(name: str, ah: AssemblyHic, path: Path) -> int:
    ev = ah.evidence
    pairs = ev.end_pairs()
    tmp = path.with_name(path.name + ".tmp")
    with tmp.open("w") as fh:
        fh.write("assembly\tend_a\tend_b\tpairs\tobs_exp\tpercentile\tbest_of_a\tbest_of_b\t"
                 "strength\n")
        for p in pairs:
            if p.pairs <= 0:
                continue
            fh.write(f"{name}\t{p.a}\t{p.b}\t{p.pairs}\t{p.oe:.3f}\t{p.percentile:.2f}\t"
                     f"{'yes' if p.best_a else 'no'}\t{'yes' if p.best_b else 'no'}\t"
                     f"{he.end_pair_strength(p, ev.p)}\n")
    tmp.replace(path)
    return len(pairs)
