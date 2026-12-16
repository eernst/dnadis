"""Hi-C and AGP evidence for ``dnadis scaffold`` (phase 3 of ``docs/hic_evidence.md``).

``prepare_scaffold_hic()`` gives, for one assembly of a scaffold run with
Hi-C or an assembly AGP in its run record, a ``ScaffoldHic``:

* a contact index of the FASTA scaffolded: the assessment's index
  (``misjoin_work/hic/``) when that FASTA is the input, else one built with
  the break AGP composed after the lift to the input (BAM reference -> input
  sequence -> broken piece), cached in the scaffold work folder;
* the curator edits of the assembly AGP against its baseline, in the
  coordinates of the FASTA scaffolded: the pairs of component ends a curator
  break separated, and the gap ranges of curator joins.

The scaffolder asks it, per proposed join (``join()``), for a
``JoinScore`` (``hic.joins``); a join of the two ends of a curator break is
vetoed (reason ``curator_break``).  Per input gap a fragment would be placed
into (``gap_lock()``), whether the gap is locked: a curator join, or a join
the Hi-C crossing count supports at the smallest window (the two sides are
adjacent: nothing is missing between them).  ``GroupHic`` is the per-scaffold
view the layout guard uses (one per thread), which also collects the rows of
``<name>.scaffold_joins.tsv``.
"""
from __future__ import annotations

import threading
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, FrozenSet, List, Optional, Sequence, Set, Tuple

from dnadis.hic import agp as ag
from dnadis.hic import contacts as hc
from dnadis.hic import evidence as he
from dnadis.hic import joins as hj
from dnadis.utils.logging_config import get_logger

logger = get_logger("scaffolding")

EVIDENCE_REFERENCE = "align_genus"
EVIDENCE_HIC = "align_genus;proximity_ligation"

CompEnd = Tuple[str, str]       # (component, L | R)
Layout = List[Tuple[str, str]]  # (component, + | -) in scaffold order


def facing(comp: str, orient: str, toward: str) -> CompEnd:
    """The end of *comp* (laid out *orient*) that faces *toward* (R: the
    component is left of the join; L: right of it)."""
    if toward == "R":
        return comp, ("R" if orient == "+" else "L")
    return comp, ("L" if orient == "+" else "R")


@dataclass
class ScaffoldHic:
    name: str
    lengths: Dict[str, int]
    scorer: Optional[hj.JoinScorer] = None
    curator_breaks: Set[FrozenSet[CompEnd]] = field(default_factory=set)
    curator_join_gaps: Dict[str, List[Tuple[int, int]]] = field(default_factory=dict)
    gaps: Dict[str, List[Tuple[int, int]]] = field(default_factory=dict)
    rows: List[List[str]] = field(default_factory=list)
    _gap_ev: Dict[str, Dict[Tuple[int, int], he.PointEvidence]] = field(default_factory=dict)
    _lock: threading.Lock = field(default_factory=threading.Lock)

    # ---------------------------------------------------------------- joins
    def join(self, left: Tuple[str, str], right: Tuple[str, str]) -> hj.JoinScore:
        el, er = facing(*left, "R"), facing(*right, "L")
        labels = (f"{el[0]}:{el[1]}", f"{er[0]}:{er[1]}")
        if frozenset((el, er)) in self.curator_breaks:
            return hj.JoinScore(*labels, hj.VETO, reason="curator_break", pulled=(True, True))
        if self.scorer is None:
            return hj.JoinScore(*labels, hj.UNINFORMATIVE, reason="no_hic")
        return self.scorer.score(self.scorer.end(*el), self.scorer.end(*er), labels)

    def group(self, scaffold: str) -> "GroupHic":
        return GroupHic(self, scaffold)

    def add_rows(self, rows: Sequence[List[str]]) -> None:
        with self._lock:
            self.rows.extend(rows)

    # ----------------------------------------------------------------- gaps
    def _neighbors(self, anchor: str, gap: Tuple[int, int]) -> Tuple[int, int]:
        """End of the previous gap (or 0) and start of the next (or the length)."""
        gs = sorted(self.gaps.get(anchor, ()))
        prev = max([e for s, e in gs if e <= gap[0]], default=0)
        nxt = min([s for s, e in gs if s >= gap[1]], default=self.lengths.get(anchor, gap[1]))
        return prev, nxt

    def _gap_evidence(self, anchor: str) -> Dict[Tuple[int, int], he.PointEvidence]:
        if anchor not in self._gap_ev:
            gs = sorted(self.gaps.get(anchor, ()))
            pts = []
            for g in gs:
                prev, nxt = self._neighbors(anchor, g)
                mid = (g[0] + g[1]) // 2
                pts.append(he.Point(anchor, mid, mid - prev, nxt - mid, key=g))
            evs = self.scorer.ev.evaluate(pts, {anchor: gs}) if pts else []
            self._gap_ev[anchor] = {e.point.key: e for e in evs}
        return self._gap_ev[anchor]

    def gap_lock(self, anchor: str, gap: Tuple[int, int]) -> str:
        """Why no fragment goes into this input gap: ``curator_join_gap``,
        ``hic_gap_supported`` (pairs crossing it at the smallest window reach
        ``gap_lock_ratio`` of the controls' median: nothing is missing
        there), or empty."""
        for s, e in self.curator_join_gaps.get(anchor, ()):
            if s <= gap[1] and gap[0] <= e:
                return "curator_join_gap"
        if self.scorer is None:
            return ""
        ev = self._gap_evidence(anchor).get(tuple(gap))
        w = ev.windows[0] if ev is not None and ev.windows else None
        if (w is not None and w.verdict == he.VERDICT_SUPPORTS and w.expected
                and w.n >= self.scorer.p.gap_lock_ratio * w.expected):
            return "hic_gap_supported"
        return ""

    def fill(self, anchor: str, gap: Tuple[int, int],
             chain: Sequence[Tuple[str, str]]) -> List[hj.JoinScore]:
        """Scores of the joins of fragments *chain* ((fragment, orientation)
        in order) placed into *gap* of *anchor*: left flank -> first
        fragment, between fragments, last fragment -> right flank."""
        prev, nxt = self._neighbors(anchor, gap)
        lab_l = f"{anchor}:{prev + 1}-{gap[0]}"
        lab_r = f"{anchor}:{gap[1] + 1}-{nxt}"
        out = []
        sc = self.scorer
        lf = sc.flank(anchor, gap[0], "L", prev) if sc else None
        rf = sc.flank(anchor, gap[1], "R", nxt) if sc else None
        items: List[Tuple[Optional[hj.Stretch], str]] = [(lf, lab_l)]
        for frag, orient in chain:
            a = facing(frag, orient, "L")
            b = facing(frag, orient, "R")
            items.append((sc.end(*a) if sc else None, f"{a[0]}:{a[1]}"))
            items.append((sc.end(*b) if sc else None, f"{b[0]}:{b[1]}"))
        items.append((rf, lab_r))
        for i in range(0, len(items), 2):
            (x, lx), (y, ly) = items[i], items[i + 1]
            if sc is None:
                out.append(hj.JoinScore(lx, ly, hj.UNINFORMATIVE, reason="no_hic"))
            else:
                out.append(sc.score(x, y, (lx, ly)))
        return out


def rival_seq(r: Optional[hj.Rival]) -> str:
    return r.label.rsplit(":", 1)[0] if r is not None else ""


def choose_out(js: hj.JoinScore, left: str, right: str, comps: Set[str],
               lengths: Dict[str, int]) -> str:
    """Which component of a vetoed join (*left*, *right*) to leave out: when
    exactly one end is pulled to a rival on another component in *comps*,
    the component it was joined to (it stands between the two); otherwise
    the shorter."""
    pl, pr = js.pulled
    if pl != pr:
        rival = rival_seq(js.left_rival if pl else js.right_rival)
        other = right if pl else left
        if rival in comps and rival not in (left, right):
            return other
    return left if lengths.get(left, 0) < lengths.get(right, 0) else right


class GroupHic:
    """The view of one scaffold's layout: join scores (cached), components
    left out for Hi-C (``excluded``: component -> reason) and table rows."""

    def __init__(self, hic: ScaffoldHic, scaffold: str):
        self.hic = hic
        self.scaffold = scaffold
        self.excluded: Dict[str, str] = {}
        self.rows: List[List[str]] = []
        self._scores: Dict[Tuple[Tuple[str, str], Tuple[str, str]], hj.JoinScore] = {}

    def join(self, left: Tuple[str, str], right: Tuple[str, str]) -> hj.JoinScore:
        key = (left, right)
        if key not in self._scores:
            self._scores[key] = self.hic.join(left, right)
        return self._scores[key]

    def veto(self, layout: Layout) -> Optional[Tuple[str, str]]:
        """The first join of *layout* that is vetoed: (component to leave
        out, reason), recorded; None when no join is.

        When one end of the join is linked to an end of another component of
        the layout, the other component of the join stands between the two
        and is left out; otherwise the shorter of the two."""
        comps = {c for c, _ in layout}
        for left, right in zip(layout, layout[1:]):
            js = self.join(left, right)
            if js.verdict != hj.VETO:
                continue
            out = choose_out(js, left[0], right[0], comps, self.hic.lengths)
            self.excluded[out] = js.reason
            self.rows.append(hj.join_row(self.scaffold, "join", js, f"left_out:{out}"))
            return out, js.reason
        return None

    def evidence(self, left: Tuple[str, str], right: Tuple[str, str]) -> str:
        """AGP linkage evidence of a join of the final layout (recorded)."""
        js = self.join(left, right)
        self.rows.append(hj.join_row(self.scaffold, "join", js, "joined"))
        return EVIDENCE_HIC if js.verdict == hj.ACCEPT else EVIDENCE_REFERENCE

    def orientation_conflicts(self) -> List[hj.JoinScore]:
        """Joins of the rows recorded as joined that Hi-C would orient otherwise."""
        joined = {(r[2], r[3]) for r in self.rows if r[-1] == "joined"}
        return [js for js in self._scores.values()
                if js.reason == "hic_orientation" and (js.left, js.right) in joined]

    def commit(self) -> None:
        self.hic.add_rows(self.rows)
        self.rows = []


# ---------------------------------------------------------------------------
# Setup
# ---------------------------------------------------------------------------
def _settings(args):
    from dnadis.misjoin import hic as mh

    s = mh.HicSettings()
    for dest, obj, attr in (("hic_min_mapq", s.index, "min_mapq"),
                            ("hic_min_expected", s.evidence, "min_expected"),
                            ("hic_support_ratio", s.evidence, "support_ratio"),
                            ("hic_contradict_ratio", s.evidence, "contradict_ratio"),
                            ("agp_snap_bp", s, "agp_snap_bp")):
        for k in ("misjoin_" + dest, dest):
            v = getattr(args, k, None)
            if v is not None:
                setattr(obj, attr, v)
                break
    return s


def hic_inputs(args, name: str):
    """The Hi-C BAM and AGPs recorded for assembly *name* (``--hic`` and
    friends of ``dnadis assess``), or None."""
    from dnadis.misjoin import hic as mh
    from dnadis.misjoin.cli import HIC_INPUT_DESTS, _name_path_pairs

    inp = mh.HicInputs()
    found = False
    for dest, attr in zip(HIC_INPUT_DESTS, ("bam", "hic_agp", "agp", "baseline")):
        path = _name_path_pairs(getattr(args, dest, None), dest.replace("_", "-")).get(name)
        if path is not None:
            setattr(inp, attr, Path(path))
            found = True
    if not found or (inp.bam is None and inp.agp is None):
        return None
    return inp


def _to_query(pieces, lengths: Dict[str, int]):
    """(input sequence, position) -> [(sequence scaffolded, position)]."""
    if pieces is None:
        return lambda obj, pos: [(obj, pos)] if obj in lengths else []
    by_contig: Dict[str, list] = {}
    for pc in pieces:
        by_contig.setdefault(pc.contig, []).append(pc)

    def f(obj, pos):
        return [(pc.name, pos - pc.start) for pc in by_contig.get(obj, ())
                if pc.start <= pos <= pc.end]
    return f


def curator_layout_edits(edits: Sequence[ag.AgpEdit], lengths: Dict[str, int], pieces,
                         tol: int) -> Tuple[Set[FrozenSet[CompEnd]], Dict[str, List[Tuple[int, int]]]]:
    """Curator breaks as pairs of component ends of the FASTA scaffolded
    (*lengths*; *pieces*: its break AGP, or None for the input itself), and
    curator joins as gap ranges on it."""
    to_q = _to_query(pieces, lengths)
    breaks: Set[FrozenSet[CompEnd]] = set()
    joins: Dict[str, List[Tuple[int, int]]] = {}
    for e in edits:
        if e.kind == "curator_join":
            a = to_q(e.obj, e.start)
            b = to_q(e.obj, e.end)
            for (qa, pa) in a:
                for (qb, pb) in b:
                    if qa == qb:
                        joins.setdefault(qa, []).append((pa, pb))
            continue
        ends = set()
        for obj, pos in e.where:
            for q, qp in to_q(obj, pos):
                if qp <= tol:
                    ends.add((q, "L"))
                elif qp >= lengths[q] - tol:
                    ends.add((q, "R"))
        if len(ends) == 2:
            breaks.add(frozenset(ends))
    return breaks, joins


def assessed_order(results_dir, name: str, lengths: Dict[str, int]) -> Dict[str, int]:
    """*lengths* in the order of the assessment's ``contig_summary.tsv`` when
    it lists the same sequences (the order the assessment's contact index
    was built in, which its cache key includes), else as given."""
    from dnadis.misjoin import hic as mh

    path = Path(results_dir) / name / f"{name}.contig_summary.tsv"
    try:
        ordered = mh.input_lengths(path)
    except (OSError, KeyError, ValueError):
        return lengths
    return ordered if ordered == lengths else lengths


def prepare_scaffold_hic(name: str, qry: Path, args, work_dir: Path, executor=None,
                         cluster_config=None) -> Optional[ScaffoldHic]:
    """The ``ScaffoldHic`` of assembly *name* scaffolded from *qry*, or None
    without Hi-C or an assembly AGP in the run's settings."""
    from dnadis.misjoin import hic as mh
    from dnadis.misjoin.breaker import read_break_agp
    from dnadis.utils.sequence_utils import read_fasta_lengths

    inp = hic_inputs(args, name)
    if inp is None:
        return None
    if getattr(args, "no_hic", False):
        logger.info(f"{name}: --no-hic: joins are not scored with Hi-C or the AGP")
        return None
    s = _settings(args)
    lengths = read_fasta_lengths(qry)
    break_agp = (getattr(args, "scaffold_break_agps", None) or {}).get(name)
    pieces = None
    if break_agp:
        try:
            pieces = read_break_agp(Path(break_agp))
        except ValueError:
            pass        # an AGP of a --fasta FASTA: lifted, but no curator edits
    sh = ScaffoldHic(name, lengths)
    # the AGPs as the assessment reads them (same set and order: its cache key)
    agps = mh.read_agps(inp)

    if inp.agp is not None and inp.baseline is not None and break_agp and pieces is None:
        logger.warning(f"{name}: {break_agp} is not a break AGP; curator edits are not used")
    elif inp.agp is not None and inp.baseline is not None:
        resolved, base = mh.resolved_for_edits(agps)
        edits = ag.curator_edits(resolved, base, s.agp_snap_bp)
        sh.curator_breaks, sh.curator_join_gaps = curator_layout_edits(
            edits, lengths, pieces, s.agp_snap_bp)
        logger.info(f"{name}: {len(sh.curator_breaks)} curator breaks are not rejoined, and no "
                    f"fragment is placed into the gaps of "
                    f"{sum(len(v) for v in sh.curator_join_gaps.values())} curator joins")

    if inp.bam is None:
        return sh
    refs = mh.bam_references(inp.bam)
    if break_agp:
        top = ag.read_agp(Path(break_agp))
        comps = {p.comp for parts in top.objects.values() for p in parts
                 if isinstance(p, ag.Seg)}
        if inp.hic_agp is None and comps <= set(refs):
            lower: Dict[str, List[ag.Part]] = {}     # the BAM's references are the input
        else:
            used = mh.lift_agps(agps)
            key = "hic_agp" if "hic_agp" in used else "agp" if "agp" in used else None
            if key is None:
                raise ValueError("the Hi-C BAM's references are not the input sequences; "
                                 "give --hic-agp (or --assembly-agp) mapping them to the input")
            lower = ag.resolve(used[key], [a for k, a in used.items() if k != key],
                               stop=set(refs))
        resolved = ag.compose(top, lower)
        missing = sorted(o for o in lengths if o not in resolved)
        if missing:
            raise ValueError(f"{break_agp} has no object for {len(missing)} sequences "
                             f"({', '.join(missing[:3])})")
        lift = ag.Lift(refs, list(lengths), resolved)
        sha1s = [top.sha1] + [a.sha1 for a in mh.lift_agps(agps).values()]
    else:
        results_dir = getattr(args, "results_dir", None)
        objects = assessed_order(results_dir, name, lengths) if results_dir else lengths
        lift, sha1s = mh.make_lift(refs, objects, inp, mh.lift_agps(agps))
    lens = [lengths[o] for o in lift.objects]
    fname = f"{name}.{Path(inp.bam).stem}.contacts.npz"
    own = Path(work_dir) / mh.HIC_DIR / fname
    cache = own
    results_dir = getattr(args, "results_dir", None)
    if not break_agp and results_dir:
        assessed = Path(results_dir) / "misjoin_work" / mh.HIC_DIR / fname
        if hc.cache_current(assessed, inp.bam, lift, lens, sha1s, s.index):
            cache = assessed
    call = (cache, inp.bam, lift, lens, sha1s, s.index, getattr(args, "threads", 4), name)
    if (executor is not None and cluster_config is not None and cluster_config.enabled
            and not hc.cache_current(*call[:6])):
        from dnadis.utils.resource_estimation import estimate_hic_index_resources

        spec = estimate_hic_index_resources(inp.bam, sum(lengths.values()), cluster_config)
        call = call[:6] + (spec.cores,) + call[7:]
        index = executor.submit(hc.load_or_build, *call, resource_spec=spec).result()
    else:
        index = hc.load_or_build(*call)
    sh.scorer = hj.JoinScorer(he.HicEvidence(index, s.evidence))
    return sh
