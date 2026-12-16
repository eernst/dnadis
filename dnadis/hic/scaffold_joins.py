"""Hi-C and AGP evidence for ``dnadis scaffold`` (phase 3 of ``docs/hic_evidence.md``).

``prepare_scaffold_hic()`` gives, for one assembly of a scaffold run with
Hi-C or an assembly AGP in its run record, a ``ScaffoldHic``:

* a contact index of the FASTA scaffolded: the assessment's index
  (``misjoin_work/hic/``) when that FASTA is the input, else one built with
  the break AGP composed after the lift to the input (BAM reference -> input
  contig -> broken piece; ``break_lift()``), cached in the scaffold work
  folder; loaded or built only when a join or gap is first scored
  (``ScaffoldHic.sc()``);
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
from dataclasses import dataclass, field, replace
from pathlib import Path
from typing import Callable, Dict, FrozenSet, List, Optional, Sequence, Set, Tuple

from dnadis.hic import agp as ag
from dnadis.hic import contacts as hc
from dnadis.hic import evidence as he
from dnadis.hic import joins as hj
from dnadis.utils.logging_config import get_logger

logger = get_logger("scaffolding")

EVIDENCE_REFERENCE = "align_genus"
EVIDENCE_HIC = "align_genus;proximity_ligation"
# a vetoed join whose pulled end's rival lies behind the pulled component
REASON_RIVAL_BEHIND = "hic_rival_behind"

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
    # makes the scorer when a join or gap is first scored (an assembly with
    # nothing to score loads or builds no contact index); a failure leaves
    # the joins on the reference, as when Hi-C setup fails
    build: Optional[Callable[[], hj.JoinScorer]] = None
    _gap_ev: Dict[str, Dict[Tuple[int, int], he.PointEvidence]] = field(default_factory=dict)
    _lock: threading.Lock = field(default_factory=threading.Lock)
    _build_lock: threading.Lock = field(default_factory=threading.Lock)

    def sc(self) -> Optional[hj.JoinScorer]:
        """The join scorer (made on first use), or None without Hi-C."""
        if self.scorer is None and self.build is not None:
            with self._build_lock:
                if self.scorer is None and self.build is not None:
                    build, self.build = self.build, None
                    try:
                        scorer = build()
                        scorer.set_gaps(self.gaps)          # no control spans one
                        self.scorer = scorer                # last: others use it unlocked
                    except Exception as e:      # as a failed setup: reference only
                        logger.warning(f"{self.name}: Hi-C contacts unavailable for "
                                       f"scaffolding; joins rest on the reference alone: {e}")
        return self.scorer

    # ---------------------------------------------------------------- joins
    def join(self, left: Tuple[str, str], right: Tuple[str, str]) -> hj.JoinScore:
        el, er = facing(*left, "R"), facing(*right, "L")
        labels = (f"{el[0]}:{el[1]}", f"{er[0]}:{er[1]}")
        if frozenset((el, er)) in self.curator_breaks:
            return hj.JoinScore(*labels, hj.VETO, reason="curator_break", pulled=(True, True))
        sc = self.sc()
        if sc is None:
            return hj.JoinScore(*labels, hj.UNINFORMATIVE, reason="no_hic")
        return sc.score(sc.end(*el), sc.end(*er), labels)

    def group(self, scaffold: str) -> "GroupHic":
        return GroupHic(self, scaffold)

    def add_rows(self, rows: Sequence[List[str]]) -> None:
        with self._lock:
            self.rows.extend(rows)

    def ordered_rows(self) -> List[List[str]]:
        """The rows by scaffold (in FASTA order), each scaffold's in the order
        recorded: groups are scaffolded in parallel, so ``rows`` is in
        thread-completion order."""
        from dnadis.output.fasta_output import sort_key

        return sorted(self.rows, key=lambda r: sort_key(r[0]))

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
            evs = self.sc().ev.evaluate(pts, {anchor: gs}) if pts else []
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
        sc = self.sc()
        if sc is None:
            return ""
        ev = self._gap_evidence(anchor).get(tuple(gap))
        w = ev.windows[0] if ev is not None and ev.windows else None
        if (w is not None and w.verdict == he.VERDICT_SUPPORTS and w.expected
                and w.n >= sc.p.gap_lock_ratio * w.expected):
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
        sc = self.sc()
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


def choose_out(js: hj.JoinScore, left: str, right: str, order: Sequence[str],
               lengths: Dict[str, int],
               behind: Tuple[str, str] = ("", "")) -> Optional[str]:
    """Which component of a vetoed join (*left*, *right*, adjacent in
    *order*, the components of the layout or chain in order) to leave out.

    When exactly one end is pulled to a rival on another component of
    *order*, that end's present partner is the odd one: the component it was
    joined to is left out, unless the rival is the pulled component's other
    neighbor and their join is ``hic_orientation`` (*behind*: the reasons of
    the joins on the far side of *left* and of *right*).  Hi-C then links
    the pulled component's two ends the other way round: it may be reversed,
    which the scaffolder does not do, and None keeps the join on the
    reference.  Otherwise the shorter component."""
    pl, pr = js.pulled
    if pl != pr:
        rival = rival_seq(js.left_rival if pl else js.right_rival)
        if rival in order and rival not in (left, right):
            pos = {c: i for i, c in enumerate(order)}
            p, i, j = pos[rival], pos[left], pos[right]
            if pl:
                return None if p == i - 1 and behind[0] == "hic_orientation" else right
            return None if p == j + 1 and behind[1] == "hic_orientation" else left
    return left if lengths.get(left, 0) < lengths.get(right, 0) else right


def kept_on_reference(js: hj.JoinScore) -> hj.JoinScore:
    """A vetoed join kept by ``choose_out()`` (None): verdict ``reference``,
    reason ``hic_rival_behind`` (``pulled`` still names the pulled end)."""
    return replace(js, verdict=hj.REFERENCE, reason=REASON_RIVAL_BEHIND)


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
        out, reason), recorded; None when no join is.  ``choose_out()``
        decides which component; a join it keeps is ``reference``
        (``hic_rival_behind``) from then on."""
        order = [c for c, _ in layout]
        for t, (left, right) in enumerate(zip(layout, layout[1:])):
            js = self.join(left, right)
            if js.verdict != hj.VETO:
                continue
            behind = (self.join(layout[t - 1], left).reason if t > 0 else "",
                      self.join(right, layout[t + 2]).reason if t + 2 < len(layout) else "")
            out = choose_out(js, left[0], right[0], order, self.hic.lengths, behind)
            if out is None:
                self._scores[(left, right)] = kept_on_reference(js)
                continue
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
        """Joins of the rows recorded as joined that Hi-C would orient
        otherwise (``hic_orientation``), or whose vetoing end is linked to a
        component behind it (``hic_rival_behind``)."""
        joined = {(r[2], r[3]) for r in self.rows if r[-1] == "joined"}
        return [js for js in self._scores.values()
                if js.reason in ("hic_orientation", REASON_RIVAL_BEHIND)
                and (js.left, js.right) in joined]

    def commit(self) -> None:
        self.hic.add_rows(self.rows)
        self.rows = []


def write_scaffold_joins(sh: Optional[ScaffoldHic], path: Path) -> Optional[int]:
    """Write ``<name>.scaffold_joins.tsv`` (rows by scaffold) and return its
    row count; without Hi-C or AGP evidence (*sh* None: ``--no-hic``, none
    recorded, or setup failed) remove an earlier run's table, which would
    not describe this run's AGP, and return None."""
    path = Path(path)
    if sh is None:
        if path.exists():
            path.unlink()
            logger.info(f"Removed {path}: joins were not scored with Hi-C or the AGP")
        return None
    return hj.write_join_rows(sh.ordered_rows(), path)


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


def input_contig_lengths(top: ag.Agp, results_dir, name: str) -> Dict[str, int]:
    """Length of each input contig of break AGP *top*: from the assessment's
    ``contig_summary.tsv`` when it lists the contig, else the end of the
    contig's last piece (a break AGP covers each contig whole)."""
    from dnadis.misjoin import hic as mh

    out: Dict[str, int] = {}
    for parts in top.objects.values():
        for p in parts:
            if isinstance(p, ag.Seg):
                out[p.comp] = max(out.get(p.comp, 0), p.cend)
    if results_dir:
        try:
            summary = mh.input_lengths(Path(results_dir) / name / f"{name}.contig_summary.tsv")
        except (OSError, KeyError, ValueError):
            summary = {}
        out.update({c: summary[c] for c in out if c in summary})
    return out


def break_lift(top: ag.Agp, refs: Dict[str, int], lengths: Dict[str, int], inp,
               agps: Dict[str, ag.Agp], contig_lengths: Dict[str, int]):
    """The lift from the Hi-C BAM's references to the pieces of break AGP
    *top* (objects: the FASTA scaffolded, *lengths*; components: the input
    contigs, of *contig_lengths*), and the SHA-1s of the AGPs it uses.

    As ``make_lift()`` does for the input: without ``--hic-agp``, BAM
    references with the name and length of an input contig are that contig
    (when they are at least half the contigs; the others get no contacts,
    with a warning); otherwise the first of ``--hic-agp`` and
    ``--assembly-agp`` (*agps*: ``lift_agps()``) is resolved through the
    others down to the references, and every input contig must be one of its
    objects."""
    comps = {p.comp for parts in top.objects.values() for p in parts if isinstance(p, ag.Seg)}
    lower: Dict[str, List[ag.Part]]
    used: List[ag.Agp] = []
    same = {c for c in comps if c in refs and refs[c] == contig_lengths.get(c)}
    if inp.hic_agp is None and same and len(same) >= 0.5 * len(comps):
        lower = {}                     # the BAM's references are the input contigs
        left = sorted(comps - same)
        if left:
            logger.warning(f"{len(left)} input contigs are not references of the Hi-C BAM with "
                           f"the same length ({', '.join(left[:3])}); they get no Hi-C contacts")
    else:
        key = "hic_agp" if "hic_agp" in agps else "agp" if "agp" in agps else None
        if key is None:
            raise ValueError("the Hi-C BAM's references are not the input sequences; "
                             "give --hic-agp (or --assembly-agp) mapping them to the input")
        lower = ag.resolve(agps[key], [a for k, a in agps.items() if k != key], stop=set(refs))
        missing = sorted(comps - set(lower))
        if missing:
            raise ValueError(f"{agps[key].path} has no object for {len(missing)} input "
                             f"contigs ({', '.join(missing[:3])})")
        used = list(agps.values())
    resolved = ag.compose(top, lower)
    absent = sorted(o for o in lengths if o not in resolved)
    if absent:
        raise ValueError(f"{top.path} has no object for {len(absent)} sequences "
                         f"({', '.join(absent[:3])})")
    if lower:
        unused = ag.leaves({o: resolved[o] for o in lengths}) - set(refs)
        if unused:
            logger.warning(f"{len(unused)} AGP components are not references of the Hi-C BAM "
                           f"({', '.join(sorted(unused)[:3])}); pairs there are not counted")
    else:
        # an identity contig of another length (or not a reference) is left out
        resolved = {o: [p for p in parts if not isinstance(p, ag.Seg) or p.comp in same]
                    for o, parts in resolved.items()}
    return ag.Lift(refs, list(lengths), resolved), [top.sha1] + [a.sha1 for a in used]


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
    results_dir = getattr(args, "results_dir", None)
    if break_agp:
        top = ag.read_agp(Path(break_agp))
        lift, sha1s = break_lift(top, refs, lengths, inp, mh.lift_agps(agps),
                                 input_contig_lengths(top, results_dir, name))
    else:
        objects = assessed_order(results_dir, name, lengths) if results_dir else lengths
        lift, sha1s = mh.make_lift(refs, objects, inp, mh.lift_agps(agps))
    lens = [lengths[o] for o in lift.objects]
    fname = f"{name}.{Path(inp.bam).stem}.contacts.npz"
    cache = Path(work_dir) / mh.HIC_DIR / fname
    if not break_agp and results_dir:
        assessed = Path(results_dir) / "misjoin_work" / mh.HIC_DIR / fname
        if hc.cache_current(assessed, inp.bam, lift, lens, sha1s, s.index):
            cache = assessed
    call = (cache, inp.bam, lift, lens, sha1s, s.index, getattr(args, "threads", 4), name)

    def build() -> hj.JoinScorer:
        c = call
        if (executor is not None and cluster_config is not None and cluster_config.enabled
                and not hc.cache_current(*c[:6])):
            from dnadis.utils.resource_estimation import estimate_hic_index_resources

            spec = estimate_hic_index_resources(inp.bam, sum(lengths.values()), cluster_config)
            c = c[:6] + (spec.cores,) + c[7:]
            index = executor.submit(hc.load_or_build, *c, resource_spec=spec).result()
        else:
            index = hc.load_or_build(*c)
        return hj.JoinScorer(he.HicEvidence(index, s.evidence))

    sh.build = build       # the index is loaded (or built) when a join is first scored
    return sh
