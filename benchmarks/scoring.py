"""Score a dnadis run on an assembly benchmark against its
expected_differences.tsv.

Shared by the benchmarks under ``benchmarks/``; each has an ``evaluate.py``
that binds its inventory and named chromosome sets and calls ``main()``:

    python benchmarks/<name>/evaluate.py RESULTS_DIR [--inventory TSV] [--out DIR]

RESULTS_DIR is the ``-o`` directory of the benchmark's run_dnadis.sh: one
subdirectory per query (``<name>/<name>.contig_summary.tsv``,
``<name>.rearrangements.tsv`` when there are calls) and
``comparison_chromosome_completeness.tsv``. Rows whose ``query`` is
``reference`` are checked against the reference itself: its sequences
(``reference/reference.ref_lengths.tsv``) stand in for contigs, named by
``ref_id``, for ``telomere:`` rows.

Each inventory row names one expectation (``expected``):

``inversion``
    A ``medium``/``high`` ``rearrangements.tsv`` row of type ``inversion``
    on ``chrom`` whose
    interval and the expected one overlap by at least ``MIN_OVERLAP`` of
    each (reciprocal overlap). ``coord_system=ref`` compares
    ``ref_start/ref_end`` on the call's reference (the partner for
    translocations and fusions, else the assigned chromosome); ``query``
    compares ``query_start/query_end`` on the contig whose
    ``original_name`` is ``chrom``.
``no_call``
    No ``medium``/``high`` rearrangement call overlaps the interval (any
    call anywhere in the query when ``chrom`` is ``*``).
``state:<STATE>`` / ``copies:<N>``
    ``comparison_chromosome_completeness.tsv`` state / n_copies of reference ``chrom``
    (``|`` separates accepted values: ``state:single|gapped``). ``chrom``
    may be a comma-separated list or a chromosome set the benchmark names
    (``CHROM_SETS`` of its evaluate.py, e.g. ``autosomes``).
``class:<CLASS>`` / ``not_class:<CLASS>``
    ``contig_summary.tsv`` classification of the contig whose
    ``original_name`` is ``chrom`` (``*_random``-style globs allowed with
    ``not_class``: every matching contig must pass).
``call:<TYPE>`` / ``call:<TYPE>@<PREFIX>``
    A ``medium``/``high`` ``rearrangements.tsv`` row of that
    ``rearrangement_type`` (e.g. ``fission``) whose assigned reference is
    ``chrom`` (``*``: any), on a contig whose ``original_name`` starts with
    ``PREFIX`` when one is given; no coordinates.
``subgenome:<PREFIX>=<SET>,...`` / ``subgenome:none``
    Every ``chrom_assigned`` contig assigned to one of ``chrom`` (``*``: any
    chromosome) has the
    ``query_subgenome`` that the prefix of its ``original_name`` maps to
    (``hsa_=s1,ptr_=s2``); with ``none``, an empty one (the chromosome was
    not split).
``telomere:<ENDS>``
    Telomeres at the ends of the contig whose ``original_name`` is
    ``chrom`` (``coord_system=query``), or of the ``chrom_assigned``
    contigs on reference ``chrom`` taken together (``coord_system=ref``:
    an end counts when any of them has it), in reference orientation
    (``reversed`` swaps the contig's 5' and 3' ends): ``both``, ``start``
    (only at the end aligned to the start of the reference chromosome),
    ``end`` (only at the other) or ``neither``; ``|`` separates accepted
    values. An end without a call (empty or ``NA``) fails the row.
``none``
    Documented, not expected to be visible to dnadis (``detectable=no``).

Reference chromosome names (``chrom`` of ``coord_system=ref`` rows,
``assigned_ref_id``, ``partner_ref_id``, ``ref_id``) compare without regard to
case: dnadis reports a reference ``Chr1`` as ``chr1`` in its per-contig and
per-call tables.

``check`` decides what a miss means: ``hard`` rows must pass (the
integration test asserts them), ``scored`` rows count towards recall
(reported per expectation kind), ``info`` rows are reported only.

Writes ``benchmark_report.tsv`` (one row per inventory row) and
``unmatched_calls.tsv`` (medium/high rearrangement calls that match no
expected inversion or ``call:`` row: candidate false positives) to ``--out`` (default RESULTS_DIR).
"""
from __future__ import annotations

import argparse
import csv
import fnmatch
import sys
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Tuple

MIN_OVERLAP = 0.5
CALL_CONFIDENCES = ("medium", "high")
TELOMERE_ENDS = ("both", "start", "end", "neither")
# Inventory rows with this query score the reference sequences themselves.
REFERENCE_QUERY = "reference"


@dataclass
class Expectation:
    id: str
    query: str
    chrom: str
    coord_system: str
    start: Optional[int]
    end: Optional[int]
    type: str
    expected: str
    check: str
    verified: bool
    source: str
    notes: str = ""
    # ``chrom`` with named chromosome sets expanded (read_inventory); None:
    # ``chrom`` split on commas.
    chroms: Optional[List[str]] = None


@dataclass
class Outcome:
    exp: Expectation
    status: str          # pass | fail | not_scored
    observed: str


@dataclass
class QueryResults:
    contigs: List[Dict[str, str]] = field(default_factory=list)
    calls: List[Dict[str, str]] = field(default_factory=list)
    completeness: Dict[str, Dict[str, str]] = field(default_factory=dict)
    found: bool = False


def _ref_key(name: Optional[str]) -> str:
    """Reference chromosome name for comparison (case-insensitive)."""
    return (name or "").strip().lower()


def _int_or_none(v: str) -> Optional[int]:
    v = (v or "").strip()
    return int(v.replace(",", "")) if v else None


def _read_tsv(path: Path) -> List[Dict[str, str]]:
    with path.open() as fh:
        lines = (ln for ln in fh if ln.strip() and not ln.startswith("#"))
        return list(csv.DictReader(lines, delimiter="\t"))


def read_inventory(path: Path,
                   chrom_sets: Optional[Dict[str, List[str]]] = None) -> List[Expectation]:
    """Rows of *path*; *chrom_sets* names chromosome lists that ``chrom``
    may use (``autosomes``)."""
    out = []
    for r in _read_tsv(path):
        out.append(Expectation(
            id=r["id"], query=r["query"], chrom=r["chrom"],
            coord_system=r["coord_system"] or "ref",
            start=_int_or_none(r["start"]), end=_int_or_none(r["end"]),
            type=r["type"], expected=r["expected"], check=r["check"],
            verified=r["verified"].strip().lower() == "yes",
            source=r["source"], notes=r.get("notes", "") or "",
            chroms=_expand_chroms(r["chrom"], chrom_sets or {}),
        ))
    return out


def _completeness_path(results_dir: Path) -> Optional[Path]:
    """``<comparison>_chromosome_completeness.tsv`` (``comparison_`` by
    default); the newest one, with a warning, when there are several."""
    paths = sorted(results_dir.glob("*chromosome_completeness.tsv"),
                   key=lambda p: (p.stat().st_mtime, p.name))
    if len(paths) > 1:
        print(f"[warn] {len(paths)} chromosome completeness tables in {results_dir}; "
              f"using the newest, {paths[-1].name}", file=sys.stderr)
    return paths[-1] if paths else None


def read_results(results_dir: Path, queries: Iterable[str]) -> Dict[str, QueryResults]:
    cc_path = _completeness_path(results_dir)
    completeness = _read_tsv(cc_path) if cc_path else []
    out: Dict[str, QueryResults] = {}
    for q in sorted(set(queries)):
        qr = QueryResults()
        if q == REFERENCE_QUERY:
            lengths = results_dir / "reference" / "reference.ref_lengths.tsv"
            if lengths.exists():
                qr.found = True
                qr.contigs = [dict(r, original_name=r["ref_id"], reversed="no",
                                   classification="reference")
                              for r in _read_tsv(lengths)]
            out[q] = qr
            continue
        summary = results_dir / q / f"{q}.contig_summary.tsv"
        if summary.exists():
            qr.found = True
            qr.contigs = _read_tsv(summary)
            rearr = results_dir / q / f"{q}.rearrangements.tsv"
            qr.calls = _read_tsv(rearr) if rearr.exists() else []
        qr.completeness = {_ref_key(r["ref_id"]): r for r in completeness if r["assembly"] == q}
        out[q] = qr
    return out


def _overlap_bp(a0: int, a1: int, b0: int, b1: int) -> int:
    return max(0, min(a1, b1) - max(a0, b0))


def _reciprocal_overlap(a0: int, a1: int, b0: int, b1: int) -> float:
    """Overlap as a fraction of the longer interval (so of both)."""
    longer = max(a1 - a0, b1 - b0)
    return _overlap_bp(a0, a1, b0, b1) / longer if longer > 0 else 0.0


def _call_interval(call: Dict[str, str], exp: Expectation) -> Optional[Tuple[int, int]]:
    """Interval of *call* in *exp*'s coordinate system, or None if the call
    is not on *exp*'s chromosome."""
    if exp.coord_system == "query":
        if call.get("original_name") != exp.chrom:
            return None
        s, e = _int_or_none(call["query_start"]), _int_or_none(call["query_end"])
    else:
        # ref_start/ref_end are on the partner for translocations and
        # fusions, on the assigned chromosome otherwise.
        if _ref_key(call.get("partner_ref_id") or call.get("assigned_ref_id")) != _ref_key(exp.chrom):
            return None
        s, e = _int_or_none(call["ref_start"]), _int_or_none(call["ref_end"])
    if s is None or e is None:
        return None
    return (min(s, e), max(s, e))


def _calls_overlapping(qr: QueryResults, exp: Expectation, min_frac: float,
                       types: Optional[Tuple[str, ...]] = None,
                       confidences: Optional[Tuple[str, ...]] = None) -> List[Dict[str, str]]:
    hits = []
    for c in qr.calls:
        if types and c["rearrangement_type"] not in types:
            continue
        if confidences and c["confidence"] not in confidences:
            continue
        if exp.chrom == "*":
            hits.append(c)
            continue
        iv = _call_interval(c, exp)
        if iv is None or exp.start is None or exp.end is None:
            continue
        if min_frac > 0:
            if _reciprocal_overlap(iv[0], iv[1], exp.start, exp.end) >= min_frac:
                hits.append(c)
        elif _overlap_bp(iv[0], iv[1], exp.start, exp.end) > 0:
            hits.append(c)
    return hits


def _describe(calls: List[Dict[str, str]]) -> str:
    return "; ".join(
        f"{c['rearrangement_type']}:{c['original_name']}:{c['query_start']}-{c['query_end']}"
        f"->{c.get('partner_ref_id') or c['assigned_ref_id']}:{c['ref_start']}-{c['ref_end']}({c['confidence']})"
        for c in calls[:5]
    ) + (f"; +{len(calls) - 5} more" if len(calls) > 5 else "")


def _expand_chroms(chrom: str, chrom_sets: Dict[str, List[str]]) -> List[str]:
    out: List[str] = []
    for part in chrom.split(","):
        part = part.strip()
        out.extend(chrom_sets.get(part, [part]))
    return out


def _chroms(exp: Expectation) -> List[str]:
    return exp.chroms if exp.chroms is not None else _expand_chroms(exp.chrom, {})


def _check_completeness(qr: QueryResults, exp: Expectation) -> Tuple[bool, str]:
    key, _, want = exp.expected.partition(":")
    accepted = set(want.split("|"))
    col = "state" if key == "state" else "n_copies"
    bad, seen = [], []
    for chrom in _chroms(exp):
        row = qr.completeness.get(_ref_key(chrom))
        got = row[col] if row else "missing"
        seen.append(f"{chrom}={got}")
        if got not in accepted:
            bad.append(f"{chrom}={got}")
    if bad:
        return False, "; ".join(bad)
    return True, "all " + want if len(seen) > 3 else "; ".join(seen)


def _check_class(qr: QueryResults, exp: Expectation) -> Tuple[bool, str]:
    negate = exp.expected.startswith("not_class:")
    want = exp.expected.split(":", 1)[1]
    rows = [r for r in qr.contigs if fnmatch.fnmatchcase(r.get("original_name", ""), exp.chrom)]
    if not rows:
        return negate and any(ch in exp.chrom for ch in "*?["), "no matching contig"
    bad = [f"{r['original_name']}={r['classification']}" for r in rows
           if (r["classification"] == want) == negate]
    if bad:
        return False, "; ".join(bad[:5]) + (f"; +{len(bad) - 5} more" if len(bad) > 5 else "")
    if len(rows) == 1:
        return True, rows[0]["classification"]
    return True, f"{len(rows)} contigs"


def _on_chroms(exp: Expectation, ref_id: Optional[str]) -> bool:
    """Whether *ref_id* is one of the row's chromosomes (``*``: any)."""
    return bool(ref_id) and (exp.chrom == "*"
                             or _ref_key(ref_id) in {_ref_key(c) for c in _chroms(exp)})


def _typed_calls(qr: QueryResults, exp: Expectation) -> List[Dict[str, str]]:
    """Medium/high calls of the ``call:<TYPE>[@PREFIX]`` row's type on its
    chromosome, on contigs named with PREFIX when one is given."""
    want, _, prefix = exp.expected.split(":", 1)[1].partition("@")
    return [c for c in qr.calls
            if c["rearrangement_type"] == want and c["confidence"] in CALL_CONFIDENCES
            and _on_chroms(exp, c.get("assigned_ref_id"))
            and c.get("original_name", "").startswith(prefix)]


def _subgenome_sets(exp: Expectation) -> Dict[str, str]:
    """``PREFIX -> SET`` of a ``subgenome:`` row (empty for ``none``)."""
    want = exp.expected.split(":", 1)[1]
    if want == "none":
        return {}
    sets: Dict[str, str] = {}
    for part in want.split(","):
        prefix, eq, sg = part.partition("=")
        if not eq or not prefix.strip() or not sg.strip():
            raise ValueError(f"{exp.id}: expected subgenome:<PREFIX>=<SET>,... or "
                             f"subgenome:none, got {exp.expected!r}")
        sets[prefix.strip()] = sg.strip()
    return sets


def _check_subgenome(qr: QueryResults, exp: Expectation) -> Tuple[bool, str]:
    sets = _subgenome_sets(exp)
    rows = [r for r in qr.contigs
            if r.get("classification") == "chrom_assigned"
            and _on_chroms(exp, r.get("assigned_ref_id"))]
    if not rows:
        return False, "no chrom_assigned contig"
    bad = []
    for r in rows:
        name, got = r.get("original_name", ""), (r.get("query_subgenome") or "").strip()
        expected = next((sg for prefix, sg in sets.items() if name.startswith(prefix)), "")
        if got != expected:
            ident = r.get("seq_identity_vs_ref") or ""
            bad.append(f"{name}({r['assigned_ref_id']})={got or 'none'}"
                       + (f"@{ident}" if ident else ""))
    if bad:
        return False, "; ".join(bad[:6]) + (f"; +{len(bad) - 6} more" if len(bad) > 6 else "")
    counts: Dict[str, int] = {}
    for r in rows:
        sg = (r.get("query_subgenome") or "").strip() or "none"
        counts[sg] = counts.get(sg, 0) + 1
    return True, ", ".join(f"{k}:{v}" for k, v in sorted(counts.items()))


def _yes(v: Optional[str]) -> bool:
    return (v or "").strip().lower() in ("yes", "true", "1")


def _uncalled_ends(rows: List[Dict[str, str]]) -> List[str]:
    """``name:column=value`` for each end of *rows* without a telomere call
    (``has_5p_telomere``/``has_3p_telomere`` other than yes/no: empty for a
    contig without a reference assignment, ``NA`` with --skip-telomeres)."""
    out = []
    for r in rows:
        for col in ("has_5p_telomere", "has_3p_telomere"):
            v = (r.get(col) or "").strip()
            if v.lower() not in ("yes", "no"):
                out.append(f"{r.get('original_name', '')}:{col}={v or 'empty'}")
    return out


def _telomere_ends(rows: List[Dict[str, str]]) -> str:
    """``both``/``start``/``end``/``neither``: telomeres at the reference-start
    and reference-end ends of *rows* taken together."""
    start = end = False
    for r in rows:
        five, three = _yes(r.get("has_5p_telomere")), _yes(r.get("has_3p_telomere"))
        if _yes(r.get("reversed")):
            five, three = three, five
        start, end = start or five, end or three
    return {(True, True): "both", (True, False): "start",
            (False, True): "end", (False, False): "neither"}[(start, end)]


def _check_telomere(qr: QueryResults, exp: Expectation) -> Tuple[bool, str]:
    accepted = set(exp.expected.split(":", 1)[1].split("|"))
    if exp.coord_system == "query":
        rows = [r for r in qr.contigs if r.get("original_name") == exp.chrom]
    else:
        rows = [r for r in qr.contigs if r.get("classification") == "chrom_assigned"
                and _on_chroms(exp, r.get("assigned_ref_id"))]
    if not rows:
        return False, "no matching contig"
    uncalled = _uncalled_ends(rows)
    if uncalled:
        return False, "no telomere call: " + "; ".join(uncalled[:4])
    got = _telomere_ends(rows)
    names = ",".join(r.get("original_name", "") for r in rows[:3])
    return got in accepted, f"{got} ({names}{'...' if len(rows) > 3 else ''})"


def evaluate_one(exp: Expectation, qr: QueryResults) -> Outcome:
    if exp.expected == "none":
        return Outcome(exp, "not_scored", "")
    if not qr.found:
        return Outcome(exp, "fail", "query results missing")
    kind = exp.expected.split(":", 1)[0]
    if kind == "inversion":
        hits = _calls_overlapping(qr, exp, MIN_OVERLAP, types=("inversion",),
                                  confidences=CALL_CONFIDENCES)
        return Outcome(exp, "pass" if hits else "fail", _describe(hits))
    if kind == "no_call":
        hits = _calls_overlapping(qr, exp, 0.0, confidences=CALL_CONFIDENCES)
        return Outcome(exp, "fail" if hits else "pass", _describe(hits))
    if kind in ("state", "copies"):
        ok, obs = _check_completeness(qr, exp)
        return Outcome(exp, "pass" if ok else "fail", obs)
    if kind in ("class", "not_class"):
        ok, obs = _check_class(qr, exp)
        return Outcome(exp, "pass" if ok else "fail", obs)
    if kind == "call":
        hits = _typed_calls(qr, exp)
        return Outcome(exp, "pass" if hits else "fail", _describe(hits))
    if kind == "subgenome":
        ok, obs = _check_subgenome(qr, exp)
        return Outcome(exp, "pass" if ok else "fail", obs)
    if kind == "telomere":
        ok, obs = _check_telomere(qr, exp)
        return Outcome(exp, "pass" if ok else "fail", obs)
    raise ValueError(f"{exp.id}: unknown expectation {exp.expected!r}")


def unmatched_calls(inventory: List[Expectation], results: Dict[str, QueryResults]):
    """Medium/high calls that match no expected call of their query.

    Only rows expecting a call (``inversion``, ``call:<TYPE>``) can explain a
    call: one inside a ``none`` or ``no_call`` region is a candidate false
    positive too.
    """
    out = []
    for q, qr in results.items():
        expected_inv = [e for e in inventory if e.query == q and e.expected == "inversion"]
        expected_typed = [e for e in inventory
                          if e.query == q and expectation_kind(e) == "call"]
        for c in qr.calls:
            if c["confidence"] not in CALL_CONFIDENCES:
                continue
            one = QueryResults(calls=[c])
            if any(c in _calls_overlapping(one, e, MIN_OVERLAP, types=("inversion",))
                   for e in expected_inv):
                continue
            if any(_typed_calls(one, e) for e in expected_typed):
                continue
            out.append((q, c))
    return out


def evaluate(results_dir: Path, inventory: List[Expectation]) -> List[Outcome]:
    results = read_results(results_dir, (e.query for e in inventory))
    return [evaluate_one(e, results[e.query]) for e in inventory]


def write_report(outcomes: List[Outcome], path: Path) -> None:
    with path.open("w") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["id", "query", "chrom", "start", "end", "type", "expected",
                    "check", "verified", "status", "observed"])
        for o in outcomes:
            e = o.exp
            w.writerow([e.id, e.query, e.chrom,
                        "" if e.start is None else e.start,
                        "" if e.end is None else e.end, e.type,
                        e.expected, e.check, "yes" if e.verified else "no",
                        o.status, o.observed])


def expectation_kind(exp: Expectation) -> str:
    """``inversion``, ``no_call``, ``state``, ``copies``, ``class``, ..."""
    return exp.expected.split(":", 1)[0]


def recall(outcomes: List[Outcome], kind: str = "inversion") -> Dict[str, Tuple[int, int]]:
    """Per query, (found, total) over the verified ``scored`` rows of one
    expectation kind."""
    out: Dict[str, Tuple[int, int]] = {}
    for o in outcomes:
        if o.exp.check != "scored" or not o.exp.verified or expectation_kind(o.exp) != kind:
            continue
        found, total = out.get(o.exp.query, (0, 0))
        out[o.exp.query] = (found + (o.status == "pass"), total + 1)
    return out


def summarize(outcomes: List[Outcome]) -> str:
    lines = []
    kinds = sorted({expectation_kind(o.exp) for o in outcomes if o.exp.check == "scored"})
    by_kind = {k: recall(outcomes, k) for k in kinds}
    for q in sorted({o.exp.query for o in outcomes}):
        mine = [o for o in outcomes if o.exp.query == q]
        hard = [o for o in mine if o.exp.check == "hard"]
        hard_fail = [o for o in hard if o.status == "fail"]
        scored = [f"{k} {by_kind[k][q][0]}/{by_kind[k][q][1]}"
                  for k in kinds if q in by_kind[k]]
        lines.append(
            f"{q}: hard {len(hard) - len(hard_fail)}/{len(hard)} pass"
            + (f"; scored found: {', '.join(scored)}" if scored else "")
        )
        for o in hard_fail:
            lines.append(f"  FAIL {o.exp.id} ({o.exp.expected} {o.exp.chrom}): {o.observed}")
    return "\n".join(lines)


def main(argv: Optional[List[str]] = None, *, inventory: Path,
         chrom_sets: Optional[Dict[str, List[str]]] = None,
         description: str = "Score a dnadis run on an assembly benchmark.") -> int:
    """Command line of a benchmark's evaluate.py: *inventory* is its
    expected_differences.tsv, *chrom_sets* its named chromosome sets."""
    ap = argparse.ArgumentParser(description=description)
    ap.add_argument("results_dir", type=Path)
    ap.add_argument("--inventory", type=Path, default=inventory)
    ap.add_argument("--out", type=Path, default=None,
                    help="Directory for benchmark_report.tsv and unmatched_calls.tsv [RESULTS_DIR]")
    args = ap.parse_args(argv)

    inventory = read_inventory(args.inventory, chrom_sets)
    results = read_results(args.results_dir, (e.query for e in inventory))
    outcomes = [evaluate_one(e, results[e.query]) for e in inventory]
    out = args.out or args.results_dir
    out.mkdir(parents=True, exist_ok=True)
    write_report(outcomes, out / "benchmark_report.tsv")
    extra = unmatched_calls(inventory, results)
    with (out / "unmatched_calls.tsv").open("w") as fh:
        cols = ["contig", "original_name", "assigned_ref_id", "rearrangement_type",
                "partner_ref_id", "query_start", "query_end", "ref_start", "ref_end",
                "span_bp", "confidence"]
        fh.write("query\t" + "\t".join(cols) + "\n")
        for q, c in extra:
            fh.write(q + "\t" + "\t".join(c.get(k, "") for k in cols) + "\n")
    print(summarize(outcomes))
    print(f"{len(extra)} medium/high calls match no expected call (unmatched_calls.tsv)")
    return 1 if any(o.status == "fail" and o.exp.check == "hard" for o in outcomes) else 0


