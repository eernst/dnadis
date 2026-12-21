#!/usr/bin/env python3
"""Score the Arabidopsis misjoin benchmark.

    python3 benchmarks/arabidopsis/misjoin/evaluate.py OUT_DIR MISJOIN_DIR

OUT_DIR is run_dnadis.sh's output folder and MISJOIN_DIR the folder
fetch_data.sh built the fragmented query in (with its truth files).

Misjoin calls. For each evidence mode (``sisters_reads``: the assess run;
``reads_only``; ``sisters_only``), every planted junction gets the call of
the misjoins.tsv row whose break interval holds it (within ``TOLERANCE``;
of several rows, the one with the strongest action), or ``no_call``. Rows
that hold no planted junction are false positives. Writes
OUT_DIR/misjoin_report.tsv (one row per mode and planted junction) and
OUT_DIR/misjoin_false_calls.tsv, and prints per mode the actions per kind of
planted join and the false calls per action.

Scaffolds. The scaffold AGP of the query (``dnadis scaffold``, from the
broken query) is traced through the break AGP and the truth parts to places
in the Col-0 assembly. Each join between consecutive places in a scaffold
(a component boundary, or a planted junction left unbroken inside a
component) is ``correct`` when both places are on one chromosome, on one
strand, in order along the scaffold, with no other part of the query
between them in the Col-0 assembly; otherwise ``wrong``. Writes OUT_DIR/scaffold_joins_report.tsv and prints
the counts, and how many scaffolds each chromosome is in.
"""
import csv
import sys
from collections import Counter, defaultdict
from pathlib import Path
from typing import Dict, List, Optional, Tuple

QUERY = "col0_frag"
TOLERANCE = 20_000
MODES = {
    "sisters_reads": ("run", QUERY),
    "reads_only": ("reads_only", ""),
    "sisters_only": ("sisters_only", ""),
}
ACTION_RANK = {"break": 0, "review": 1, "keep": 2}

Place = Tuple[str, int, int, str]   # chrom, start, end, strand (Col-0 assembly)


def read_tsv(path: Path) -> List[Dict[str, str]]:
    with path.open() as fh:
        return list(csv.DictReader((ln for ln in fh if not ln.startswith("#")), delimiter="\t"))


def _int(v: str) -> Optional[int]:
    return int(float(v)) if v not in ("", "NA", None) else None


def misjoin_path(out: Path, mode: str) -> Path:
    folder, sub = MODES[mode]
    return out / folder / sub / f"{QUERY}.misjoins.tsv"


def holds(row: Dict[str, str], join: Dict[str, str]) -> bool:
    """Whether the row's break interval holds the planted junction."""
    lo, hi = _int(row.get("break_lo", "")), _int(row.get("break_hi", ""))
    pos = _int(row.get("break_pos", ""))
    lo = pos if lo is None else lo
    hi = pos if hi is None else hi
    if lo is None:
        return False
    j_lo = _int(join["gap_start"]) if join["gap_start"] else int(join["pos"])
    j_hi = _int(join["gap_end"]) if join["gap_end"] else int(join["pos"])
    return lo - TOLERANCE <= j_hi and j_lo <= hi + TOLERANCE


def score_calls(out: Path, joins: List[Dict[str, str]]):
    report, false_calls, summary = [], [], {}
    for mode in MODES:
        path = misjoin_path(out, mode)
        if not path.is_file():
            print(f"[warn] {mode}: {path} missing")
            continue
        rows = [r for r in read_tsv(path) if r.get("assembly", QUERY) == QUERY]
        used = set()
        kinds: Dict[str, Counter] = defaultdict(Counter)
        for j in joins:
            hits = [(i, r) for i, r in enumerate(rows)
                    if r["contig"] == j["contig"] and holds(r, j)]
            used.update(i for i, _ in hits)
            best = min(hits, key=lambda h: ACTION_RANK.get(h[1]["action"], 3))[1] if hits else None
            outcome = f"{best['action']}/{best['confidence']}" if best else "no_call"
            kinds[j["kind"]][best["action"] if best else "no_call"] += 1
            offset = ""
            if best and best["action"] == "break" and _int(best["break_pos"]) is not None:
                offset = str(_int(best["break_pos"]) - int(j["pos"]))
            report.append({
                "mode": mode, "contig": j["contig"], "pos": j["pos"], "kind": j["kind"],
                "outcome": outcome,
                "call": best["call"] if best else "",
                "junction_type": best.get("junction_type", "") if best else "",
                "break_offset": offset,
                "flags": best.get("flags", "") if best else "",
                "evidence": best.get("evidence", "") if best else "",
            })
        fc = Counter()
        for i, r in enumerate(rows):
            if i in used:
                continue
            fc[r["action"]] += 1
            false_calls.append({"mode": mode, **{k: r.get(k, "") for k in (
                "contig", "junction_id", "break_pos", "junction_type", "call", "action",
                "confidence", "left_ref", "right_ref", "flags", "evidence")}})
        summary[mode] = (kinds, fc)
    return report, false_calls, summary


# --- scaffolds --------------------------------------------------------------

def read_agp_w(path: Path) -> Dict[str, List[Tuple[str, int, int, str]]]:
    """Object -> its components in order: (name, start, end (0-based, half-open), orientation)."""
    objs: Dict[str, List[Tuple[str, int, int, str]]] = defaultdict(list)
    with path.open() as fh:
        for ln in fh:
            if ln.startswith("#") or not ln.strip():
                continue
            f = ln.rstrip("\n").split("\t")
            if f[4] in ("N", "U"):
                continue
            objs[f[0]].append((f[5], int(f[6]) - 1, int(f[7]), "-" if f[8] == "-" else "+"))
    return objs


def _flip(s: str) -> str:
    return "-" if s == "+" else "+"


def truth_places(parts: List[Dict[str, str]], contig: str, start: int, end: int,
                 orient: str) -> List[Tuple[Place, bool]]:
    """Places in the Col-0 assembly of contig[start:end], in the order of the
    range read on strand *orient*; each with whether a planted junction
    precedes it inside the range."""
    out = []
    for p in parts:
        if p["contig"] != contig or p["chrom"] == "gap":
            continue
        cs, ce = int(p["contig_start"]), int(p["contig_end"])
        lo, hi = max(cs, start), min(ce, end)
        if lo >= hi:
            continue
        s, e, st = int(p["start"]), int(p["end"]), p["strand"]
        if st == "+":
            place = (p["chrom"], s + (lo - cs), s + (hi - cs), "+")
        else:
            place = (p["chrom"], e - (hi - cs), e - (lo - cs), "-")
        out.append(place)
    if orient == "-":
        out = [(c, s, e, _flip(st)) for c, s, e, st in reversed(out)]
    return [(pl, i > 0) for i, pl in enumerate(out)]


def follows(a: Place, b: Place, midpoints: Dict[str, List[int]], slack: int = 1_000) -> bool:
    """b continues a along the scaffold: one chromosome and strand, in order,
    with no other part of the query between them in the Col-0 assembly."""
    if a[0] != b[0] or a[3] != b[3]:
        return False
    lo, hi = (a[2], b[1]) if a[3] == "+" else (b[2], a[1])
    if lo - slack > hi:
        return False
    return not any(lo < m < hi for m in midpoints[a[0]])


def score_scaffolds(out: Path, parts: List[Dict[str, str]]):
    folder = out / "run" / "scaffold" / QUERY
    agps = sorted(folder.glob(f"{QUERY}*.chrs.scaffolds.agp"))
    if not agps:
        print(f"[warn] no scaffold AGP in {folder}")
        return [], None
    scaffolds = read_agp_w(agps[0])
    broken_path = out / "run" / QUERY / f"{QUERY}.broken.agp"
    broken = read_agp_w(broken_path) if broken_path.is_file() else {}
    rows, chrom_scaffolds = [], defaultdict(set)
    midpoints: Dict[str, List[int]] = defaultdict(list)
    for p in parts:
        if p["chrom"] != "gap":
            midpoints[p["chrom"]].append((int(p["start"]) + int(p["end"])) // 2)
    for scaf, comps in scaffolds.items():
        places: List[Tuple[Place, str]] = []   # place, how it joins the one before
        for k, (comp, cs, ce, orient) in enumerate(comps):
            # component -> ranges of input contigs
            if comp in broken:
                pieces = []
                for c, s, e, o in broken[comp]:
                    pieces.append((c, s, e, o))
                # the component range within the piece (pieces are one W row)
                c, s, e, o = pieces[0]
                ranges = [(c, s + cs, s + ce, o if orient == "+" else _flip(o))]
            else:
                ranges = [(comp, cs, ce, orient)]
            for c, s, e, o in ranges:
                for pl, inner in truth_places(parts, c, s, e, o):
                    how = "unbroken_junction" if inner else ("first" if not places else "scaffold_join")
                    places.append((pl, how))
                    chrom_scaffolds[pl[0]].add(scaf)
        for (a, _), (b, how) in zip(places, places[1:]):
            rows.append({"scaffold": scaf, "join": how,
                         "left": f"{a[0]}:{a[1]}-{a[2]}:{a[3]}",
                         "right": f"{b[0]}:{b[1]}-{b[2]}:{b[3]}",
                         "status": "correct" if follows(a, b, midpoints) else "wrong"})
    return rows, chrom_scaffolds


def write_tsv(path: Path, rows: List[Dict[str, str]]) -> None:
    if not rows:
        return
    with path.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def main(argv=None) -> int:
    argv = sys.argv[1:] if argv is None else argv
    if len(argv) != 2:
        print(__doc__.strip().splitlines()[2].strip(), file=sys.stderr)
        return 2
    out, data = Path(argv[0]), Path(argv[1])
    joins = read_tsv(data / "col0_frag.fa.joins.tsv")
    parts = read_tsv(data / "col0_frag.fa.parts.tsv")

    report, false_calls, summary = score_calls(out, joins)
    write_tsv(out / "misjoin_report.tsv", report)
    write_tsv(out / "misjoin_false_calls.tsv", false_calls)
    kinds_order = sorted({j["kind"] for j in joins})
    for mode, (kinds, fc) in summary.items():
        print(f"== {mode}")
        for kind in kinds_order:
            c = kinds[kind]
            print(f"  {kind:<20} " + ", ".join(f"{a} {c[a]}" for a in
                                                ("break", "review", "keep", "no_call") if c[a]))
        print("  false calls: " + (", ".join(f"{a} {n}" for a, n in sorted(fc.items())) or "none"))

    rows, chrom_scaffolds = score_scaffolds(out, parts)
    write_tsv(out / "scaffold_joins_report.tsv", rows)
    if chrom_scaffolds is not None:
        c = Counter((r["join"], r["status"]) for r in rows)
        print("== scaffolds")
        for join in ("scaffold_join", "unbroken_junction"):
            print(f"  {join:<18} correct {c[(join, 'correct')]}, wrong {c[(join, 'wrong')]}")
        print("  scaffolds per chromosome: " + ", ".join(
            f"{ch} {len(s)}" for ch, s in sorted(chrom_scaffolds.items())))
    return 0


if __name__ == "__main__":
    sys.exit(main())
