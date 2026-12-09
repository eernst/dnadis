#!/usr/bin/env python3
"""Compare benchmark depth outputs against a reference depth run.

Usage: compare.py BENCH_DIR REF_REGIONS CONTIG_SUMMARY [--pairs CASE=REF ...]

For each case directory under BENCH_DIR with a depth.regions.bed.gz, reports
cost (wall, CPU, peak RSS from /usr/bin/time -v) and agreement with the
reference: per-contig depth_ratio (median window depth over the median of
the chromosome-scale chrom_assigned contigs, as cli.py computes it),
target_depth_ratio over each redundancy region, and window depth correlation
at 1 kb and 100 kb after scaling each run by its own baseline. ``--pairs``
compares a case against another case instead (same reads, other method).
Writes summary.tsv and contigs.tsv to BENCH_DIR.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import json
import re
import statistics
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from dnadis.analysis.read_depth import parse_mosdepth_regions  # noqa: E402

MIN_CONTIG = 100_000  # contigs below this are reported but not in the "large" stats


def load_regions(path: Path):
    out = {}
    with gzip.open(path, "rt") as fh:
        for line in fh:
            c, s, e, d = line.rstrip("\n").split("\t")[:4]
            out.setdefault(c, []).append((int(s), int(e), float(d)))
    return out


def window_vector(regions, contigs, ncap):
    vals = []
    for c in contigs:
        vals.extend(d for _, _, d in regions.get(c, [])[:ncap[c]])
    return np.asarray(vals)


def agg(regions, contigs, n, ncap):
    """Mean depth over blocks of n windows (bp-weighted)."""
    vals = []
    for c in contigs:
        w = regions.get(c, [])[:ncap[c]]
        for i in range(0, len(w), n):
            blk = w[i:i + n]
            bp = sum(e - s for s, e, _ in blk)
            vals.append(sum((e - s) * d for s, e, d in blk) / bp)
    return np.asarray(vals)


def time_file(path: Path):
    t = {}
    if not path.exists():
        return t
    for line in path.read_text().splitlines():
        line = line.strip()
        if line.startswith("User time"):
            t["user"] = float(line.split(":")[-1])
        elif line.startswith("System time"):
            t["sys"] = float(line.split(":")[-1])
        elif line.startswith("Maximum resident"):
            t["rss_kb"] = int(line.split(":")[-1])
        elif line.startswith("Elapsed (wall clock)"):
            v = line.split("): ")[-1].split(":")
            secs = 0.0
            for part in v:
                secs = secs * 60 + float(part)
            t["wall"] = secs
    return t


def cost(case_dir: Path):
    cpu = wall = 0.0
    rss = 0
    for name in ("time.map.txt", "time.index.txt", "time.depth.txt"):
        t = time_file(case_dir / name)
        cpu += t.get("user", 0) + t.get("sys", 0)
        wall += t.get("wall", 0)
        rss = max(rss, t.get("rss_kb", 0))
    mapper = {}
    err = case_dir / "map.err"
    if err.exists():
        m = re.search(r"Real time: ([\d.]+) sec; CPU: ([\d.]+) sec; Peak RSS: ([\d.]+) GB",
                      err.read_text())
        if m:
            mapper = {"mapper_wall": float(m[1]), "mapper_cpu": float(m[2]),
                      "mapper_rss_gb": float(m[3])}
    return {"wall_s": wall, "cpu_s": cpu, "peak_rss_gb": rss / 1e6, **mapper}


def ratios(stats, baseline_contigs):
    base = statistics.median(stats[c].median_depth for c in baseline_contigs)
    return base, {c: (s.median_depth / base if base else float("nan")) for c, s in stats.items()}


def region_medians(regions, wanted):
    out = {}
    for key, (c, s, e) in wanted.items():
        v = [d for ws, _, d in regions.get(c, []) if s <= ws < e]
        out[key] = statistics.median(v) if v else float("nan")
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("bench", type=Path)
    ap.add_argument("ref_regions", type=Path)
    ap.add_argument("contig_summary", type=Path)
    ap.add_argument("--pairs", nargs="*", default=[],
                    help="CASE=OTHER: compare CASE against case OTHER")
    a = ap.parse_args()

    rows = list(csv.DictReader(open(a.contig_summary), delimiter="\t"))
    lengths = {r["original_name"]: int(r["length"]) for r in rows}
    new2orig = {r["contig"]: r["original_name"] for r in rows}
    baseline_contigs = [r["original_name"] for r in rows
                        if r["classification"] == "chrom_assigned"
                        and r["is_chromosome_scale"] == "yes"]
    redund = {}
    for r in rows:
        if r.get("redundancy_target") and r.get("redundancy_region"):
            s, e = r["redundancy_region"].split("-")
            redund[r["original_name"]] = (new2orig.get(r["redundancy_target"], r["redundancy_target"]),
                                          int(s) - 1, int(e))
    contigs = list(lengths)
    large = [c for c in contigs if lengths[c] >= MIN_CONTIG]

    refs = {"full_mosdepth": a.ref_regions}
    cases = {}
    for d in sorted(a.bench.iterdir()):
        f = d / "depth.regions.bed.gz"
        if f.exists():
            cases[d.name] = f
    all_paths = {**refs, **cases}
    cache = {}

    def get(name):
        if name not in cache:
            p = all_paths[name]
            stats = parse_mosdepth_regions(p, lengths)
            regions = load_regions(p)
            base, rat = ratios(stats, baseline_contigs)
            tdr = {k: v / base for k, v in region_medians(regions, redund).items()}
            cache[name] = dict(stats=stats, regions=regions, base=base, ratio=rat, tdr=tdr)
        return cache[name]

    pairs = [(c, "full_mosdepth") for c in cases]
    for p in a.pairs:
        x, y = p.split("=")
        pairs.append((x, y))

    out_rows, contig_rows = [], []
    for case, ref in pairs:
        if case not in all_paths or ref not in all_paths:
            continue
        A, R = get(case), get(ref)
        cdir = a.bench / case
        sample = json.loads((cdir / "sample.json").read_text()) if (cdir / "sample.json").exists() else {}
        dr = {c: A["ratio"][c] - R["ratio"][c] for c in contigs}
        dl = [abs(dr[c]) for c in large]
        rel = [abs(A["ratio"][c] / R["ratio"][c] - 1) for c in large if R["ratio"][c] > 0]
        tdr = [abs(A["tdr"][k] - R["tdr"][k]) for k in redund
               if np.isfinite(A["tdr"][k]) and np.isfinite(R["tdr"][k])]
        cross = sum((A["tdr"][k] <= 0.75) != (R["tdr"][k] <= 0.75) for k in redund)
        crossr = sum((A["ratio"][c] <= 0.75) != (R["ratio"][c] <= 0.75) for c in contigs)
        # Windows are paired by (contig, index). Runs made on slightly different
        # versions of an assembly (contig lengths differing by a few bp to kb)
        # are compared over the windows both have.
        ncap = {c: min(len(A["regions"].get(c, [])), len(R["regions"].get(c, []))) for c in contigs}
        for X in (A, R):
            X["w1"] = window_vector(X["regions"], contigs, ncap) / X["base"]
            X["w100"] = agg(X["regions"], contigs, 100, ncap) / X["base"]
        m1 = np.isfinite(A["w1"]) & np.isfinite(R["w1"])
        r1 = float(np.corrcoef(A["w1"][m1], R["w1"][m1])[0, 1])
        r100 = float(np.corrcoef(A["w100"], R["w100"])[0, 1])
        mad100 = float(np.median(np.abs(A["w100"] - R["w100"])))
        worst = max(large, key=lambda c: abs(dr[c]))
        row = {
            "case": case, "vs": ref,
            **(cost(cdir) if case in cases else {}),
            "sample_gb": sample.get("bases_out", 0) / 1e9 if sample else None,
            "baseline_depth": round(A["base"], 2),
            "ref_baseline_depth": round(R["base"], 2),
            "depth_ratio_max_abs_diff_large": round(max(dl), 4),
            "depth_ratio_median_rel_diff_large": round(statistics.median(rel), 4),
            "depth_ratio_worst_contig": f"{worst}:{R['ratio'][worst]:.3f}->{A['ratio'][worst]:.3f}",
            "depth_ratio_cross_0.75": crossr,
            "target_depth_ratio_max_abs_diff": round(max(tdr), 4) if tdr else None,
            "target_depth_ratio_cross_0.75": cross,
            "win1k_pearson": round(r1, 4),
            "win100k_pearson": round(r100, 4),
            "win100k_median_abs_diff": round(mad100, 4),
        }
        out_rows.append(row)
        for c in contigs:
            contig_rows.append({"case": case, "vs": ref, "contig": c, "length": lengths[c],
                                "ref_median": R["stats"][c].median_depth,
                                "median": A["stats"][c].median_depth,
                                "ref_ratio": round(R["ratio"][c], 4),
                                "ratio": round(A["ratio"][c], 4)})

    keys = []
    for r in out_rows:
        keys += [k for k in r if k not in keys]
    with open(a.bench / "summary.tsv", "w") as fh:
        w = csv.DictWriter(fh, keys, delimiter="\t")
        w.writeheader()
        w.writerows(out_rows)
    with open(a.bench / "contigs.tsv", "w") as fh:
        w = csv.DictWriter(fh, list(contig_rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(contig_rows)
    for r in out_rows:
        print("\t".join(f"{k}={v}" for k, v in r.items()))


if __name__ == "__main__":
    main()
