#!/usr/bin/env python3
"""Compare clipped-read evidence (bam_clips.py output) between two runs.

Usage: clip_agree.py CASE_CLIPS REF_CLIPS [--min-reads 3] [--slop 500]

A "site" is a 25 bp bin with at least --min-reads clipped ends of
>= 1 kb (summed over both clip sides), the kind of pile-up the misjoin check
looks for. Reports how many REF sites have a site in CASE within --slop bp
(recall) and how many CASE sites have one in REF (precision).
"""
import argparse
import bisect
import gzip
from collections import defaultdict


def sites(path, min_reads):
    acc = defaultdict(int)
    with gzip.open(path, "rt") as fh:
        for line in fh:
            c, pos, _side, n = line.split("\t")
            acc[(c, int(pos))] += int(n)
    out = defaultdict(list)
    for (c, p), n in acc.items():
        if n >= min_reads:
            out[c].append(p)
    for c in out:
        out[c].sort()
    return out


def matched(a, b, slop):
    hit = tot = 0
    for c, ps in a.items():
        qs = b.get(c, [])
        for p in ps:
            tot += 1
            i = bisect.bisect_left(qs, p - slop)
            if i < len(qs) and qs[i] <= p + slop:
                hit += 1
    return hit, tot


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("case")
    ap.add_argument("ref")
    ap.add_argument("--min-reads", type=int, default=3)
    ap.add_argument("--slop", type=int, default=500)
    a = ap.parse_args()
    A, R = sites(a.case, a.min_reads), sites(a.ref, a.min_reads)
    rh, rt = matched(R, A, a.slop)
    ph, pt = matched(A, R, a.slop)
    print(f"min_reads={a.min_reads}\tref_sites={rt}\tcase_sites={pt}\t"
          f"recall={rh / rt if rt else float('nan'):.4f}\tprecision={ph / pt if pt else float('nan'):.4f}")


if __name__ == "__main__":
    main()
