#!/usr/bin/env python3
"""Clipped alignment ends as misjoin/reads.py counts them, binned.

Usage: bam_clips.py BAM OUT.tsv.gz
Primary and supplementary records (not secondary, QC-fail or duplicate),
MAPQ >= 20, soft or hard clip >= 1 kb; one line per (contig, 25 bp bin of
the clipped end's reference position, side) with the number of reads.
Also prints record counts as JSON on stdout.
"""
import collections
import gzip
import json
import sys

import pysam

MIN_MAPQ, MIN_CLIP, BIN = 20, 1000, 25
counts = collections.Counter()
stats = collections.Counter()
with pysam.AlignmentFile(sys.argv[1]) as bam:
    for r in bam.fetch(until_eof=True):
        if r.is_unmapped or r.is_secondary or r.is_qcfail or r.is_duplicate:
            continue
        stats["supplementary" if r.is_supplementary else "primary"] += 1
        if r.mapping_quality < MIN_MAPQ:
            continue
        stats["mapq20"] += 1
        cig = r.cigartuples
        if cig[0][0] in (4, 5) and cig[0][1] >= MIN_CLIP:
            counts[(r.reference_name, r.reference_start // BIN, "L")] += 1
        if cig[-1][0] in (4, 5) and cig[-1][1] >= MIN_CLIP:
            counts[(r.reference_name, (r.reference_end - 1) // BIN, "R")] += 1
with gzip.open(sys.argv[2], "wt") as fh:
    for (c, b, side), n in sorted(counts.items()):
        fh.write(f"{c}\t{b}\t{side}\t{n}\n")
stats["clipped_ends"] = sum(counts.values())
stats["clip_bins"] = len(counts)
print(json.dumps(stats))
