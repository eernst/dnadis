#!/usr/bin/env python3
"""Read-supported master circle (prototype driver for dbg_circle.py).

Two passes:

  1. ``--write-nodes NODES.fa``: build and homogenize the de Bruijn graph of
     the inputs and write its node sequences.  Map reads to them, e.g.
     ``minimap2 -x map-ont -c --secondary=no NODES.fa reads.fq.gz > reads.paf``
     (add the plastome as a decoy target).
  2. ``--reads-paf reads.paf``: rebuild the same graph, take node depth from
     the reads (alignments >= --min-ident), remove long unsupported nodes,
     make low-depth nodes optional, cap visits by copy number, and write the
     shortest circle plus read-spanned junction counts.

Example (dev/docs/organelle-master-circle.md):
  supported_circle.py --fasta chrM_contig.unpolished.fa mito_utg.fa --ref chrM.fa \\
      --reads-paf reads_vs_nodes.paf --minimap2 minimap2 -o circle_unpol
"""
from __future__ import annotations

import argparse
import statistics
import sys
from collections import Counter, defaultdict

sys.path.insert(0, __file__.rsplit("/", 1)[0])
import dbg_circle as d  # noqa: E402
from master_circle import read_gfa, organelle_subgraph, minimap2, orient_rotate, rc, read_fasta, ref_report, union_len  # noqa: E402


def node_depth(paf, lengths, min_ident):
    """Read depth per node from a PAF of reads against the pass-1 nodes.
    Exits when a node's length in the PAF differs from the rebuilt graph
    (different inputs, -k or --max-div between the passes): node names are
    reused, so depths would be assigned to the wrong sequence."""
    bases = defaultdict(int)
    blocks = defaultdict(list)
    mismatch = {}
    for line in open(paf):
        f = line.split("\t")
        if f[5] not in lengths:
            continue  # decoys (plastome)
        if int(f[6]) != lengths[f[5]]:
            mismatch[f[5]] = (int(f[6]), lengths[f[5]])
            continue
        alen = int(f[10])
        nm = next(int(x[5:]) for x in f[12:] if x.startswith("NM:i:"))
        if 1 - nm / alen < min_ident:
            continue
        bases[f[5]] += int(f[8]) - int(f[7])
        blocks[f[0]].append((int(f[2]), int(f[3]), f[5], f[4], int(f[7]), int(f[8])))
    if mismatch:
        sys.exit("node lengths in " + paf + " differ from the rebuilt graph (rerun pass 1 with "
                 "the same inputs and options): " + ", ".join(
                     f"{s} {p:,} vs {q:,} bp" for s, (p, q) in sorted(mismatch.items())[:10]))
    if not bases:
        sys.exit(f"no read alignments to the graph nodes in {paf}")
    return {s: bases[s] / lengths[s] for s in lengths}, blocks


def junctions(blocks, lengths, slack=3000):
    """Read-spanned node junctions (consecutive split alignments reaching the
    node ends), counted per bidirected edge."""
    out = Counter()
    for bl in blocks.values():
        bl.sort()
        for a, b in zip(bl, bl[1:]):
            if b[0] - a[1] > slack:
                continue
            a_left = lengths[a[2]] - a[5] if a[3] == "+" else a[4]
            b_left = b[4] if b[3] == "+" else lengths[b[2]] - b[5]
            if a_left <= slack and b_left <= slack:
                out[d.edge_key((a[2], a[3]), (b[2], b[3]))] += 1
    return out


def connected_within(g, u, v, max_bp):
    """A graph path u -> ... -> v whose intermediate nodes add at most
    *max_bp* (short nodes a read's split alignments can skip)."""
    best = {u: 0}
    stack = [u]
    while stack:
        x = stack.pop()
        for y in g.out.get(x, {}):
            if y == v:
                return True
            add = best[x] + g.length[y[0]]  # upper bound on what the node adds
            if add <= max_bp and add < best.get(y, max_bp + 1):
                best[y] = add
                stack.append(y)
    return False


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--fasta", nargs="*", default=[], help="input sequences (graph input)")
    ap.add_argument("--circular", nargs="*", default=[], help="names of circular --fasta inputs")
    ap.add_argument("--check-fasta", nargs="*", default=[],
                    help="sequences only checked for containment in the circle")
    ap.add_argument("--gfa", help="add the chrM subgraph segments of this GFA")
    ap.add_argument("--gfa-paf", help="GFA segments vs organelle references")
    ap.add_argument("--target", help="chrM reference name in --gfa-paf")
    ap.add_argument("--ref", required=True)
    ap.add_argument("-k", type=int, default=1001)
    ap.add_argument("--max-div", type=float, default=0.01)
    ap.add_argument("--write-nodes")
    ap.add_argument("--reads-paf")
    ap.add_argument("--min-ident", type=float, default=0.95)
    ap.add_argument("--remove-below", type=float, default=0.15,
                    help="remove nodes >= --remove-min-len below this x median depth")
    ap.add_argument("--remove-min-len", type=int, default=5000)
    ap.add_argument("--optional-below", type=float, default=0.5)
    ap.add_argument("--minimap2", default="minimap2")
    ap.add_argument("-o", "--out", default="circle")
    a = ap.parse_args(argv)

    if not a.fasta and not a.gfa:
        ap.error("give --fasta and/or --gfa")
    seqs = {}
    for f in a.fasta:
        seqs.update(read_fasta(f))
    inputs = dict(seqs)
    if a.gfa:
        topo = read_gfa(a.gfa)
        sub, comps, ref_bp = organelle_subgraph(topo, a.gfa_paf, a.target)
        gg = read_gfa(a.gfa, keep_seq=sub)
        print("GFA chrM subgraph: " + ", ".join(f"{x} ({gg.length[x]:,} bp)" for x in sorted(sub)))
        print("  seed components: " + "; ".join(f"{len(c)} segs, {ref_bp(c):,} ref bp" for c in comps))
        seqs.update({x: gg.seq[x] for x in sorted(sub)})
        inputs.update({x: gg.seq[x] for x in sorted(sub)})
    seqs, g, edits = d.homogenize(seqs, set(a.circular), a.k, a.minimap2, a.max_div, print)
    segs_all = sorted(g.length, key=lambda s: int(s[1:]))
    print(f"graph: {len(segs_all)} nodes after {len(edits)} homogenizing edits")
    if a.write_nodes:
        with open(a.write_nodes, "w") as fh:
            for s in segs_all:
                fh.write(f">{s}\n{g.seq[s]}\n")
        print(f"wrote {a.write_nodes}; map reads to it and rerun with --reads-paf")
        return 0

    depth, blocks = node_depth(a.reads_paf, g.length, a.min_ident)
    med = statistics.median(depth.values())
    near = [v for s, v in depth.items() if g.length[s] >= 10000 and 0.5 * med <= v <= 1.5 * med]
    if near:
        unit = statistics.median(near)
    else:
        unit = med
        print(f"[warn] no node >= 10 kb within 0.5-1.5x the median depth; "
              f"single-copy depth taken as the median node depth ({med:.1f}x)")
    if unit <= 0:
        sys.exit("median node depth is 0: no single-copy depth to set copy-number caps")
    removed = {s for s, v in depth.items()
               if v < a.remove_below * med and g.length[s] >= a.remove_min_len}
    optional = {s for s, v in depth.items() if v < a.optional_below * med} - removed
    segs = [s for s in segs_all if s not in removed]
    req = [s for s in segs if s not in optional]
    caps = {s: max(1, round(depth[s] / unit)) for s in segs}
    sol = d.min_circulation(g, segs, required=req, caps=caps)
    if sol is None:
        print("no circle")
        return 1
    multi, length, over = sol
    ends = Counter()
    for (u, v), c in multi.items():
        ends[u[0]] += c
        ends[v[0]] += c
    visits = {s: n // 2 for s, n in ends.items()}

    ref = read_fasta(a.ref)
    ref_len = len(next(iter(ref.values())))
    used = [s for s in segs if visits.get(s)]
    refpos = d.node_refpos(g, used, a.minimap2, ref)
    start = min(((s, o) for s in used for o in "+-" if (s, o) in refpos),
                key=lambda n: (refpos[n], n))
    walk = d.euler_walk(g, multi, start, refpos, ref_len)
    n_conf = d.count_circuits(dict(Counter(zip(walk, walk[1:] + walk[:1]))))
    seq = "".join((g.seq[s] if o == "+" else rc(g.seq[s]))[:g.length[s] - g.out[(s, o)][n]]
                  for (s, o), n in zip(walk, walk[1:] + walk[:1]))
    rep = ref_report(a.minimap2, ref, seq)
    out, note = orient_rotate(seq, rep)

    def status(s):
        if s in removed:
            return "removed_unsupported"
        if s in optional:
            return "optional_used" if visits.get(s) else "optional_left_out"
        return "required"

    jc = junctions(blocks, g.length)
    with open(a.out + ".nodes.tsv", "w") as fh:
        fh.write("node\tlength\tinput_copies\tread_depth\tcap\tvisits\tstatus\n")
        for s in segs_all:
            fh.write(f"{s}\t{g.length[s]}\t{g.depth[s]}\t{depth[s]:.1f}\t{caps.get(s, '')}\t"
                     f"{visits.get(s, 0)}\t{status(s)}\n")
    with open(a.out + ".junctions.tsv", "w") as fh:
        fh.write("from\tto\tin_graph\tspanning_reads\tcircle_uses\n")
        keys = set(jc) | {d.edge_key(u, v) for u in g.out for v in g.out[u]}
        for k in sorted(keys, key=lambda k: (-jc.get(k, 0), k)):
            in_graph = k[1] in g.out.get(k[0], {})
            fh.write(f"{k[0][0]}{k[0][1]}\t{k[1][0]}{k[1][1]}\t{in_graph}\t{jc.get(k, 0)}\t"
                     f"{multi.get(k, 0)}\n")
    with open(a.out + ".circle.fa", "w") as fh:
        fh.write(f">chrM_master_circle len={len(out)} configurations={n_conf}\n")
        for i in range(0, len(out), 80):
            fh.write(out[i:i + 80] + "\n")

    print(f"single-copy depth {unit:.0f}x (median node {med:.0f}x)")
    print(f"removed: {sorted(removed, key=lambda s: int(s[1:]))} "
          f"({sum(g.length[s] - (a.k - 1) for s in removed):,} bp)")
    print(f"optional left out: {sorted((s for s in optional if not visits.get(s)), key=lambda s: int(s[1:]))}")
    print(f"circle: {len(out):,} bp, {n_conf} configuration(s); ref cov {rep['ref_cov']:.4f}, "
          f"{rep['blocks']} collinear blocks; " +
          "repeats " + (", ".join(f"{s}x{n}" for s, n in visits.items() if n > 1) or "none") +
          "; over copy-number cap " + (", ".join(f"{s}+{n}" for s, n in over.items()) or "none"))
    novel = [(k, c) for k, c in jc.items()
             if c >= 2 and not connected_within(g, k[0], k[1], 10000)]
    print(f"read-spanned junctions with no graph path of <= 10 kb between the node ends "
          f"(>= 2 reads): " + (", ".join(f"{u[0]}{u[1]}->{v[0]}{v[1]} ({c})" for (u, v), c in novel)
                               or "none"))
    print("walk: " + ",".join(s + o for s, o in walk))
    for f in a.check_fasta:
        inputs.update(read_fasta(f))
    for cn, cs in inputs.items():
        if True:
            h = minimap2(a.minimap2, {"c": out + out[:200000]}, {cn: cs}, "asm5", ["-N", "50", "-p", "0.1"])
            cov = union_len([(int(x[2]), int(x[3])) for x in h])
            print(f"  {cn}: {cov / len(cs):.4f} of {len(cs):,} bp in the circle")
    return 0


if __name__ == "__main__":
    sys.exit(main())
