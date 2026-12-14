#!/usr/bin/env python3
"""Prototype: one-copy organelle circle ("master circle") from an assembly graph.

Standalone prototype for dev/docs/organelle-master-circle.md, not part of the
dnadis package.  Given an overlap or de Bruijn graph in GFA 1 (hifiasm
p_utg/r_utg, or any GFA whose L lines carry an ``<n>M`` overlap), a PAF of
the graph's segments against the organelle references, and the target
organelle's reference name, it

1. picks the target's subgraph: seed segments with most of their length
   aligned to the target (and more to it than to any other organelle),
   the seed component(s) holding most of the reference, plus non-seed
   segments enclosed by the subgraph (every link leads back into it);
2. finds dead-end tips and tests whether their sequence is already in the
   rest of the subgraph (redundant tips are dropped from the required set,
   tips with sequence of their own are reported: no closed walk can hold
   them);
3. finds the shortest closed walk that visits every required segment at
   least once (a generalized travelling-salesman problem over oriented
   segments with shortest-path distances, solved exactly by Held-Karp DP;
   repeats are traversed as often as the topology needs), and every other
   closed walk within ``--tolerance`` of that length;
4. spells each walk (each step contributes its segment minus the overlap
   with the next one), aligns it to the reference, ranks walks by length,
   then by collinearity with the reference (fewest alignment blocks), then
   by the fraction of reference bases on the reference strand, and writes
   them rotated and oriented to the reference.

Usage:
  master_circle.py --gfa G.gfa.gz --paf segs_vs_refs.paf --target NC_008360.1 \\
      --ref chrM.fa --minimap2 minimap2 -o out_prefix
"""
from __future__ import annotations

import argparse
import gzip
import heapq
import itertools
import os
import subprocess
import sys
import tempfile
from collections import defaultdict
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence, Set, Tuple

Node = Tuple[str, str]  # (segment, '+'/'-')
FLIP = {"+": "-", "-": "+"}
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def rc(s: str) -> str:
    return s.translate(COMP)[::-1]


def opener(path: str):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


# ---------------------------------------------------------------- graph ----

@dataclass
class Graph:
    length: Dict[str, int] = field(default_factory=dict)
    depth: Dict[str, Optional[int]] = field(default_factory=dict)
    seq: Dict[str, str] = field(default_factory=dict)
    # out[(u, ou)] = {(v, ov): overlap}
    out: Dict[Node, Dict[Node, int]] = field(default_factory=lambda: defaultdict(dict))

    def add_link(self, u: Node, v: Node, ovl: int) -> None:
        self.out[u][v] = ovl
        self.out[(v[0], FLIP[v[1]])][(u[0], FLIP[u[1]])] = ovl

    def neighbors(self, seg: str) -> Set[str]:
        return {v for o in "+-" for v, _ in self.out.get((seg, o), {})}


def read_gfa(path: str, keep_seq: Optional[Set[str]] = None) -> Graph:
    """Topology of every segment; sequence only for *keep_seq* (None: none)."""
    g = Graph()
    with opener(path) as fh:
        for line in fh:
            if line.startswith("S\t"):
                f = line.rstrip("\n").split("\t")
                tags = dict(t.split(":", 2)[::2] for t in f[3:] if t.count(":") >= 2)
                ln = int(tags["LN"]) if "LN" in tags else len(f[2])
                g.length[f[1]] = ln
                g.depth[f[1]] = int(tags["rd"]) if "rd" in tags else None
                if keep_seq is not None and f[1] in keep_seq and f[2] != "*":
                    g.seq[f[1]] = f[2]
            elif line.startswith("L\t"):
                f = line.rstrip("\n").split("\t")
                cig = f[5]
                ovl = 0 if cig == "*" else int(cig.rstrip("M"))
                g.add_link((f[1], f[2]), (f[3], f[4]), ovl)
    return g


# ------------------------------------------------------- subgraph choice ----

def union_len(iv: List[Tuple[int, int]]) -> int:
    tot, end = 0, -1
    for a, b in sorted(iv):
        a = max(a, end)
        if b > a:
            tot += b - a
            end = b
        end = max(end, b)
    return tot


def read_paf(path: str):
    with open(path) as fh:
        for line in fh:
            f = line.split("\t")
            yield f[0], int(f[1]), int(f[2]), int(f[3]), f[4], f[5], int(f[6]), int(f[7]), int(f[8])


def organelle_subgraph(g: Graph, paf: str, target: str, min_frac: float = 0.5,
                       min_bp: int = 5000, min_comp_ref_bp: int = 10000):
    q_iv: Dict[str, Dict[str, list]] = defaultdict(lambda: defaultdict(list))
    r_iv: Dict[str, list] = defaultdict(list)
    for q, ql, qs, qe, strand, t, tl, ts, te in read_paf(paf):
        q_iv[q][t].append((qs, qe))
        if t == target:
            r_iv[q].append((ts, te))
    seeds = set()
    for q, by_t in q_iv.items():
        cov = {t: union_len(iv) for t, iv in by_t.items()}
        tb = cov.get(target, 0)
        if tb >= min_bp and tb >= min_frac * g.length[q] and tb >= max(cov.values()):
            seeds.add(q)
    # Components of the seed-induced graph
    comps, seen = [], set()
    for s in sorted(seeds):
        if s in seen:
            continue
        comp, stack = set(), [s]
        while stack:
            x = stack.pop()
            if x in comp:
                continue
            comp.add(x)
            stack.extend(n for n in g.neighbors(x) if n in seeds and n not in comp)
        seen |= comp
        comps.append(comp)

    def ref_bp(c):
        return union_len([iv for s in c for iv in r_iv[s]])

    comps.sort(key=lambda c: -ref_bp(c))
    # Every seed component holding >= min_comp_ref_bp of the reference: an
    # assembler can leave the organelle in pieces that the contigs join
    main = set(comps[0]).union(*(c for c in comps[1:] if ref_bp(c) >= min_comp_ref_bp))
    # Enclosed non-seed segments: every link of the segment, on both ends,
    # leads into the subgraph (unaligned sequence missing from the reference)
    changed = True
    while changed:
        changed = False
        for s in {n for m in main for n in g.neighbors(m)} - main:
            # segment names linked from each end (dict keys are (name, orient))
            ends = [{v[0] for v in g.out.get((s, o), {})} for o in "+-"]
            if all(e and e <= main | {s} for e in ends):
                main.add(s)
                changed = True
    return main, comps, ref_bp


# ----------------------------------------------------------------- tips ----

def tips(g: Graph, sub: Set[str]) -> Dict[str, List[str]]:
    """Segments with an end (as the orientation leaving it) linking nowhere in *sub*."""
    out = {}
    for s in sub:
        dead = [o for o in "+-" if not any(v[0] in sub for v in g.out.get((s, o), {}))]
        if dead:
            out[s] = dead
    return out


def minimap2(mm2: str, target: Dict[str, str], query: Dict[str, str], preset: str,
             extra: Sequence[str] = ()) -> List[List[str]]:
    with tempfile.TemporaryDirectory() as d:
        tf, qf = os.path.join(d, "t.fa"), os.path.join(d, "q.fa")
        for fn, seqs in ((tf, target), (qf, query)):
            with open(fn, "w") as fh:
                for k, v in seqs.items():
                    fh.write(f">{k}\n{v}\n")
        res = subprocess.run([mm2, "-c", "-x", preset, "-t", "8", *extra, tf, qf],
                             check=True, capture_output=True, text=True)
    return [l.split("\t") for l in res.stdout.splitlines()]


def private_sequence(g: Graph, seg: str, others: Set[str], mm2: str) -> List[Tuple[int, int]]:
    """Intervals of *seg* not found (asm5) in any segment of *others*."""
    hits = minimap2(mm2, {o: g.seq[o] for o in others}, {seg: g.seq[seg]}, "asm5",
                    ["-N", "50"])
    iv = sorted((int(h[2]), int(h[3])) for h in hits)
    gaps, pos = [], 0
    for a, b in iv:
        if a > pos:
            gaps.append((pos, a))
        pos = max(pos, b)
    if pos < g.length[seg]:
        gaps.append((pos, g.length[seg]))
    return gaps


def oriented(g: Graph, n: Node) -> str:
    return g.seq[n[0]] if n[1] == "+" else rc(g.seq[n[0]])


def repair_tips(g: Graph, sub: Set[str], dead: Dict[str, List[str]], mm2: str,
                min_ovl: int = 5000, end_slack: int = 500, min_ident: float = 0.995):
    """Suffix-prefix links the assembler dropped at dead ends.

    For each dead end (oriented segment u with no link out), its last
    ``max overlap`` bp are aligned to the first bp of every oriented segment
    in *sub*.  A hit that reaches u's end and starts at the other segment's
    start (each within *end_slack*), spans >= *min_ovl* and has identity >=
    *min_ident* is an exact-overlap link the graph lacks (hifiasm removes
    overlaps that are shorter than a competing one out of the same end, so
    a segment that ends inside a repeat loses its link).  Returns the added
    links [(u, v, overlap)]."""
    longest = max((ov for d in g.out.values() for ov in d.values()), default=0)
    win = max(longest, min_ovl) * 2
    prefixes = {}
    for s in sub:
        for o in "+-":
            prefixes[f"{s}{o}"] = oriented(g, (s, o))[:win]
    added = []
    for s, ends in dead.items():
        for o in ends:
            u = (s, o)
            useq = oriented(g, u)
            q = useq[-win:]
            off = len(useq) - len(q)
            hits = minimap2(mm2, prefixes, {f"{s}{o}": q}, "asm5",
                            ["-N", "100", "-p", "0.05"])
            for h in hits:
                qe, ts, te, strand = int(h[3]), int(h[7]), int(h[8]), h[4]
                if strand != "+":
                    continue
                v = (h[5][:-1], h[5][-1])
                if v[0] == s and v[1] == o:
                    continue
                ident = int(h[9]) / max(1, int(h[10]))
                ovl = te
                if (len(q) - qe <= end_slack and ts <= end_slack and ovl >= min_ovl
                        and ident >= min_ident):
                    # overlap measured on v's prefix, ending where u ends
                    ovl = te + (len(q) - qe)
                    if v not in g.out[u]:
                        g.add_link(u, v, ovl)
                        added.append((u, v, ovl, ident))
    return added


# ----------------------------------------------------------------- walk ----

def contrib(g: Graph, u: Node, v: Node) -> int:
    return g.length[u[0]] - g.out[u][v]


def shortest_paths(g: Graph, sub: Set[str], src: Node):
    """Dijkstra over oriented segments of *sub*; cost of a step u->v is u's
    contribution (its length minus the overlap).  Returns (dist, pred)."""
    dist = {src: 0}
    pred: Dict[Node, List[Node]] = {}
    pq = [(0, src)]
    first = True
    while pq:
        d, u = heapq.heappop(pq)
        if d > dist.get(u, float("inf")) or (u == src and not first):
            continue
        first = False
        for v, _ in g.out.get(u, {}).items():
            if v[0] not in sub:
                continue
            nd = d + contrib(g, u, v)
            if v == src:  # closing back to the source: keep as a cycle cost
                if nd < dist.get(("__cycle__", src[1]), float("inf")):
                    dist[("__cycle__", src[1])] = nd
                    pred[("__cycle__", src[1])] = [u]
                continue
            if nd < dist.get(v, float("inf")):
                dist[v] = nd
                pred[v] = [u]
                heapq.heappush(pq, (nd, v))
            elif nd == dist.get(v):
                pred[v].append(u)
    return dist, pred


def expand(pred, src: Node, dst: Node) -> List[List[Node]]:
    """All equal-cost shortest node paths src..dst (dst excluded)."""
    if dst == src:
        return [[]]
    out = []
    for p in pred.get(dst, []):
        for path in expand(pred, src, p):
            out.append(path + [p])
    return out


def closed_walks(g: Graph, sub: Set[str], required: Set[str], tolerance: float,
                 max_walks: int = 50):
    """Closed walks visiting every required segment, shortest first, up to
    (1 + tolerance) x the shortest length.  Exact over visiting orders
    (branch and bound, fine for the tens of segments of an organelle)."""
    req = sorted(required)
    nodes = [(s, o) for s in req for o in "+-"]
    sp = {n: shortest_paths(g, sub, n) for n in nodes}

    def d(a, b):
        if a == b:
            return sp[a][0].get(("__cycle__", a[1]), float("inf"))
        return sp[a][0].get(b, float("inf"))

    start = (req[0], "+")  # a walk and its reverse complement are the same circle
    rest = req[1:]
    # Held-Karp for the optimum, then branch and bound for the near-optimal set
    idx = {s: i for i, s in enumerate(rest)}
    dp: Dict[Tuple[int, Node], float] = {(0, start): 0}
    for mask in range(1 << len(rest)):
        for o in [start] + [(s, x) for s in rest for x in "+-"]:
            cur = dp.get((mask, o))
            if cur is None:
                continue
            for s in rest:
                b = 1 << idx[s]
                if mask & b:
                    continue
                for x in "+-":
                    nd = cur + d(o, (s, x))
                    key = (mask | b, (s, x))
                    if nd < dp.get(key, float("inf")):
                        dp[key] = nd
    full = (1 << len(rest)) - 1
    opt = min((dp.get((full, (s, x)), float("inf")) + d((s, x), start)
               for s in rest for x in "+-"), default=d(start, start))
    if opt == float("inf"):
        return opt, []
    bound = opt * (1 + tolerance)
    found = []

    def dfs(order, cost, left):
        if cost > bound:
            return
        if not left:
            tot = cost + d(order[-1], start) if len(order) > 1 else d(start, start)
            if tot <= bound:
                found.append((tot, list(order)))
            return
        for s in sorted(left):
            for x in "+-":
                c = d(order[-1], (s, x))
                if c < float("inf"):
                    order.append((s, x))
                    dfs(order, cost + c, left - {s})
                    order.pop()

    dfs([start], 0, frozenset(rest))
    # Spell each visiting order as segment walks (all equal-cost expansions)
    walks = {}
    for tot, order in sorted(found):
        legs = []
        for a, b in zip(order, order[1:] + [order[0]]):
            src_paths = expand(sp[a][1], a, b if a != b else ("__cycle__", a[1]))
            legs.append([([a] + p[1:]) if p and p[0] == a else [a] + p for p in src_paths])
        for combo in itertools.product(*legs):
            walk = [n for leg in combo for n in leg]
            key = canonical(walk)
            if key not in walks:
                walks[key] = (walk_length(g, walk), walk)
        if len(walks) >= max_walks:
            break
    return opt, sorted(walks.values(), key=lambda x: x[0])


def canonical(walk: List[Node]) -> Tuple[Node, ...]:
    """Rotation- and strand-independent key of a circular walk."""
    rev = [(s, FLIP[o]) for s, o in reversed(walk)]
    cands = []
    for w in (walk, rev):
        for i in range(len(w)):
            cands.append(tuple(w[i:] + w[:i]))
    return min(cands)


def walk_length(g: Graph, walk: List[Node]) -> int:
    return sum(contrib(g, a, b) for a, b in zip(walk, walk[1:] + walk[:1]))


def spell(g: Graph, walk: List[Node]) -> str:
    parts = []
    for a, b in zip(walk, walk[1:] + walk[:1]):
        s = g.seq[a[0]] if a[1] == "+" else rc(g.seq[a[0]])
        parts.append(s[:contrib(g, a, b)])
    return "".join(parts)


# ------------------------------------------------------ reference check ----

def ref_report(mm2: str, ref: Dict[str, str], seq: str):
    hits = minimap2(mm2, ref, {"walk": seq}, "asm10", ["--secondary=no"])
    hits = [h for h in hits if int(h[10]) >= 1000]
    hits.sort(key=lambda h: int(h[2]))
    plus = sum(int(h[9]) for h in hits if h[4] == "+")
    minus = sum(int(h[9]) for h in hits if h[4] == "-")
    rlen = int(hits[0][6]) if hits else 1
    rcov = union_len([(int(h[7]), int(h[8])) for h in hits]) / rlen
    qcov = union_len([(int(h[2]), int(h[3])) for h in hits]) / len(seq)
    # Collinear blocks: consecutive hits (along the walk) on the same strand
    # whose reference starts keep moving the same way (allowing the wrap)
    blocks = 0
    prev = None
    for h in hits:
        if prev is None or h[4] != prev[4] or not _continues(prev, h, rlen):
            blocks += 1
        prev = h
    return dict(hits=hits, ref_cov=rcov, query_cov=qcov, blocks=blocks,
                plus_frac=plus / max(1, plus + minus))


def _continues(a, b, rlen, slack=20000):
    if a[4] == "+":
        gap = (int(b[7]) - int(a[8])) % rlen
    else:
        gap = (int(a[7]) - int(b[8])) % rlen
    return gap <= slack or gap >= rlen - slack


def orient_rotate(seq: str, rep) -> Tuple[str, str]:
    """Reverse-complement to the reference strand and rotate so the walk
    starts where the reference starts (the hit nearest reference 0)."""
    note = ""
    if rep["plus_frac"] < 0.5:
        seq = rc(seq)
        note = "rc;"
        L = len(seq)
        hits = [[*h[:2], str(L - int(h[3])), str(L - int(h[2])),
                 "+" if h[4] == "-" else "-", *h[5:]] for h in rep["hits"]]
    else:
        hits = rep["hits"]
    plus = [h for h in hits if h[4] == "+"]
    if not plus:
        return seq, note
    h = min(plus, key=lambda h: int(h[7]))
    cut = (int(h[2]) - int(h[7])) % len(seq)
    return seq[cut:] + seq[:cut], note + f"rotated {cut}"


# ----------------------------------------------------------------- main ----

def read_fasta(path: str) -> Dict[str, str]:
    out, name, buf = {}, None, []
    with opener(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name:
                    out[name] = "".join(buf)
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    if name:
        out[name] = "".join(buf)
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--gfa", required=True)
    ap.add_argument("--paf", required=True, help="segments vs organelle references")
    ap.add_argument("--target", required=True, help="target organelle reference name in the PAF")
    ap.add_argument("--ref", required=True, help="target organelle reference FASTA")
    ap.add_argument("--contig", help="input-assembly contig(s) to check against (FASTA)")
    ap.add_argument("--minimap2", default="minimap2")
    ap.add_argument("--tolerance", type=float, default=0.02)
    ap.add_argument("-o", "--out", required=True)
    a = ap.parse_args(argv)

    log = open(a.out + ".log", "w")

    def say(msg=""):
        print(msg)
        log.write(msg + "\n")

    topo = read_gfa(a.gfa)
    sub, comps, ref_bp = organelle_subgraph(topo, a.paf, a.target)
    g = read_gfa(a.gfa, keep_seq=sub)
    say(f"seed components (segments: reference bp): " +
        "; ".join(f"{','.join(sorted(c))}: {ref_bp(c):,}" for c in comps))
    say(f"subgraph: {len(sub)} segments, {sum(g.length[s] for s in sub):,} bp of segment sequence")
    for s in sorted(sub):
        links = [f"{o}->{v[0]}{v[1]}({ov:,})" for o in "+-"
                 for v, ov in g.out.get((s, o), {}).items() if v[0] in sub]
        say(f"  {s} {g.length[s]:,} bp rd={g.depth[s]}  " + " ".join(links))
    required = set(sub)
    t = tips(g, sub)
    if t:
        for u, v, ovl, ident in repair_tips(g, sub, t, a.minimap2):
            say(f"repaired dead end: {u[0]}{u[1]} -> {v[0]}{v[1]} overlap {ovl:,} bp "
                f"(identity {ident:.4f}), missing from the GFA")
        t = tips(g, sub)
    for s, dead in sorted(t.items()):
        priv = private_sequence(g, s, sub - {s}, a.minimap2)
        pbp = sum(b - a_ for a_, b in priv)
        verdict = "redundant (all of it is elsewhere in the subgraph)" if pbp < 1000 else \
            "HAS PRIVATE SEQUENCE: no closed walk can hold it"
        say(f"tip {s}: dead end leaving {','.join(s + o for o in dead)}; "
            f"{pbp:,} bp not found in other segments {priv[:5]} -> {verdict}")
        if pbp < 1000:
            required.discard(s)
    walk_sub = sub - (set(t) - required)
    opt, walks = closed_walks(g, walk_sub, required, a.tolerance)
    if not walks:
        say("no closed walk visits every required segment")
        return 1
    ref = read_fasta(a.ref)
    contig = read_fasta(a.contig) if a.contig else {}
    say(f"\nshortest covering closed walk: {opt:,} bp; {len(walks)} walk(s) within "
        f"{a.tolerance:.0%}")
    ranked = []
    for length, walk in walks:
        seq = spell(g, walk)
        rep = ref_report(a.minimap2, ref, seq)
        ranked.append((length, rep["blocks"], -rep["plus_frac"], walk, seq, rep))
    ranked.sort(key=lambda x: x[:3])
    with open(a.out + ".walks.fa", "w") as fa, open(a.out + ".walks.tsv", "w") as tsv:
        tsv.write("rank\tlength\tref_cov\twalk_aligned\tref_blocks\tvisits\twalk\n")
        for i, (length, blocks, _, walk, seq, rep) in enumerate(ranked, 1):
            visits = defaultdict(int)
            for s, _ in walk:
                visits[s] += 1
            vs = ",".join(f"{s}x{n}" for s, n in sorted(visits.items()) if n > 1) or "-"
            wtxt = ",".join(s + o for s, o in walk)
            out_seq, note = orient_rotate(seq, rep)
            fa.write(f">walk{i} len={len(out_seq)} {note} {wtxt}\n")
            for j in range(0, len(out_seq), 80):
                fa.write(out_seq[j:j + 80] + "\n")
            tsv.write(f"{i}\t{length}\t{rep['ref_cov']:.4f}\t{rep['query_cov']:.4f}\t"
                      f"{blocks}\t{vs}\t{wtxt}\n")
            say(f"walk{i}: {length:,} bp, ref cov {rep['ref_cov']:.4f}, walk aligned "
                f"{rep['query_cov']:.4f}, {blocks} collinear blocks vs reference, "
                f"repeats visited twice+: {vs}\n  {wtxt}")
            if contig:
                for cn, cs in contig.items():
                    hits = minimap2(a.minimap2, {"walk": out_seq + out_seq[:200000]},
                                    {cn: cs}, "asm5", ["-N", "50"])
                    cov = union_len([(int(h[2]), int(h[3])) for h in hits])
                    say(f"  input contig {cn} ({len(cs):,} bp): {cov:,} bp "
                        f"({cov / len(cs):.4f}) found in walk{i}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
