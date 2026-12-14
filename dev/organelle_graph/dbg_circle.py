#!/usr/bin/env python3
"""Prototype: one-copy organelle circle from a repeat-collapsed de Bruijn graph.

Second prototype for dev/docs/organelle-master-circle.md (needs scipy for
the integer program; not part of the dnadis package).

The input is the sequence that already holds the organelle: the organelle
contig(s) of the (polished) assembly, optionally plus segments of an
assembly graph.  Steps:

1. Build a compacted de Bruijn graph (odd k, default 1001) of the input
   sequences.  Every repeat of >= k bp collapses into one node, whatever
   the input was (a walk that passes a repeat twice, a string-graph
   unitig that holds a repeat copy, or two contigs sharing it), and a
   linear contig that ends inside a repeat is joined to the other copy's
   continuation by the shared k-mers: the dead ends hifiasm leaves inside
   repeats disappear.
2. Choose how often each node is traversed: a minimum-length circulation
   in which every node is visited at least once (integer program over
   edge multiplicities; flow conservation per oriented node; connectivity
   by lazily added cuts).  Its total length is the shortest closed walk
   holding every k-mer of the input, i.e. every base of unique sequence
   once and each repeat as often as the topology needs.
3. Spell one Eulerian circuit of that multigraph, choosing at each repeat
   exit the branch that continues along the reference (Fleury's rule keeps
   the circuit whole); count the circuits with the same multiplicities
   (BEST theorem): the alternative configurations.
4. Write it oriented and rotated to the reference and report reference
   coverage, collinear blocks and the fraction of the input found in it.
"""
from __future__ import annotations

import argparse
import hashlib
import heapq
import math
import sys
from collections import Counter, defaultdict
from fractions import Fraction
from typing import AbstractSet, Dict, List, Set, Tuple

import numpy as np
from scipy.optimize import LinearConstraint, milp, Bounds

sys.path.insert(0, __file__.rsplit("/", 1)[0])
from master_circle import (FLIP, Graph, Node, minimap2, orient_rotate, read_fasta,  # noqa: E402
                           rc, ref_report, union_len, read_gfa, organelle_subgraph)


# ------------------------------------------------------------------ dBG ----

def _khash(kmer: str) -> int:
    # Deterministic across processes (Python's str hash is salted per process),
    # so node names written in one run match the graph rebuilt in the next
    return int.from_bytes(hashlib.blake2b(kmer.encode(), digest_size=8).digest(), "little")


def build_dbg(seqs: Dict[str, str], circular: Set[str], k: int):
    """Compacted de Bruijn graph; returns (Graph with overlaps k-1, k-mer
    counts per unitig: mean occurrences in the input)."""
    assert k % 2 == 1
    ext = {n: (s + s[:k - 1]) if n in circular else s for n, s in seqs.items()}
    rep: Dict[int, Tuple[str, int, bool]] = {}
    count: Counter = Counter()
    succ: Dict[Tuple[int, str], Set[Tuple[int, str]]] = defaultdict(set)
    for name, s in ext.items():
        s = s.upper()
        ext[name] = s
        L = len(s)
        r = rc(s)
        prev = first_node = None
        for i in range(L - k + 1):
            hf = _khash(s[i:i + k])
            hb = _khash(r[L - i - k:L - i])
            node = (hf, "+") if hf < hb else (hb, "-")
            if node[0] not in rep:
                rep[node[0]] = (name, i, node[1] == "+")
            count[node[0]] += 1
            if prev is not None:
                succ[prev].add(node)
                succ[(node[0], FLIP[node[1]])].add((prev[0], FLIP[prev[1]]))
            else:
                first_node = node
            prev = node
        if name in circular and first_node is not None:
            # close the circle: the k-mer at the wrap (last base + first k-1)
            # is followed by the first k-mer; appending only k-1 bases yields
            # every k-mer but not this edge
            succ[prev].add(first_node)
            succ[(first_node[0], FLIP[first_node[1]])].add((prev[0], FLIP[prev[1]]))

    def flip(n):
        return (n[0], FLIP[n[1]])

    def outs(n):
        return succ.get(n, ())

    def ins(n):
        return [flip(x) for x in succ.get(flip(n), ())]

    def kmer(n):
        name, i, fwd = rep[n[0]]
        canon = ext[name][i:i + k] if fwd else rc(ext[name][i:i + k])
        return canon if n[1] == "+" else rc(canon)

    def mergeable(u, v):
        return len(outs(u)) == 1 and len(ins(v)) == 1 and u[0] != v[0]

    seen: Set[int] = set()
    unitigs: List[List[Tuple[int, str]]] = []

    def extend(start):
        path = [start]
        seen.add(start[0])
        cur = start
        while True:
            o = list(outs(cur))
            if len(o) != 1 or not mergeable(cur, o[0]) or o[0][0] in seen:
                break
            cur = o[0]
            seen.add(cur[0])
            path.append(cur)
        return path

    for key in rep:
        for n in ((key, "+"), (key, "-")):
            if key in seen:
                break
            i = ins(n)
            if len(i) == 1 and mergeable(i[0], n):
                continue  # not a start in this orientation
            unitigs.append(extend(n))
    for key in rep:  # isolated cycles
        if key not in seen:
            unitigs.append(extend((key, "+")))

    g = Graph()
    first: Dict[Tuple[int, str], Node] = {}
    for idx, path in enumerate(unitigs):
        name = f"u{idx + 1}"
        first[path[0]] = (name, "+")
        first[flip(path[-1])] = (name, "-")
        seq = kmer(path[0]) + "".join(kmer(n)[-1] for n in path[1:])
        g.seq[name] = seq
        g.length[name] = len(seq)
        g.depth[name] = round(sum(count[n[0]] for n in path) / len(path), 2)
    for idx, path in enumerate(unitigs):
        name = f"u{idx + 1}"
        for o, end in (("+", path[-1]), ("-", flip(path[0]))):
            # sorted: set order follows the per-process str hash, and link
            # order decides which bubble branch homogenize() meets first
            for v in sorted(outs(end), key=lambda x: first[x]):
                g.out[(name, o)][first[v]] = k - 1
    return g


# -------------------------------------------- near-identical repeat copies ----

def _identity(mm2, a: str, b: str):
    """Identity and aligned fraction of *a* against *b* (one best hit)."""
    hits = minimap2(mm2, {"b": b}, {"a": a}, "asm10", ["--secondary=no"])
    if not hits:
        return 0.0, 0.0
    h = max(hits, key=lambda h: int(h[10]))
    nm = next((int(t[5:]) for t in h[12:] if t.startswith("NM:i:")), None)
    alen = int(h[10])
    ident = 1 - nm / alen if nm is not None else int(h[9]) / alen
    return ident, (int(h[3]) - int(h[2])) / len(a)


def _path_from(g: Graph, n: Node, length: int) -> str:
    """Sequence along the unique-successor path starting with oriented *n*."""
    seq = g.seq[n[0]] if n[1] == "+" else rc(g.seq[n[0]])
    cur, seen = n, {n}
    while len(seq) < length:
        nxt = list(g.out.get(cur, {}))
        if len(nxt) != 1 or nxt[0] in seen:
            break
        ov = g.out[cur][nxt[0]]
        cur = nxt[0]
        seen.add(cur)
        s = g.seq[cur[0]] if cur[1] == "+" else rc(g.seq[cur[0]])
        seq += s[ov:]
    return seq


def _branch_paths(g: Graph, u: Node, a: Node, max_len: int, max_paths: int = 64):
    """Paths out of *u* that start with *a*: {w: [(inner nodes, spelled)]}
    for every node w that follows a path. The spelled sequence covers the
    inner unitigs (with u's last and w's first k-1 bp, as a single unitig's
    sequence does) and is at most *max_len*. No unitig is passed twice; u
    may end a path (the branches close a cycle back to u, as on a one-unitig
    circle) but not be inside one. Paths are extended shortest first, so
    when *max_paths* ends are recorded the shortest rejoins are among them."""
    found: Dict[Node, list] = defaultdict(list)
    if a[0] == u[0]:                     # u links to itself: no branch
        return found
    n_paths = 0
    first = g.seq[a[0]] if a[1] == "+" else rc(g.seq[a[0]])
    heap = [(len(first), 0, [a], first)]
    tie = 1
    while heap:
        _, _, path, spelled = heapq.heappop(heap)
        cur = path[-1]
        for w, ov in sorted(g.out.get(cur, {}).items()):
            if n_paths == max_paths:
                return found
            found[w].append((path, spelled))
            n_paths += 1
            if w[0] == u[0] or w[0] in {x[0] for x in path}:
                continue
            s = g.seq[w[0]] if w[1] == "+" else rc(g.seq[w[0]])
            if len(spelled) + len(s) - ov <= max_len:
                heapq.heappush(heap, (len(spelled) + len(s) - ov, tie, path + [w], spelled + s[ov:]))
                tie += 1
    return found


def _rejoin_pairs(pa: Dict[Node, list], pb: Dict[Node, list]):
    """Pairs of paths (one from each start) that end at the same node w,
    with no unitig in common, shortest first: [(w, (path, spelled),
    (path, spelled))]."""
    pairs = []
    for w in set(pa) & set(pb):
        for p, sp in pa[w]:
            names = {x[0] for x in p}
            if w[0] in names:
                continue
            for q, sq in pb[w]:
                qn = {x[0] for x in q}
                if w[0] in qn or names & qn:
                    continue
                pairs.append(((len(sp) + len(sq), sp, sq), w, (p, sp), (q, sq)))
    pairs.sort(key=lambda x: x[0])
    return [(w, x, y) for _, w, x, y in pairs]


def _oseq(g: Graph, n: Node) -> str:
    return g.seq[n[0]] if n[1] == "+" else rc(g.seq[n[0]])


def _count(seqs: Dict[str, str], s: str, circular: AbstractSet[str]) -> int:
    """Copies of *s* (either strand) in the inputs, across the origin of a
    circular one."""
    r = rc(s)
    n = 0
    for name, t in seqs.items():
        if name in circular:
            t = t + t[:len(s) - 1]
        n += t.count(s) + (t.count(r) if r != s else 0)
    return n


def _occurs(seqs: Dict[str, str], s: str, circular: AbstractSet[str]) -> bool:
    """Whether *s* (either strand) is in some input, across the origin of a
    circular one: a walk in the graph through a repeat unitig need not be."""
    r = rc(s)
    for name, t in seqs.items():
        if name in circular:
            t = t + t[:len(s) - 1]
        if s in t or r in t:
            return True
    return False


def _merge_direct(g: Graph, seqs: Dict[str, str], circular: AbstractSet[str], k: int,
                  max_div: float, u: Node, a: Node, b: Node, paths, done: Set[str],
                  log: List[str], rnd: int) -> bool:
    """A bubble with one empty branch: u links straight to w (one of *a*,
    *b*; w may be u itself on a one-unitig circle) and the other branch is a
    path of unitigs from u to w. This is a tandem array that is exactly k-1
    bp long in the shorter allele (shorter arrays make an ordinary bubble,
    longer ones a loop): every k-mer of the shorter allele is in the longer
    one, so it has no unitig of its own and spells only the k-1 bp that u
    and w share, which recur along the array. Both alleles are therefore
    compared and replaced with one more base on each side, u's last base
    before the shared k-1 bp and w's base after them: the empty one is then
    the (k+1)-mer of the direct link, found nowhere else. Input copies are
    counted directly (the empty branch has no unitig depth). The path may
    be at most max(50 bp, max_div x its length) longer than the k-1 bp."""
    for x, w in ((a, b), (b, a)):
        if (w[0] == u[0] and w != u) or w[0] in done or u[0] in done:
            continue                     # (u to its own reverse: a hairpin)
        pre, post = _oseq(g, u)[-k], _oseq(g, w)[k - 1]
        for p, sp in paths[x].get(w, []):
            names = {y[0] for y in p}
            if w[0] in names or names & done:
                continue
            if list(g.out.get(p[-1], {})) != [w]:
                continue
            lp, le = len(sp), k - 1
            if lp - le > max(50, max_div * lp):
                continue
            fp = pre + sp + post
            fe = pre + sp[:k - 1] + post
            if fe in fp or rc(fe) in fp:     # replacing would not converge
                continue
            cp, ce = _count(seqs, fp, circular), _count(seqs, fe, circular)
            if not cp or not ce:
                continue
            keep, drop = (fp, fe) if (cp, lp, fp) >= (ce, le, fe) else (fe, fp)
            n = _replace(seqs, drop, keep, circular)
            if n:
                done |= names | {u[0], w[0]}
                log.append(f"round {rnd + 1}: bubble {'+'.join(y[0] for y in p)}/direct link "
                           f"{u[0]}->{w[0]} ({lp:,}/{le:,} bp, {cp}/{ce} input copies): "
                           f"{n} copy replaced")
                return True
    return False


def homogenize(seqs: Dict[str, str], circular: Set[str], k: int, mm2: str,
               max_div: float, say, max_rounds: int = 30):
    """Make repeat copies that differ by <= *max_div* identical, then
    rebuild: bubbles (two paths of unitigs from the same node u to the same
    node w, up to 4k bp spelled, no unitig in common, each found in an input
    and each ending in a unitig whose only successor is w; spelled lengths
    within max(50 bp, max_div x the longer) and identity >= 1 - max_div;
    shortest pair first) keep the branch with more
    input copies (its least-covered unitig; ties by length, then sequence);
    when no such pair merges, a branch that is a direct link from u to w
    (a tandem array differing by whole units) is tried, see _merge_direct;
    dead-end tips whose sequence matches the alternative branch
    out of the same node are trimmed off the input end.  Returns the edited
    inputs and an edit log."""
    seqs = {n: s.upper() for n, s in seqs.items()}
    log = []
    for rnd in range(max_rounds):
        g = build_dbg(seqs, circular, k)
        changed = False
        done: Set[str] = set()
        # Bubbles: two branches out of u that rejoin at the same node w. A
        # branch is a path of one or more unitigs; its inner unitigs may be
        # shared with other paths (a variant within k of a repeat copy runs
        # into the repeat's unitig), so they are not required to be simple.
        for u in list(g.out):
            outs = list(g.out[u])
            if len(outs) < 2:
                continue
            paths = {a: _branch_paths(g, u, a, 4 * k) for a in outs}
            for i in range(len(outs)):
                for j in range(i + 1, len(outs)):
                    a, b = outs[i], outs[j]
                    if a[0] == b[0] or a[0] in done or b[0] in done:
                        continue
                    tested = 0
                    merged = False
                    for w, (pa, sa), (pb, sb) in _rejoin_pairs(paths[a], paths[b]):
                        if {n[0] for n in pa + pb} & done:
                            continue
                        # each branch must lead only to w: the spelled
                        # sequence ends with k-1 bp that every successor of
                        # its last unitig shares, so a branch that also
                        # leads elsewhere would be replaced there too
                        if list(g.out.get(pa[-1], {})) != [w] or list(g.out.get(pb[-1], {})) != [w]:
                            continue
                        la, lb = len(sa), len(sb)
                        if abs(la - lb) > max(50, max_div * max(la, lb)):
                            continue
                        if not (_occurs(seqs, sa, circular) and _occurs(seqs, sb, circular)):
                            continue
                        # Branches shorter than 2(k-1) are just the shared flanks
                        # (u's last and w's first k-1 bp) overlapping; longer ones
                        # carry sequence of their own, which must be near-identical
                        if min(la, lb) >= 2 * (k - 1):
                            if tested == 8:      # alignments tried for this pair of branches
                                break
                            tested += 1
                            ident, frac = _identity(mm2, sb, sa)
                            if ident < 1 - max_div or frac < 0.95:
                                continue
                        # input copies of a branch: its least-covered unitig (an
                        # inner repeat unitig counts every copy of the repeat);
                        # ties broken by sequence, not by link order
                        da = min(g.depth[n[0]] for n in pa)
                        db = min(g.depth[n[0]] for n in pb)
                        keep, drop = (sa, sb) if (da, la, sa) >= (db, lb, sb) else (sb, sa)
                        n = _replace(seqs, drop, keep, circular)
                        if n:
                            done |= {x[0] for x in pa + pb}
                            changed = True
                            name = lambda p: "+".join(x[0] for x in p)  # noqa: E731
                            log.append(f"round {rnd + 1}: bubble {name(pa)}/{name(pb)} ({la:,}/{lb:,} bp): "
                                       f"{n} copy replaced")
                            merged = True
                            break
                    if not merged:
                        merged = _merge_direct(g, seqs, circular, k, max_div, u, a, b, paths, done, log, rnd)
                    changed |= merged
        # Tips
        for s in g.length:
            if s in done:
                continue
            for o in "+-":
                t = (s, o)
                if g.out.get(t):
                    continue
                preds = [(x[0], FLIP[x[1]]) for x in g.out.get((s, FLIP[o]), {})]
                if len(preds) != 1:
                    continue
                u = preds[0]
                alts = [v for v in g.out.get(u, {}) if v[0] != s]
                if not alts:
                    continue
                st = g.seq[s] if o == "+" else rc(g.seq[s])
                tail = st[k - 1:]
                best = 0.0
                for v in alts:
                    alt = _path_from(g, v, len(st) + 5000)[k - 1:]
                    ident, frac = _identity(mm2, tail, alt) if len(tail) >= 200 else (1.0, 1.0)
                    if ident >= 1 - max_div and frac >= 0.9:
                        best = max(best, ident)
                if best:
                    n = _trim_end(seqs, circular, st, k)
                    if n:
                        done.add(s)
                        changed = True
                        log.append(f"round {rnd + 1}: tip {s} ({len(tail):,} bp past the branch, "
                                   f"{best:.4f} identity to the other branch) trimmed off an input end")
        if not changed:
            return seqs, g, log
    return seqs, build_dbg(seqs, circular, k), log


def _replace(seqs: Dict[str, str], drop: str, keep: str, circular: AbstractSet[str] = frozenset()) -> int:
    """Replace every copy of *drop* (either strand) with *keep*. A circular
    input is first rotated so that no copy spans its end: a bubble or repeat
    copy across the origin (the human D-loop, where every reference starts)
    is otherwise never found in the linear string."""
    n = 0
    for name, s in seqs.items():
        for d, kp in ((drop, keep), (rc(drop), rc(keep))):
            if name in circular and len(d) <= len(s):
                i = (s + s[:len(d) - 1]).find(d, len(s) - len(d) + 1)
                if 0 <= i < len(s):          # a copy spans the end: start the circle there
                    s = s[i:] + s[:i]
            c = s.count(d)
            if c:
                s = s.replace(d, kp)
                n += c
        seqs[name] = s
    return n


def _trim_end(seqs: Dict[str, str], circular: Set[str], tip: str, k: int) -> int:
    """Trim the tip (as read from the branch node into the dead end) off the
    input end that holds it, keeping its first k-1 bp (shared with the
    branch node)."""
    for name, s in seqs.items():
        if name in circular:
            continue
        if s.endswith(tip):
            seqs[name] = s[:len(s) - len(tip) + k - 1]
            return 1
        r = rc(tip)
        if s.startswith(r):
            seqs[name] = s[len(r) - (k - 1):]
            return 1
    return 0


# ------------------------------------------------------- circulation ILP ----

def edge_key(u: Node, v: Node):
    """A link and its reverse complement are one bidirected edge."""
    f = ((v[0], FLIP[v[1]]), (u[0], FLIP[u[1]]))
    return min((u, v), f)


def min_circulation(g: Graph, segs: List[str], max_rounds: int = 50, required=None,
                    caps=None, over_cap_cost: float = 1e7):
    """Minimum-length bidirected edge multiplicities in which every segment
    is passed through as often by one end as by the other (so one closed
    walk can use them all), every required segment is visited at least
    once, and the used edges connect all required segments (cuts added
    lazily).

    *caps* {segment: max visits} (copy numbers from read depth) are soft:
    each visit over a cap costs *over_cap_cost* bp, so a circle always
    exists when the graph allows one, and the visits it needs over the caps
    are reported (where the graph lacks a junction the reads imply).
    Returns ({edge_key: count}, walk length, {segment: visits over cap}) or
    None."""
    seg_set = set(segs)
    keys = sorted({edge_key(u, v) for u in g.out for v in g.out[u]
                   if u[0] in seg_set and v[0] in seg_set})
    E, S = len(keys), len(segs)
    sidx = {s: i for i, s in enumerate(segs)}
    left = np.zeros((S, E))
    right = np.zeros((S, E))
    cost = np.zeros(E)
    for j, (u, v) in enumerate(keys):
        # leaving u: + leaves by its right end, - by its left end;
        # entering v: + enters by its left end, - by its right end
        (right if u[1] == "+" else left)[sidx[u[0]], j] += 1
        (left if v[1] == "+" else right)[sidx[v[0]], j] += 1
        cost[j] = (g.length[u[0]] + g.length[v[0]]) / 2 - g.out[u][v]
    req = set(segs) if required is None else set(required)
    caps = caps or {}
    # columns: E edge multiplicities, then S over-cap slacks
    zero = np.zeros((S, S))
    rows = [np.concatenate([r, np.zeros(S)]) for r in (left - right)]
    rows += [np.concatenate([r, np.zeros(S)]) for r in left]
    lo = [0] * S + [1 if s in req else 0 for s in segs]
    hi = [0] * S + [np.inf] * S
    for s, cap in caps.items():
        if s in sidx:
            r = np.concatenate([left[sidx[s]], -np.eye(S)[sidx[s]]])
            rows.append(r); lo.append(-np.inf); hi.append(cap)
    full_cost = np.concatenate([cost, np.full(S, over_cap_cost)])
    for _ in range(max_rounds):
        res = milp(full_cost, integrality=np.ones(E + S), bounds=Bounds(0, np.inf),
                   constraints=LinearConstraint(np.array(rows), lo, hi))
        if res.status != 0:
            print(f"[milp] status {res.status}: {res.message}", file=sys.stderr)
            return None
        x = np.round(res.x[:E]).astype(int)
        over = {segs[i]: int(round(res.x[E + i])) for i in range(S) if round(res.x[E + i]) > 0}
        used = [keys[j] for j in range(E) if x[j] > 0]
        comps = components([(u[0], v[0]) for u, v in used])
        whole = [c for c in comps if c >= req]
        if whole:
            keep = {j for j in range(E) if x[j] > 0 and keys[j][0][0] in whole[0]}
            multi = {keys[j]: int(x[j]) for j in keep}
            length = sum(x[j] * cost[j] for j in keep)
            return multi, int(round(length)), over
        for c in comps:
            if not (c & req) or c >= req:
                continue
            r = np.zeros(E + S)
            for j, (u, v) in enumerate(keys):
                if (u[0] in c) != (v[0] in c):
                    r[j] = 1
            rows.append(r); lo.append(1); hi.append(np.inf)
    return None


def euler_walk(g: Graph, multi, start: Node, refpos, ref_len) -> List[Node]:
    """Closed walk using every bidirected edge its multiplicity times
    (Hierholzer).  At a repeat the exit that continues along the reference
    by the smallest forward step is taken first."""
    left = dict(multi)

    def step(u, v):
        pu, pv = refpos.get(u), refpos.get(v)
        return ref_len if pu is None or pv is None else (pv - pu) % ref_len

    def opts(u):
        return sorted((v for v in g.out.get(u, {}) if left.get(edge_key(u, v), 0) > 0),
                      key=lambda v: (step(u, v), v))

    stack, circuit = [start], []
    while stack:
        u = stack[-1]
        o = opts(u)
        if o:
            left[edge_key(u, o[0])] -= 1
            stack.append(o[0])
        else:
            circuit.append(stack.pop())
    walk = circuit[::-1][:-1]
    used = Counter(edge_key(a, b) for a, b in zip(walk, walk[1:] + walk[:1]))
    assert circuit[0] == circuit[-1] and used == Counter(multi), "not an Euler circuit"
    return walk


def components(edges):
    adj = defaultdict(set)
    for u, v in edges:
        adj[u].add(v); adj[v].add(u)
    seen, comps = set(), []
    for n in adj:
        if n in seen:
            continue
        c, st = set(), [n]
        while st:
            x = st.pop()
            if x in c:
                continue
            c.add(x)
            st.extend(adj[x] - c)
        seen |= c
        comps.append(c)
    return comps


# ------------------------------------------------------- Euler circuits ----

def count_circuits(multi: Dict[Tuple[Node, Node], int]) -> int:
    """Eulerian circuits of a directed multigraph up to rotation (BEST
    theorem), with parallel copies of an edge indistinguishable."""
    nodes = sorted({n for e in multi for n in e})
    if len(nodes) == 1:
        return 1
    idx = {n: i for i, n in enumerate(nodes)}
    m = len(nodes)
    lap = [[Fraction(0)] * m for _ in range(m)]
    outdeg = Counter()
    for (u, v), c in multi.items():
        outdeg[u] += c
        if u != v:
            lap[idx[u]][idx[v]] -= c
            lap[idx[u]][idx[u]] += c
    sub = [row[1:] for row in lap[1:]]  # arborescences rooted at nodes[0]
    det = Fraction(1)
    a = [r[:] for r in sub]
    for i in range(len(a)):
        p = next((r for r in range(i, len(a)) if a[r][i] != 0), None)
        if p is None:
            return 0
        if p != i:
            a[i], a[p] = a[p], a[i]
            det = -det
        det *= a[i][i]
        for r in range(i + 1, len(a)):
            f = a[r][i] / a[i][i]
            for c in range(i, len(a)):
                a[r][c] -= f * a[i][c]
    t = abs(int(det))
    ec = t
    for n in nodes:
        ec *= math.factorial(outdeg[n] - 1)
    for c in multi.values():
        ec //= math.factorial(c)
    return ec


def node_refpos(g: Graph, segs, mm2, ref):
    """Reference position at each oriented unitig's end (where the walk
    leaves it), from its longest alignment."""
    hits = minimap2(mm2, ref, {s: g.seq[s] for s in segs}, "asm10", ["--secondary=no"])
    best = {}
    for h in hits:
        if h[0] not in best or int(h[10]) > int(best[h[0]][10]):
            best[h[0]] = h
    pos = {}
    for s, h in best.items():
        ts, te = int(h[7]), int(h[8])
        if h[4] == "+":
            pos[(s, "+")], pos[(s, "-")] = te, ts
        else:
            pos[(s, "+")], pos[(s, "-")] = ts, te
        # strand: '-' oriented unitig on the plus-strand reference reads
        # backwards; mark it so its steps rank last
        if h[4] == "+":
            pos[(s, "-")] = None
        else:
            pos[(s, "+")] = None
    return {n: p for n, p in pos.items() if p is not None}


# ----------------------------------------------------------------- main ----

def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--fasta", nargs="*", default=[], help="organelle contig FASTA(s)")
    ap.add_argument("--circular", nargs="*", default=[], help="names of circular inputs")
    ap.add_argument("--gfa", help="add the target subgraph's segments of this GFA")
    ap.add_argument("--paf", help="GFA segments vs organelle references (with --gfa)")
    ap.add_argument("--target", help="target reference name in --paf")
    ap.add_argument("--ref", required=True)
    ap.add_argument("--check", nargs="*", default=[], help="FASTA(s) whose sequence must be in the circle")
    ap.add_argument("-k", type=int, default=1001)
    ap.add_argument("--max-div", type=float, default=0.01,
                    help="repeat copies differing by at most this are made identical [0.01]")
    ap.add_argument("--minimap2", default="minimap2")
    ap.add_argument("-o", "--out", required=True)
    a = ap.parse_args(argv)
    log = open(a.out + ".log", "w")

    def say(msg=""):
        print(msg, flush=True)
        log.write(msg + "\n")

    seqs = {}
    for f in a.fasta:
        seqs.update(read_fasta(f))
    if a.gfa:
        topo = read_gfa(a.gfa)
        sub, _, _ = organelle_subgraph(topo, a.paf, a.target)
        gg = read_gfa(a.gfa, keep_seq=sub)
        seqs.update({s: gg.seq[s] for s in sorted(sub)})
    say(f"input: {len(seqs)} sequences, {sum(map(len, seqs.values())):,} bp; k={a.k}")
    raw = build_dbg(seqs, set(a.circular), a.k)
    say(f"raw de Bruijn graph: {len(raw.length)} unitigs, "
        f"{sum(1 for s in raw.length for o in '+-' if not raw.out.get((s, o)))} dead ends")
    seqs, g, edits = homogenize(seqs, set(a.circular), a.k, a.minimap2, a.max_div, say)
    for e in edits:
        say("  " + e)
    segs = sorted(g.length, key=lambda s: int(s[1:]))
    say(f"de Bruijn graph: {len(segs)} unitigs, "
        f"{sum(g.length[s] - (a.k - 1) for s in segs):,} bp of distinct sequence (+k-1 per unitig)")
    for s in segs:
        links = [f"{o}->{v[0]}{v[1]}" for o in "+-" for v in g.out.get((s, o), {})]
        say(f"  {s} {g.length[s]:,} bp, input copies {g.depth[s]}  " + " ".join(links))
    dead = [(s, o) for s in segs for o in "+-" if not g.out.get((s, o))]
    if dead:
        say("dead ends: " + ", ".join(s + o for s, o in dead))
    sol = min_circulation(g, segs)
    if sol is None:
        say("no closed walk visits every unitig (dead ends with sequence of their own?)")
        return 1
    multi, length, _over = sol
    ends = Counter()
    for (u, v), c in multi.items():
        ends[u[0]] += c
        ends[v[0]] += c
    visits = {s: n // 2 for s, n in ends.items()}
    say(f"minimum circulation: {length:,} bp; unitigs visited more than once: " +
        (", ".join(f"{s}x{n} ({g.length[s]:,} bp)"
                   for s, n in sorted(visits.items(), key=lambda x: int(x[0][1:])) if n > 1)
         or "none"))
    ref = read_fasta(a.ref)
    ref_len = len(next(iter(ref.values())))
    refpos = node_refpos(g, segs, a.minimap2, ref)
    start = min(((s, o) for s in segs for o in "+-" if (s, o) in refpos),
                key=lambda n: (refpos[n], n))
    walk = euler_walk(g, multi, start, refpos, ref_len)
    n_circ = count_circuits(dict(Counter(zip(walk, walk[1:] + walk[:1]))))
    say(f"closed walks with these multiplicities and orientations (configurations): {n_circ}")
    seq = "".join((g.seq[s] if o == "+" else rc(g.seq[s]))[:g.length[s] - g.out[(s, o)][nxt]]
                  for (s, o), nxt in zip(walk, walk[1:] + walk[:1]))
    assert len(seq) == length
    rep = ref_report(a.minimap2, ref, seq)
    out_seq, note = orient_rotate(seq, rep)
    say(f"circle: {len(out_seq):,} bp ({note}); ref cov {rep['ref_cov']:.4f}, circle aligned "
        f"{rep['query_cov']:.4f}, {rep['blocks']} collinear blocks vs reference")
    say("  walk: " + ",".join(s + o for s, o in walk))
    with open(a.out + ".circle.fa", "w") as fh:
        fh.write(f">master_circle len={len(out_seq)} k={a.k} configurations={n_circ}\n")
        for j in range(0, len(out_seq), 80):
            fh.write(out_seq[j:j + 80] + "\n")
    with open(a.out + ".circle_vs_ref.paf", "w") as fh:
        rep2 = ref_report(a.minimap2, ref, out_seq)
        for h in rep2["hits"]:
            fh.write("\t".join(h[:12]) + "\n")
    for f in a.check:
        for cn, cs in read_fasta(f).items():
            hits = minimap2(a.minimap2, {"circle": out_seq + out_seq[:200000]}, {cn: cs},
                            "asm5", ["-N", "50", "-p", "0.1"])
            cov = union_len([(int(h[2]), int(h[3])) for h in hits])
            crep = ref_report(a.minimap2, ref, cs)
            say(f"  {cn} ({len(cs):,} bp; ref cov {crep['ref_cov']:.4f} by the same measure): "
                f"{cov:,} bp ({cov / len(cs):.4f}) found in the circle")
    return 0


if __name__ == "__main__":
    sys.exit(main())
