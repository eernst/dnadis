"""One-copy organelle circle ("master circle") from a repeat-collapsed de
Bruijn graph of the organelle contigs, with read support.

Plant mitogenomes recombine across repeats, so an assembler's chrM contig
is one walk through a repeat graph: it may pass single-copy sequence twice
or stop inside a repeat, and the sequence can be split over several
contigs (a partial set). This module builds the shortest circle that holds
every supported base once and each repeat as often as the topology and the
read depth say:

1. Compacted de Bruijn graph (odd k, default 1001) of every contig assigned
   to the organelle: each repeat of >= k bp becomes one node, and a contig
   ending inside a repeat joins the other copy's continuation.
2. ``homogenize()``: repeat copies that differ by <= ``max_div`` are made
   identical (bubbles, tips), then the graph is rebuilt.
3. Reads (those aligned to the organelle contigs in the depth BAM) are
   mapped to the node sequences, with the assembly's plastid contigs as a
   decoy. Node depth sets copy-number caps; long unsupported nodes are
   removed and low-depth nodes made optional.
4. ``min_circulation()``: the shortest covering closed walk (integer
   program, scipy HiGHS), spelled by ``euler_walk()``; ``count_circuits()``
   counts the alternative configurations.
5. The circle is oriented and rotated to the reference, and each input
   contig is checked for containment.

Design and validation: dev/docs/organelle-master-circle.md.
"""
from __future__ import annotations

import gzip
import hashlib
import heapq
import json
import math
import os
import statistics
import subprocess
import tempfile
import time
from collections import Counter, defaultdict
from dataclasses import asdict, dataclass, field
from fractions import Fraction
from pathlib import Path
from typing import AbstractSet, Dict, List, Optional, Sequence, Set, Tuple

from dnadis.alignment.external_tools import get_minimap2_exe
from dnadis.utils.logging_config import get_logger

logger = get_logger("organelle_graph")

Node = Tuple[str, str]
FLIP = {"+": "-", "-": "+"}
_COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")

# Threads for the small alignments (node and circle vs reference, bubble
# branches); set by build_master_circle()
_THREADS = 4

# Time for all rounds of the integer program (min_circulation()); a graph
# that takes longer gets no circle
MILP_TIME_LIMIT_S = 1200.0


def rc(s: str) -> str:
    return s.translate(_COMP)[::-1]


@dataclass
class Graph:
    """Bidirected graph: ``out[(u, ou)] = {(v, ov): overlap}``; ``depth``
    holds input copies per node (mean k-mer occurrences in the inputs)."""
    length: Dict[str, int] = field(default_factory=dict)
    depth: Dict[str, float] = field(default_factory=dict)
    seq: Dict[str, str] = field(default_factory=dict)
    out: Dict[Node, Dict[Node, int]] = field(default_factory=lambda: defaultdict(dict))


def union_len(iv: Sequence[Tuple[int, int]]) -> int:
    tot, end = 0, -1
    for a, b in sorted(iv):
        a = max(a, end)
        if b > a:
            tot += b - a
            end = b
        end = max(end, b)
    return tot


def _minimap2(target: Dict[str, str], query: Dict[str, str], preset: str,
              extra: Sequence[str] = ()) -> List[List[str]]:
    """PAF lines (split) of *query* against *target*, with base alignment."""
    exe = get_minimap2_exe()
    if not exe:
        raise RuntimeError("organelle graph: neither mm2plus nor minimap2 is on PATH")
    with tempfile.TemporaryDirectory() as d:
        tf, qf = os.path.join(d, "t.fa"), os.path.join(d, "q.fa")
        for fn, seqs in ((tf, target), (qf, query)):
            with open(fn, "w") as fh:
                for k, v in seqs.items():
                    fh.write(f">{k}\n{v}\n")
        res = subprocess.run([exe, "-c", "-x", preset, "-t", str(_THREADS), *extra, tf, qf],
                             check=True, capture_output=True, text=True)
    return [line.split("\t") for line in res.stdout.splitlines()]


def ref_report(ref: Dict[str, str], seq: str) -> dict:
    """Alignment of a circle to the reference: hits >= 1 kb, reference and
    circle coverage, collinear blocks, fraction of aligned bp on plus, and
    identity (1 - NM / alignment length, over all hits; None without hits)."""
    hits = _minimap2(ref, {"walk": seq}, "asm10", ["--secondary=no"])
    hits = [h for h in hits if int(h[10]) >= 1000]
    hits.sort(key=lambda h: int(h[2]))
    plus = sum(int(h[9]) for h in hits if h[4] == "+")
    minus = sum(int(h[9]) for h in hits if h[4] == "-")
    alen = sum(int(h[10]) for h in hits)
    nm = sum(next((int(t[5:]) for t in h[12:] if t.startswith("NM:i:")),
                  int(h[10]) - int(h[9])) for h in hits)
    identity = 1 - nm / alen if alen else None
    rlen = int(hits[0][6]) if hits else 1
    rcov = union_len([(int(h[7]), int(h[8])) for h in hits]) / rlen
    qcov = union_len([(int(h[2]), int(h[3])) for h in hits]) / len(seq) if seq else 0.0
    blocks = 0
    prev = None
    for h in hits:
        if prev is None or h[4] != prev[4] or not _continues(prev, h, rlen):
            blocks += 1
        prev = h
    return dict(hits=hits, ref_cov=rcov, query_cov=qcov, blocks=blocks,
                plus_frac=plus / max(1, plus + minus), identity=identity)


def _continues(a, b, rlen, slack=20000):
    """Consecutive hits (along the circle) on one strand whose reference
    positions keep moving the same way, allowing the wrap."""
    if a[4] == "+":
        gap = (int(b[7]) - int(a[8])) % rlen
    else:
        gap = (int(a[7]) - int(b[8])) % rlen
    return gap <= slack or gap >= rlen - slack


def orient_rotate(seq: str, rep: dict) -> Tuple[str, bool, int]:
    """Reverse-complement to the reference strand and rotate so the circle
    starts where the reference starts (the plus hit nearest reference 0).
    Returns (sequence, reversed, rotation)."""
    reverse = rep["plus_frac"] < 0.5
    if reverse:
        seq = rc(seq)
        n = len(seq)
        hits = [[*h[:2], str(n - int(h[3])), str(n - int(h[2])),
                 "+" if h[4] == "-" else "-", *h[5:]] for h in rep["hits"]]
    else:
        hits = rep["hits"]
    plus = [h for h in hits if h[4] == "+"]
    if not plus:
        return seq, reverse, 0
    h = min(plus, key=lambda h: int(h[7]))
    cut = (int(h[2]) - int(h[7])) % len(seq)
    return seq[cut:] + seq[:cut], reverse, cut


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


def _identity(a: str, b: str):
    """Identity and aligned fraction of *a* against *b* (one best hit)."""
    hits = _minimap2({"b": b}, {"a": a}, "asm10", ["--secondary=no"])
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


def homogenize(seqs: Dict[str, str], circular: AbstractSet[str], k: int,
               max_div: float, max_rounds: int = 30):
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
                            ident, frac = _identity(sb, sa)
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
                    ident, frac = _identity(tail, alt) if len(tail) >= 200 else (1.0, 1.0)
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




def edge_key(u: Node, v: Node):
    """A link and its reverse complement are one bidirected edge."""
    f = ((v[0], FLIP[v[1]]), (u[0], FLIP[u[1]]))
    return min((u, v), f)


def min_circulation(g: Graph, segs: List[str], max_rounds: int = 50, required=None,
                    caps=None, over_cap_cost: float = 1e7,
                    time_limit: float = MILP_TIME_LIMIT_S):
    """Minimum-length bidirected edge multiplicities in which every segment
    is passed through as often by one end as by the other (so one closed
    walk can use them all), every required segment is visited at least
    once, and the used edges connect all required segments (cuts added
    lazily).

    *caps* {segment: max visits} (copy numbers from read depth) are soft:
    each visit over a cap costs *over_cap_cost* bp, so a circle always
    exists when the graph allows one, and the visits it needs over the caps
    are reported (where the graph lacks a junction the reads imply).
    The rounds together may take at most *time_limit* seconds.
    Returns ({edge_key: count}, walk length, {segment: visits over cap}) or
    None."""
    import numpy as np
    from scipy.optimize import Bounds, LinearConstraint, milp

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
    deadline = time.monotonic() + time_limit
    for _ in range(max_rounds):
        remaining = deadline - time.monotonic()
        if remaining <= 0:
            logger.warning(f"Organelle graph: integer program not solved within {time_limit:.0f} s")
            return None
        res = milp(full_cost, integrality=np.ones(E + S), bounds=Bounds(0, np.inf),
                   constraints=LinearConstraint(np.array(rows), lo, hi),
                   options={"time_limit": remaining})
        if res.status != 0:
            logger.warning(f"Organelle graph: integer program status {res.status}: {res.message}")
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
        cuts = 0
        for c in comps:
            if not (c & req) or c >= req:
                continue
            r = np.zeros(E + S)
            for j, (u, v) in enumerate(keys):
                if (u[0] in c) != (v[0] in c):
                    r[j] = 1
            rows.append(r); lo.append(1); hi.append(np.inf)
            cuts += 1
        if not cuts:                     # the same solution again
            return None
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



def node_refpos(g: Graph, segs, ref):
    """Reference position at each oriented unitig's end (where the walk
    leaves it), from its longest alignment."""
    hits = _minimap2(ref, {s: g.seq[s] for s in segs}, "asm10", ["--secondary=no"])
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

# --------------------------------------------------------- read support ----

@dataclass
class GraphSettings:
    """Organelle graph parameters (dev/docs/organelle-master-circle.md).

    ``k``: de Bruijn k (odd). ``max_div``: repeat copies within this
    divergence are made identical. Read alignments count toward node depth
    at >= ``min_ident`` identity over >= ``min_aln`` bp. Nodes of >=
    ``remove_min_len`` bp below ``remove_below`` x the median node depth are
    removed; nodes below ``optional_below`` x the median are optional."""
    k: int = 1001
    max_div: float = 0.01
    min_ident: float = 0.95
    min_aln: int = 1000
    remove_below: float = 0.15
    remove_min_len: int = 5000
    optional_below: float = 0.5


# Bump when a change to the graph, the read rules or the circle choice can
# change the result for the same inputs: cached circles are then rebuilt.
_CACHE_VERSION = 2


@dataclass
class MasterCircle:
    """A constructed organelle circle and how it was made."""
    organelle: str
    sequence: str
    inputs: List[str]
    n_nodes: int
    edits: int
    reads: bool
    single_copy_depth: Optional[float]
    removed: List[str]
    left_out: List[str]
    repeats: Dict[str, int]
    over_cap: Dict[str, int]
    configurations: int
    ref_coverage: float
    query_coverage: float
    blocks: int
    reverse: bool
    rotation: int
    input_containment: Dict[str, float]
    # identity of the circle to the reference (ref_report())
    identity: Optional[float] = None

    def summary(self) -> str:
        """The contig_summary ``organelle_graph`` value."""
        contained = min(self.input_containment.values()) if self.input_containment else 0.0
        return ";".join([
            "circle",
            f"len={len(self.sequence)}",
            f"inputs={len(self.inputs)}",
            f"nodes={self.n_nodes}",
            f"edits={self.edits}",
            f"reads={'yes' if self.reads else 'no'}",
            f"removed={len(self.removed)}",
            f"left_out={len(self.left_out)}",
            "repeats=" + (",".join(f"{s}x{n}" for s, n in sorted(self.repeats.items())) or "none"),
            "over_cap=" + (",".join(f"{s}+{n}" for s, n in sorted(self.over_cap.items())) or "none"),
            f"configurations={self.configurations}",
            f"blocks={self.blocks}",
            f"min_input_contained={contained:.4f}",
        ])


def node_depth(paf: Path, lengths: Dict[str, int], min_ident: float, min_aln: int):
    """Read depth per node (aligned bases / length) and each read's
    alignment blocks, from a PAF of reads against the nodes (and decoys,
    which are skipped)."""
    bases: Dict[str, int] = defaultdict(int)
    blocks: Dict[str, list] = defaultdict(list)
    with open(paf) as fh:
        for line in fh:
            f = line.split("\t")
            if f[5] not in lengths:
                continue
            alen = int(f[10])
            if alen < min_aln:
                continue
            nm = next((int(x[5:]) for x in f[12:] if x.startswith("NM:i:")), None)
            ident = 1 - nm / alen if nm is not None else int(f[9]) / alen
            if ident < min_ident:
                continue
            bases[f[5]] += int(f[8]) - int(f[7])
            blocks[f[0]].append((int(f[2]), int(f[3]), f[5], f[4], int(f[7]), int(f[8])))
    return {s: bases[s] / lengths[s] for s in lengths}, blocks


def junctions(blocks, lengths: Dict[str, int], slack: int = 3000) -> Counter:
    """Read-spanned node junctions: consecutive alignments of one read
    reaching the node ends, counted per bidirected edge."""
    out: Counter = Counter()
    for bl in blocks.values():
        bl.sort()
        for a, b in zip(bl, bl[1:]):
            if b[0] - a[1] > slack:
                continue
            a_left = lengths[a[2]] - a[5] if a[3] == "+" else a[4]
            b_left = b[4] if b[3] == "+" else lengths[b[2]] - b[5]
            if a_left <= slack and b_left <= slack:
                out[edge_key((a[2], a[3]), (b[2], b[3]))] += 1
    return out


def extract_organelle_reads(bam: Path, contigs: Sequence[str], out_fasta: Path,
                            reference: Optional[Path] = None) -> int:
    """Write the reads whose primary alignment is on *contigs* (gzipped
    FASTA). *bam* is a BAM or CRAM (decoded with *reference*, the assembly
    FASTA); without an index the whole file is read. Returns the number of
    reads."""
    import pysam

    n = 0
    tmp = out_fasta.with_name(out_fasta.name + ".tmp")
    opts = {"reference_filename": str(reference)} if reference else {}
    with pysam.AlignmentFile(str(bam), "r", **opts) as bf, \
            gzip.open(tmp, "wt", compresslevel=1) as out:
        wanted = set(contigs) & set(bf.references)
        if bf.has_index():
            records = (r for contig in sorted(wanted) for r in bf.fetch(contig))
        else:
            records = (r for r in bf.fetch(until_eof=True)
                       if not r.is_unmapped and r.reference_name in wanted)
        for r in records:
            if r.is_secondary or r.is_supplementary or r.is_unmapped:
                continue
            s = r.get_forward_sequence()
            if not s:
                continue
            out.write(f">{r.query_name}\n{s}\n")
            n += 1
    os.replace(tmp, out_fasta)
    return n


def _map_reads(nodes: Dict[str, str], decoy: Dict[str, str], reads: Path, paf: Path,
               preset: str, threads: int, min_aln: int) -> None:
    """Reads against the nodes plus decoys (primary alignments, >= min_aln)."""
    exe = get_minimap2_exe()
    if not exe:
        raise RuntimeError("organelle graph: neither mm2plus nor minimap2 is on PATH")
    target = paf.with_name(paf.name.replace(".paf", ".targets.fa"))
    with open(target, "w") as fh:
        for name, s in {**nodes, **decoy}.items():
            fh.write(f">{name}\n{s}\n")
    tmp = paf.with_name(paf.name + ".tmp")
    with open(tmp, "w") as out, open(paf.with_name(paf.name + ".err"), "w") as err:
        proc = subprocess.Popen([exe, "-c", "--secondary=no", "-x", preset, "-t", str(threads),
                                 str(target), str(reads)],
                                stdout=subprocess.PIPE, stderr=err, text=True)
        assert proc.stdout is not None
        for line in proc.stdout:
            f = line.split("\t", 11)
            if len(f) > 10 and int(f[10]) >= min_aln:
                out.write(line)
        if proc.wait() != 0:
            raise RuntimeError(f"{exe} failed on the organelle reads (see {paf}.err)")
    os.replace(tmp, paf)


def kmer_containment(circle: str, seqs: Dict[str, str], k: int = 31) -> Dict[str, float]:
    """Fraction of each sequence's bases covered by a k-mer (either strand)
    that occurs in *circle*. Unlike an alignment, this counts every copy of
    a repeat an input passes more often than the circle does. A base
    changed by homogenizing is uncovered (with its k-mers). Case is
    ignored (soft-masked inputs)."""
    circle = circle.upper()
    seqs = {n: s.upper() for n, s in seqs.items()}
    wrapped = circle + circle[:k - 1]
    r = rc(wrapped)
    n = len(wrapped) - k + 1
    kmers = {hash(wrapped[i:i + k]) for i in range(n)}
    kmers.update(hash(r[i:i + k]) for i in range(n))
    out = {}
    for name, s in seqs.items():
        covered = 0
        reach = 0                      # bases [0, reach) covered so far
        for i in range(len(s) - k + 1):
            if hash(s[i:i + k]) in kmers:
                covered += i + k - max(reach, i)
                reach = i + k
        out[name] = covered / len(s) if s else 0.0
    return out


def _digest(obj) -> str:
    return hashlib.sha256(json.dumps(obj, sort_keys=True).encode()).hexdigest()


def _md5(s: str) -> str:
    return hashlib.md5(s.encode()).hexdigest()


def _no_circle_file(work_dir: Path, organelle: str) -> Path:
    return Path(work_dir) / f"{organelle}.no_circle.txt"


def no_circle_reason(work_dir: Path, organelle: str) -> Optional[str]:
    """Why the last build_master_circle() in *work_dir* returned None (it
    may run in another process, whose log the caller does not see)."""
    f = _no_circle_file(work_dir, organelle)
    return f.read_text().strip() or None if f.exists() else None


def _none(work_dir: Path, organelle: str, reason: str) -> None:
    """Log *reason*, record it for no_circle_reason(), return None."""
    logger.warning(f"{organelle} graph: {reason}")
    _no_circle_file(work_dir, organelle).write_text(reason + "\n")
    return None


def build_master_circle(
    organelle: str,
    contigs: Dict[str, str],
    circular: AbstractSet[str],
    ref: Dict[str, str],
    work_dir: Path,
    *,
    threads: int = 4,
    settings: GraphSettings = GraphSettings(),
    bam: Optional[Path] = None,
    decoy: Optional[Dict[str, str]] = None,
    read_preset: str = "map-ont",
    tables_prefix: Optional[Path] = None,
    reads_expected: bool = False,
    core: Optional[AbstractSet[str]] = None,
    bam_reference: Optional[Path] = None,
) -> Optional[MasterCircle]:
    """Build the master circle of *organelle* from *contigs* (every contig
    assigned to it; *circular* names the circular ones), with read support
    when *bam* (reads aligned to the assembly; a CRAM is decoded with
    *bam_reference*) is given. A BAM that cannot be read leaves the circle
    without read support.

    Without read support every node is required; when no closed walk
    passes them all and *core* is given (the organelle call: its complete
    contig or partial set), the nodes found only in other contigs
    (fragments) are made optional and the program is solved again.

    *decoy* sequences (the assembly's plastid contigs) take the reads that
    belong to them. Node and junction tables are written to
    ``{tables_prefix}.{organelle}_graph.{nodes,junctions}.tsv``. The result
    is cached in *work_dir* and reused while the inputs, the BAM and the
    settings are unchanged; with *reads_expected* and no *bam* (the depth
    alignment was removed after an earlier run), only a cached circle built
    with reads from the same inputs is used, and None is returned without
    one. Returns None when no circle exists."""
    global _THREADS
    _THREADS = max(1, threads)
    work_dir.mkdir(parents=True, exist_ok=True)
    _no_circle_file(work_dir, organelle).unlink(missing_ok=True)
    decoy = decoy or {}
    bam_stat = None
    if bam is not None:
        st = Path(bam).stat()
        bam_stat = [str(bam), st.st_size, int(st.st_mtime)]
    key = _digest(dict(
        version=_CACHE_VERSION, organelle=organelle,
        contigs={n: _md5(s) for n, s in contigs.items()}, circular=sorted(circular),
        ref={n: _md5(s) for n, s in ref.items()}, decoy={n: _md5(s) for n, s in decoy.items()},
        settings=asdict(settings), preset=read_preset,
        core=sorted(core) if core is not None else None,
    ))
    cache = work_dir / f"{organelle}.circle.json"
    tables = (Path(f"{tables_prefix}.{organelle}_graph.nodes.tsv"),
              Path(f"{tables_prefix}.{organelle}_graph.junctions.tsv")) if tables_prefix else ()
    if cache.exists():
        try:
            rec = json.loads(cache.read_text())
        except (OSError, ValueError):
            rec = {}
        if bam is None and reads_expected:   # alignment removed: any read-supported run
            same_reads = rec.get("bam") is not None
        else:
            same_reads = rec.get("bam") == bam_stat
        if rec.get("key") == key and same_reads and all(t.exists() for t in tables):
            logger.info(f"{organelle} graph: reusing the circle in {cache}")
            if rec.get("circle"):
                return MasterCircle(**rec["circle"])
            return _none(work_dir, organelle, rec.get("reason") or "no circle (cached)")
    if bam is None and reads_expected:
        return _none(work_dir, organelle,
                     "the read alignment is gone (removed after an earlier run) and no "
                     "circle from it is cached; rerun with the alignment (--keep-depth-bam) "
                     "to build one")

    k = settings.k
    seqs, g, edits = homogenize(dict(contigs), set(circular), k, settings.max_div)
    for e in edits:
        logger.info(f"{organelle} graph: {e}")
    segs_all = sorted(g.length, key=lambda s: int(s[1:]))
    logger.info(f"{organelle} graph: {len(segs_all)} nodes from {len(contigs)} contigs "
                f"({sum(map(len, contigs.values())):,} bp), {len(edits)} homogenizing edits")

    depth: Dict[str, float] = {}
    blocks: dict = {}
    visits: Dict[str, int] = {}
    if bam is not None:
        reads_fa = work_dir / f"{organelle}.reads.fa.gz"
        try:
            n_reads = extract_organelle_reads(Path(bam), sorted(contigs), reads_fa,
                                              reference=bam_reference)
        except (OSError, ValueError) as e:
            logger.warning(f"{organelle} graph: cannot read the reads from {bam} ({e}); "
                           f"building the circle without read support")
            n_reads = 0
            bam_stat = None       # not a read-supported result: rebuilt with readable reads
            reads_fa.with_name(reads_fa.name + ".tmp").unlink(missing_ok=True)
        else:
            logger.info(f"{organelle} graph: {n_reads:,} reads with a primary alignment "
                        f"on the contigs")
        if n_reads:
            paf = work_dir / f"{organelle}.reads_vs_nodes.paf"
            try:
                _map_reads({s: g.seq[s] for s in segs_all}, decoy, reads_fa, paf, read_preset,
                           threads, settings.min_aln)
                depth, blocks = node_depth(paf, g.length, settings.min_ident, settings.min_aln)
            except (OSError, ValueError, IndexError, RuntimeError) as e:
                logger.warning(f"{organelle} graph: mapping the reads to the nodes failed ({e}); "
                               f"building the circle without read support")
                depth, blocks = {}, {}
                bam_stat = None
                paf.with_name(paf.name + ".tmp").unlink(missing_ok=True)
            else:
                if not any(depth.values()):
                    logger.warning(f"{organelle} graph: no read aligns to the nodes; "
                                   f"building the circle without read support")
                    depth, blocks = {}, {}
        reads_fa.unlink(missing_ok=True)

    removed: Set[str] = set()
    optional: Set[str] = set()
    caps: Optional[Dict[str, int]] = None
    unit: Optional[float] = None
    if depth:
        med = statistics.median(depth.values())
        near = [v for s, v in depth.items()
                if g.length[s] >= 10000 and 0.5 * med <= v <= 1.5 * med]
        unit = statistics.median(near) if near else med
        if not near:
            logger.warning(f"{organelle} graph: no node >= 10 kb within 0.5-1.5x the median "
                           f"depth; single-copy depth taken as the median ({med:.1f}x)")
        if unit > 0:
            removed = {s for s, v in depth.items()
                       if v < settings.remove_below * med and g.length[s] >= settings.remove_min_len}
            optional = {s for s, v in depth.items() if v < settings.optional_below * med} - removed
            caps = {s: max(1, round(depth[s] / unit)) for s in segs_all if s not in removed}
        else:
            unit = None
    segs = [s for s in segs_all if s not in removed]
    required = [s for s in segs if s not in optional]
    sol = min_circulation(g, segs, required=required, caps=caps) if segs else None
    if sol is None and caps is None and core is not None:
        # No read depth to tell sequence apart, and no closed walk through
        # every node: what only fragments hold (a chimeric or nuclear end,
        # a piece nothing else continues) can be a dead end no closed walk
        # passes, so it becomes optional. Tried second, since a fragment
        # can also hold the only copy of real sequence
        core_seqs = {n: s for n, s in seqs.items() if n in core}
        core_circ = set(circular) & set(core_seqs)
        frag_only = {s for s in segs if not _occurs(core_seqs, g.seq[s][:k], core_circ)}
        if frag_only:
            logger.info(f"{organelle} graph: no closed walk through every node; "
                        f"{len(frag_only)} node(s) only in fragment contigs made optional")
            optional = frag_only
            required = [s for s in segs if s not in optional]
            sol = min_circulation(g, segs, required=required, caps=caps)
    circle: Optional[MasterCircle] = None
    reason = None
    if sol is None:
        reason = (f"no closed walk visits every required node ({len(required)} of "
                  f"{len(segs_all)} nodes required{', no reads' if caps is None else ''})")
        logger.warning(f"{organelle} graph: {reason}")
    else:
        multi, _length, over = sol
        ends: Counter = Counter()
        for (u, v), c in multi.items():
            ends[u[0]] += c
            ends[v[0]] += c
        visits = {s: n // 2 for s, n in ends.items()}
        ref_len = len(next(iter(ref.values()))) if ref else 0
        used = [s for s in segs if visits.get(s)]
        refpos = node_refpos(g, used, ref) if ref else {}
        cands = [(s, o) for s in used for o in "+-" if (s, o) in refpos]
        start = (min(cands, key=lambda n: (refpos[n], n)) if cands
                 else next(u for (u, _v) in sorted(multi)))
        walk = euler_walk(g, multi, start, refpos, ref_len or 1)
        n_conf = count_circuits(dict(Counter(zip(walk, walk[1:] + walk[:1]))))
        seq = "".join(
            (g.seq[s] if o == "+" else rc(g.seq[s]))[:g.length[s] - g.out[(s, o)][nxt]]
            for (s, o), nxt in zip(walk, walk[1:] + walk[:1]))
        rep = ref_report(ref, seq) if ref else dict(hits=[], ref_cov=0.0, query_cov=0.0,
                                                    blocks=0, plus_frac=1.0, identity=None)
        out, reverse, rotation = orient_rotate(seq, rep)
        containment = kmer_containment(out, contigs)
        circle = MasterCircle(
            organelle=organelle, sequence=out, inputs=sorted(contigs), n_nodes=len(segs_all),
            edits=len(edits), reads=caps is not None, single_copy_depth=unit,
            removed=sorted(removed, key=lambda s: int(s[1:])),
            left_out=sorted((s for s in optional if not visits.get(s)), key=lambda s: int(s[1:])),
            repeats={s: n for s, n in visits.items() if n > 1}, over_cap=dict(over),
            configurations=n_conf, ref_coverage=rep["ref_cov"], query_coverage=rep["query_cov"],
            blocks=rep["blocks"], reverse=reverse, rotation=rotation,
            input_containment=containment, identity=rep["identity"],
        )
        logger.info(
            f"{organelle} graph: circle {len(out):,} bp, {n_conf} configuration(s), "
            f"reference coverage {rep['ref_cov']:.4f} in {rep['blocks']} collinear blocks; "
            f"repeats {', '.join(f'{s}x{n}' for s, n in circle.repeats.items()) or 'none'}; "
            f"over the copy-number cap {', '.join(f'{s}+{n}' for s, n in over.items()) or 'none'}")
        if removed:
            logger.info(f"{organelle} graph: removed without read support: "
                        f"{', '.join(circle.removed)} "
                        f"({sum(g.length[s] - (k - 1) for s in removed):,} bp)")
        low = {n: c for n, c in containment.items() if c < 0.99}
        if low:
            logger.info(f"{organelle} graph: input contigs not wholly in the circle: " + ", ".join(
                f"{n} {c:.4f}" for n, c in sorted(low.items())))

    if tables:
        caps_ = caps or {}

        def status(s):
            if s in removed:
                return "removed_unsupported"
            if s in optional:
                return "optional_used" if visits.get(s) else "optional_left_out"
            return "required"

        with open(tables[0], "w") as fh:
            fh.write("node\tlength\tinput_copies\tread_depth\tcap\tvisits\tstatus\n")
            for s in segs_all:
                d = f"{depth[s]:.1f}" if s in depth else ""
                fh.write(f"{s}\t{g.length[s]}\t{g.depth[s]}\t{d}\t{caps_.get(s, '')}\t"
                         f"{visits.get(s, 0)}\t{status(s)}\n")
        jc = junctions(blocks, g.length)
        multi_ = sol[0] if sol is not None else {}
        with open(tables[1], "w") as fh:
            fh.write("from\tto\tin_graph\tspanning_reads\tcircle_uses\n")
            keys = set(jc) | {edge_key(u, v) for u in g.out for v in g.out[u]}
            for e in sorted(keys, key=lambda e: (-jc.get(e, 0), e)):
                in_graph = e[1] in g.out.get(e[0], {})
                fh.write(f"{e[0][0]}{e[0][1]}\t{e[1][0]}{e[1][1]}\t{in_graph}\t"
                         f"{jc.get(e, 0)}\t{multi_.get(e, 0)}\n")

    if circle is None:
        reason = reason or "no circle"
        _no_circle_file(work_dir, organelle).write_text(reason + "\n")
    cache.write_text(json.dumps(dict(key=key, bam=bam_stat, reason=reason,
                                     circle=asdict(circle) if circle else None)))
    return circle


# ------------------------------------------------------- pipeline inputs ----

def master_circle_inputs(calls, classifications, organelle: str,
                         min_ratio: float) -> Optional[Tuple[str, List[str]]]:
    """The contig the circle is attached to and the input contigs, or None
    when no circle is wanted.

    A circle is built for a partial set, or for a complete contig longer
    than *min_ratio* x the reference (and not cut to a unit). Its inputs are
    every contig still classified as an organelle that is assigned to
    *organelle*, minus the contigs of other genomes (another species'
    mitogenome in the sample, ``repick_by_read_depth()``). The circle is
    attached to the complete contig, else to the first partial member."""
    complete = getattr(calls, f"{organelle}_contig", None)
    partial = calls.partial.get(organelle, [])
    if complete:
        hit = calls.hits.get(complete)
        if hit is None or hit.unit is not None or hit.length_ratio <= min_ratio:
            return None
        carrier = complete
    elif partial:
        carrier = partial[0]
    else:
        return None
    organelle_class = {c.original_name for c in classifications
                       if c.classification.startswith("organelle_")}
    other = set(calls.other_genomes.get(organelle, ()))
    groups = calls.genome_groups.get(organelle, {})
    main = groups.get(carrier)
    inputs = [
        c for c, h in calls.hits.items()
        if h.organelle_type == organelle and c in organelle_class and c not in other
        and (main is None or groups.get(c, main) == main)
    ]
    if carrier not in inputs:
        return None
    return carrier, sorted(inputs)
