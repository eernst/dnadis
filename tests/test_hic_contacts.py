"""Tests for ``dnadis.hic.contacts`` and ``dnadis.hic.evidence``."""
from __future__ import annotations

import json
from dataclasses import dataclass

import numpy as np
import pytest

from dnadis.hic import agp as ag
from dnadis.hic import contacts as hc
from dnadis.hic import evidence as he

MB = 1_000_000


@dataclass
class Rec:
    query_name: str
    flag: int
    reference_id: int
    reference_start: int
    mapping_quality: int
    length: int = 100

    @property
    def reference_end(self):
        return self.reference_start + self.length


def pair(name, ra, pa, qa, rb, pb, qb, extra=0):
    return [Rec(name, 0x41 | extra, ra, pa, qa), Rec(name, 0x81 | extra, rb, pb, qb)]


def test_iter_pairs_filters_and_counts():
    recs = (pair("a", 0, 10, 30, 0, 500, 30)
            + pair("b", 0, 10, 30, 1, 20, 30, extra=0x400)                # duplicate
            + [Rec("c", 0x41 | 0x8, 0, 5, 30), Rec("c", 0x81 | 0x4, -1, -1, 0)]  # unmapped mate
            + [Rec("d", 0x41, 0, 7, 40), Rec("d", 0x41 | 0x800, 1, 9, 40),     # supplementary
               Rec("d", 0x81 | 0x10, 1, 100, 3)]                           # reverse: 5' end
            + [Rec("e", 0x41, 0, 1, 30)])                                  # R1 alone
    stats = hc.PairStats()
    got = list(hc.iter_pairs(iter(recs), stats))
    assert got == [((0, 10, 30), (0, 500, 30)), ((0, 7, 40), (1, 199, 3))]
    assert (stats.pairs, stats.duplicate, stats.unmapped) == (4, 1, 1)


def test_check_name_grouped():
    with pytest.raises(ValueError, match="coordinate-sorted"):
        hc.check_name_grouped({"HD": {"SO": "coordinate"}}, "x.bam")
    hc.check_name_grouped({"HD": {"SO": "queryname"}}, "x.bam")


# ---------------------------------------------------------------------------
# A simulated genome: two chromosomes, an assembly with one true and one false join
# ---------------------------------------------------------------------------
TRUTH = {"chrX": 3 * MB, "chrY": 3 * MB}
LOW_MAPQ = (0, 600_000, 900_000)       # chrX stretch whose pairs place at MAPQ 0


def simulate(n_pairs=150_000, seed=1):
    rng = np.random.default_rng(seed)
    recs = []
    chrom = rng.integers(0, 2, n_pairs)
    p1 = rng.integers(0, 3 * MB, n_pairs)
    d = rng.exponential(250_000, n_pairs).astype(int) * rng.choice([-1, 1], n_pairs)
    p2 = p1 + d
    p2 = np.where((p2 < 0) | (p2 >= 3 * MB), p1 - d, p2)    # reflect off chromosome ends
    p2 = np.clip(p2, 0, 3 * MB - 1)
    trans = rng.random(n_pairs) < 0.1
    c2 = np.where(trans, 1 - chrom, chrom)
    p2 = np.where(trans, rng.integers(0, 3 * MB, n_pairs), p2)
    for i in range(n_pairs):
        q1 = q2 = 40
        if chrom[i] == LOW_MAPQ[0] and LOW_MAPQ[1] <= p1[i] < LOW_MAPQ[2]:
            q1 = 0
        if c2[i] == LOW_MAPQ[0] and LOW_MAPQ[1] <= p2[i] < LOW_MAPQ[2]:
            q2 = 0
        recs += pair(f"r{i}", int(chrom[i]), int(p1[i]), q1, int(c2[i]), int(p2[i]), q2)
    return recs


@pytest.fixture(scope="module")
def assembly(tmp_path_factory):
    tmp = tmp_path_factory.mktemp("hic")
    # S1 = chrX[0, 1.5) + chrX[1.5, 3) (true join at 1.5 Mb) + chrY[0, 1.5) (false join
    # at 3 Mb); S2 = chrY[1.5, 3)
    rows = [
        "S1\t1\t1500000\t1\tW\tchrX\t1\t1500000\t+",
        "S1\t1500001\t1500100\t2\tU\t100\tscaffold\tyes\tproximity_ligation",
        "S1\t1500101\t3000100\t3\tW\tchrX\t1500001\t3000000\t+",
        "S1\t3000101\t3000200\t4\tU\t100\tscaffold\tyes\tproximity_ligation",
        "S1\t3000201\t4500200\t5\tW\tchrY\t1\t1500000\t+",
        "S2\t1\t1500000\t1\tW\tchrY\t1500001\t3000000\t+",
    ]
    path = tmp / "asm.agp"
    path.write_text("\n".join(rows) + "\n")
    a = ag.read_agp(path)
    lift = ag.Lift(TRUTH, list(a.objects), ag.resolve(a, [], stop=set(TRUTH)))
    params = hc.IndexParams(min_mapq=10, fine_bin=5_000, max_cis=1 * MB, coarse_bin=100_000)
    idx = hc.build_index(None, lift, [a.length(o) for o in a.objects], params,
                         records=iter(simulate()))
    return a, lift, idx, tmp


def test_index_counts(assembly):
    a, _, idx, _ = assembly
    s = idx.stats
    assert s.pairs == 150_000
    assert s.unique + s.low + s.unplaced == s.pairs
    assert s.low > 0 and s.unique_trans > 0
    blk = idx.cis_block("S1")
    assert blk.shape[1] == 201
    assert blk.shape[0] == -(-a.length("S1") // 5_000)
    # every unique pair is in the coarse layer once
    assert idx.coarse_counts["unique"].sum() == s.unique


def test_crossing_matches_brute_force(assembly):
    _, _, idx, _ = assembly
    ev = he.HicEvidence(idx)
    m = idx.cis_block("S2").astype(np.int64)
    for bx, k in ((50, 20), (150, 200), (3, 50)):
        brute = sum(m[i, d] for d in range(1, k + 1) for i in range(max(0, bx - d), bx))
        assert ev.crossing("S2", np.array([bx]), k)[0] == brute


def test_save_load_and_cache(assembly, tmp_path):
    a, lift, idx, _ = assembly
    p = tmp_path / "x.contacts.npz"
    idx.save(p)
    back = hc.ContactIndex.load(p)
    assert back.names == idx.names and back.stats == idx.stats
    assert np.array_equal(back.cis["unique"], idx.cis["unique"])
    assert np.array_equal(back.coarse_keys["low"], idx.coarse_keys["low"])
    # a cache whose record matches is reused without the BAM
    bam = tmp_path / "fake.bam"
    bam.write_bytes(b"x")
    lengths = [a.length(o) for o in a.objects]
    rec = hc.index_record(bam, [a.sha1], lift.objects, lengths, idx.params)
    p.with_name(p.name + ".json").write_text(json.dumps(rec))
    got = hc.load_or_build(p, bam, lift, lengths, [a.sha1], idx.params)
    assert got.stats == idx.stats
    # another AGP digest rebuilds (and here fails on the fake BAM)
    with pytest.raises(Exception):
        hc.load_or_build(p, bam, lift, lengths, ["other"], idx.params)


def test_join_verdicts(assembly):
    _, _, idx, _ = assembly
    ev = he.HicEvidence(idx, he.HicParams(min_expected=5))
    pts = [he.Point("S1", 1_500_050, 1_500_000, 1_500_000, "true"),
           he.Point("S1", 3_000_150, 1_500_000, 1_500_000, "false"),
           he.Point("S1", 750_000, 750_000, 750_000, "low_mapq")]
    gaps = {"S1": [(1_500_000, 1_500_100), (3_000_100, 3_000_200)]}
    got = {e.point.key: e for e in ev.evaluate(pts, gaps)}
    assert got["true"].verdict == he.VERDICT_SUPPORTS
    assert got["false"].verdict == he.VERDICT_CONTRADICTS
    w = got["false"].window(100_000)
    assert w.n < 0.1 * w.expected and w.n_controls >= 10
    assert got["low_mapq"].verdict == he.VERDICT_UNINFORMATIVE
    assert "hic_low_mapq" in got["low_mapq"].flags
    # the chrY piece ending S1 continues on S2
    end = ev.evaluate([he.Point("S1", 4_200_000, 300_000, 300_000)])[0]
    assert end.right_partner.startswith("S2:L:")


def test_pooled_controls_when_filtering_leaves_too_few(assembly):
    # the point's own sequence has enough controls before the anchoring
    # filter but too few after it: the pooled controls are tried, not
    # hic_few_controls
    _, _, idx, _ = assembly
    ev = he.HicEvidence(idx, he.HicParams(min_expected=5))
    real = ev._controls

    def controls(seq, k, exclude):
        cn, ca, cf = real(seq, k, exclude)
        if seq is not None:
            # 14 controls (enough), half of them poorly anchored: 7 left
            cn, ca = cn[:14], ca[:14]
            cf = np.array([100.0] * 7 + [1.0] * 7)
        return cn, ca, cf

    ev._controls = controls
    e = ev.evaluate([he.Point("S1", 3_000_150, 1_500_000, 1_500_000)],
                    {"S1": [(3_000_100, 3_000_200)]})[0]
    w = e.window(100_000)
    assert "hic_genome_controls" in w.flags and "hic_few_controls" not in w.flags
    assert w.n_controls >= ev.p.min_controls


def test_coarse_is_safe_across_threads(assembly):
    import pickle
    import threading
    _, _, idx, _ = assembly
    ev = he.HicEvidence(idx)
    start = threading.Barrier(8)
    got = []

    def run():
        start.wait()
        got.append(ev.coarse())

    ts = [threading.Thread(target=run) for _ in range(8)]
    for t in ts:
        t.start()
    for t in ts:
        t.join()
    assert len(got) == 8 and all(m is not None and tm is not None for m, tm in got)
    assert all(m is got[0][0] for m, _ in got)
    back = pickle.loads(pickle.dumps(ev))
    assert back.coarse()[1] is not None


def test_window_clipped_to_room(assembly):
    _, _, idx, _ = assembly
    ev = he.HicEvidence(idx)
    e = ev.evaluate([he.Point("S1", 1_500_050, 40_000, 2 * MB)])[0]
    assert [w.h for w in e.windows] == [40_000, 40_000]
    e = ev.evaluate([he.Point("S1", 1_500_050, 5_000, 2 * MB)])[0]
    assert "hic_window_small" in e.flags and e.verdict == he.VERDICT_UNINFORMATIVE


def test_end_pairs(assembly):
    _, _, idx, _ = assembly
    ev = he.HicEvidence(idx)
    pairs = ev.end_pairs()
    top = pairs[0]
    assert {top.a, top.b} == {"S1:R", "S2:L"}
    assert top.best_a and top.best_b and top.percentile == 100.0
    assert he.end_pair_strength(top, he.HicParams(strong_percentile=90)) == "strong"


def test_points_at_agp_joins_and_junction(assembly, tmp_path):
    """misjoin.hic.test_points: every AGP join gets a verdict, a junction break
    at a join's gap carries its call into the joins table."""
    from dnadis.misjoin import hic as mh
    from dnadis.misjoin import identify as idf
    from dnadis.misjoin.junctions import Junction, Side

    a, lift, idx, _ = assembly
    ah = mh.AssemblyHic("asm", {o: a.length(o) for o in a.objects},
                        joins=ag.joins(ag.resolve(a, [], stop=set(TRUTH))))
    ah.evidence = he.HicEvidence(idx)
    side = lambda ref, qs, qe: Side(ref, "A", 0, "+", qe - qs, qs, qe, 0, qe - qs)
    j = Junction("S1", a.length("S1"), 1, side("chrX", 1_500_100, 3_000_100),
                 side("chrY", 3_000_200, 4_500_200), 3_000_100, 3_000_200)
    jc = idf.JunctionCall("asm", j, "misjoin", "review", "medium",
                          [idf.Break(3_000_100, 3_000_100, 3_000_200, "scaffold_gap")],
                          flags=["scaffold_gap"])
    rows = mh.test_points([jc], ah, {}, 2_000)
    by_pos = {r.start: r for r in rows}
    assert set(by_pos) == {1_500_000, 3_000_100}
    assert by_pos[1_500_000].evidence.verdict == "supports"
    assert by_pos[3_000_100].call is jc
    assert jc.hic[0].verdict == "contradicts"
    mh.apply_hic(jc)
    assert (jc.action, jc.confidence) == ("break", "high")
    out = tmp_path / "asm.hic_joins.tsv"
    mh.write_joins_tsv("asm", rows, ah, out)
    lines = out.read_text().splitlines()
    head = lines[0].split("\t")
    assert len(lines) == 3 and all(len(l.split("\t")) == len(head) for l in lines)
    row = dict(zip(head, lines[2].split("\t")))
    assert (row["junction_id"], row["action"], row["hic_verdict"]) == ("S1:j1", "break", "contradicts")
    n = mh.write_ends_tsv("asm", ah, tmp_path / "asm.hic_ends.tsv")
    assert n > 0
