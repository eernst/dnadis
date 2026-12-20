"""Tests for Hi-C contact-drop misjoin candidates (``hic.evidence.scan_drops``,
``misjoin.drops``) on synthetic contact indexes, read BAMs and sister assemblies."""
from __future__ import annotations

import csv
import gzip
import random
import shutil
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pytest

from dnadis.hic import agp as ag
from dnadis.hic import contacts as hc
from dnadis.hic import evidence as he
from dnadis.misjoin import drops
from dnadis.misjoin import hic as mh
from dnadis.misjoin import identify as idf
from dnadis.misjoin import sisters as sis
from dnadis.misjoin.junctions import ANY_SUBGENOME, HIC_DROP, Block, Junction, Side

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


def simulate_pairs(molecules, n_pairs, seed=1, mean_dist=200_000, trans=0.05):
    """(molecule, pos, molecule, pos) Hi-C pairs: cis distances exponential,
    a share *trans* between random molecules."""
    rng = np.random.default_rng(seed)
    lens = np.array([m[1] for m in molecules])
    mol = rng.choice(len(molecules), n_pairs, p=lens / lens.sum())
    p1 = (rng.random(n_pairs) * lens[mol]).astype(int)
    d = rng.exponential(mean_dist, n_pairs).astype(int) * rng.choice([-1, 1], n_pairs)
    p2 = p1 + d
    p2 = np.where((p2 < 0) | (p2 >= lens[mol]), p1 - d, p2)
    p2 = np.clip(p2, 0, lens[mol] - 1)
    is_trans = rng.random(n_pairs) < trans
    m2 = np.where(is_trans, rng.choice(len(molecules), n_pairs, p=lens / lens.sum()), mol)
    p2 = np.where(is_trans, (rng.random(n_pairs) * lens[m2]).astype(int), p2)
    return mol, p1, m2, p2


def build(molecules, placement, seqs, n_pairs=200_000, low_mapq=(), seed=1):
    """A contact index over the sequences *seqs* (name -> length): each
    molecule (name, length) lies at *placement[name]* = (sequence, offset);
    pairs with a mate in a *low_mapq* molecule are MAPQ 0."""
    mol, p1, m2, p2 = simulate_pairs(molecules, n_pairs, seed)
    names = list(seqs)
    recs = []
    for i in range(n_pairs):
        a, b = molecules[mol[i]][0], molecules[m2[i]][0]
        sa, oa = placement[a]
        sb, ob = placement[b]
        qa = 0 if a in low_mapq else 40
        qb = 0 if b in low_mapq else 40
        recs += [Rec(f"r{i}", 0x41, names.index(sa), int(oa + p1[i]), qa),
                 Rec(f"r{i}", 0x81, names.index(sb), int(ob + p2[i]), qb)]
    lift = ag.Lift(seqs, names, lengths=seqs)
    params = hc.IndexParams(min_mapq=10, fine_bin=5_000, max_cis=MB, coarse_bin=100_000)
    return hc.build_index(None, lift, [seqs[n] for n in names], params, records=iter(recs))


@pytest.fixture(scope="module")
def chimeras():
    # C: a 1 Mb molecule A joined to B (chimera at 1 Mb); D: E joined to F,
    # whose E pairs all place at MAPQ 0; G, H: normal contigs (controls)
    molecules = [("A", MB), ("B", MB), ("E", MB), ("F", MB), ("G", 2 * MB), ("H", 2 * MB)]
    placement = {"A": ("C", 0), "B": ("C", MB), "E": ("D", 0), "F": ("D", MB),
                 "G": ("G", 0), "H": ("H", 0)}
    seqs = {"C": 2 * MB, "D": 2 * MB, "G": 2 * MB, "H": 2 * MB}
    return build(molecules, placement, seqs, low_mapq={"E"})


def test_scan_finds_unique_and_low_mapq_drops(chimeras):
    ev = he.HicEvidence(chimeras)
    got = {s: ev.scan_drops(s) for s in chimeras.names}
    assert [d.pairs for d in got["C"]] == ["unique"]
    d = got["C"][0]
    assert abs(d.pos - MB) <= 10_000 and d.lo <= d.pos <= d.hi
    # 2 Mb sequences leave no controls at 1 Mb: the long window is halved
    assert d.ratio < 0.1 and d.ratio_long < 0.1 and d.h == 100_000 and d.h_long == MB // 2
    # one side placed at MAPQ 0: proposed from pairs at any MAPQ
    assert [x.pairs for x in got["D"]] == ["any_mapq"]
    assert abs(got["D"][0].pos - MB) <= 10_000
    assert got["G"] == [] and got["H"] == []


def test_scan_skips_gaps_and_short_sides(chimeras):
    ev = he.HicEvidence(chimeras)
    # a join there already (a gap or an AGP join) is not a candidate
    assert ev.scan_drops("C", gaps=[(MB - 50, MB + 50)], edge_tol=2_000) == []
    # stretches between gaps: a side shorter than drop_min_side is not tested
    assert ev.scan_drops("C", gaps=[(MB + 60_000, MB + 60_100)]) == []
    ev.p.drop_min_side = 50_000
    assert [d.pairs for d in ev.scan_drops("C", gaps=[(MB + 60_000, MB + 60_100)])] == ["unique"]


def test_local_drop_that_keeps_far_contacts_is_not_proposed():
    # a 150 kb stretch missing between two halves of one molecule: near
    # contacts drop, far contacts stay (like missing sequence at a gap)
    molecules = [("A", 3 * MB), ("G", 2 * MB), ("H", 2 * MB)]
    placement = {"A": ("C", 0), "G": ("G", 0), "H": ("H", 0)}
    seqs = {"C": 3 * MB, "G": 2 * MB, "H": 2 * MB}
    mol, p1, m2, p2 = simulate_pairs(molecules, 200_000, seed=3)
    names = list(seqs)
    recs = []
    hole = (1_400_000, 1_550_000)

    def place(m, p):
        # sequence of A in the hole is missing from the assembly: shift
        if m == 0:
            if hole[0] <= p < hole[1]:
                return None
            return p - (hole[1] - hole[0]) if p >= hole[1] else p
        return p

    for i in range(len(mol)):
        a, b = place(mol[i], p1[i]), place(m2[i], p2[i])
        if a is None or b is None:
            continue
        recs += [Rec(f"r{i}", 0x41, names.index(placement[molecules[mol[i]][0]][0]), int(a), 40),
                 Rec(f"r{i}", 0x81, names.index(placement[molecules[m2[i]][0]][0]), int(b), 40)]
    seqs["C"] = 3 * MB - (hole[1] - hole[0])
    lift = ag.Lift(seqs, names, lengths=seqs)
    params = hc.IndexParams(min_mapq=10, fine_bin=5_000, max_cis=MB, coarse_bin=100_000)
    idx = hc.build_index(None, lift, [seqs[n] for n in names], params, records=iter(recs))
    ev = he.HicEvidence(idx)
    # the 100 kb window may drop, the 1 Mb window does not
    assert ev.scan_drops("C") == []


def _blk(contig, ref, q0, q1, r0, r1, strand="+", length=2 * MB, sg="A"):
    return Block(contig, length, ref, sg, strand, q0, q1, r0, r1, q1 - q0, 0.95)


def test_propose_sides_and_exclusion(chimeras):
    ev = he.HicEvidence(chimeras)
    lengths = dict(zip(chimeras.names, chimeras.lengths))
    blocks = {"C": [_blk("C", "chr3A", 100_000, 120_000, 5_000, 25_000),        # head: 20 kb
                    _blk("C", "chr1A", 1_050_000, 1_900_000, 0, 850_000)],
              "D": [_blk("D", "chr2A", 1_100_000, 1_800_000, 0, 700_000, strand="-")]}
    js, by_id = drops.propose(ev, lengths, blocks, [], {}, 2_000)
    assert [j.junction_id for j in js] == ["C:h1", "D:h1"]
    c, d = js
    assert c.kind == HIC_DROP and set(by_id) == {"C:h1", "D:h1"}
    assert (c.left.ref_id, c.left.qstart, c.left.ref_pos) == ("chr3A", 0, 25_000)
    assert (c.right.ref_id, c.right.qend, c.right.ref_pos) == ("chr1A", 2 * MB, 0)
    assert c.left.aligned_bp == 20_000
    # no macro block on a side: no reference, any subgenome
    assert (d.left.ref_id, d.left.subgenome, d.left.ref_pos) == ("", ANY_SUBGENOME, None)
    assert (d.right.ref_id, d.right.ref_pos) == ("chr2A", 700_000)
    assert d.subgenomes == tuple(sorted({ANY_SUBGENOME, "A"}))
    # a drop near a reference junction is tested there already
    ref_j = Junction("C", 2 * MB, 1, c.left, c.right, MB - 80_000, MB - 60_000)
    js, _ = drops.propose(ev, lengths, blocks, [ref_j], {}, 2_000)
    assert [j.junction_id for j in js] == ["D:h1"]
    # a gap bounds the side
    js, _ = drops.propose(ev, lengths, blocks, [], {"C": [(500_000, 500_100)]}, 2_000,
                          contigs={"C"})
    assert [(j.junction_id, j.left.qstart) for j in js] == [("C:h1", 500_100)]


def test_any_subgenome_selects_every_unit():
    s = sis.SisterAssembly("s", Path("x.fa"))
    s.contigs = {"a": sis.SisterContig("a", "A", "", 10, "chr1A"),
                 "b": sis.SisterContig("b", "B", "", 10, "chr1B")}
    assert set(s.units([ANY_SUBGENOME])["s"]) == {"a", "b"}
    assert set(s.units(["A"])["s"]) == {"a"}
    assert sis.holds_subgenome({"B"}, (ANY_SUBGENOME, "A"))
    assert not sis.holds_subgenome({"B"}, ("A",))
    # a side without a reference is not tested for coverage
    assert s.covers("s", [("", ANY_SUBGENOME)], 0.5)


def _drop_jc(call="misjoin", action="break", confidence="medium", flags=()):
    side = Side("chr1A", "A", 0, "+", 100_000, 0, 500_000, 0, 500_000)
    j = Junction("C", MB, 1, side, side, 500_000, 505_000, kind=HIC_DROP)
    jc = idf.JunctionCall("x", j, call, action, confidence,
                          [idf.Break(502_000, 500_000, 505_000, "single")], flags=list(flags))
    return jc


def test_drop_breaks_only_on_reads():
    jc = _drop_jc(flags=["no_read_evidence"])
    drops.apply_precaution(jc)
    assert (jc.action, jc.confidence) == ("review", "low")
    assert drops.FLAG_UNCONFIRMED in jc.flags
    for flags in (["reads_inconclusive"], ["reads_uninformative"], ["hic_contradicts"]):
        jc = _drop_jc(flags=flags)
        drops.apply_precaution(jc)
        assert jc.action == "review"
    jc = _drop_jc(confidence="high", flags=["reads_absent"])
    drops.apply_precaution(jc)
    assert (jc.action, jc.confidence) == ("break", "high")
    jc = _drop_jc(call="hic_only", confidence="high", flags=["reads_split"])
    drops.apply_precaution(jc)
    assert (jc.action, jc.confidence) == ("break", "high")
    jc = _drop_jc(action="keep", flags=["reads_span"])
    drops.apply_precaution(jc)
    assert jc.action == "keep" and drops.FLAG_UNCONFIRMED not in jc.flags


def test_mark_names_calls_without_sisters():
    jc = _drop_jc(call="reference_only", action="review")
    drops.mark(jc, he.Drop("C", 1, 0, 2, "any_mapq", 100_000, 0, 50.0, MB, 0, 500.0, 0.3))
    assert jc.call == drops.HIC_ONLY
    assert jc.flags[:2] == [drops.FLAG, drops.FLAG_LOW_MAPQ]



def _jc_at(contig, start, kind="chromosome_switch"):
    side = Side("chr1A", "A", 0, "+", 100_000, 0, 500_000, 0, 500_000)
    j = Junction(contig, 2 * MB, 1, side, side, start, start + 1_000, kind=kind)
    return idf.JunctionCall("x", j, "misjoin", "break", "medium", [])


def test_drop_rows_follow_their_contigs_junctions():
    calls = [_jc_at("c1", 500), _jc_at("c1", 100), _jc_at("c3", 10)]
    dcalls = [_jc_at("c4", 5, HIC_DROP), _jc_at("c1", 900, HIC_DROP),
              _jc_at("c1", 50, HIC_DROP), _jc_at("c2", 7, HIC_DROP)]
    got = [(jc.junction.contig, jc.junction.start) for jc in idf._with_drops(calls, dcalls)]
    # reference junctions keep their order; drops after their contig's, by position
    assert got == [("c1", 500), ("c1", 100), ("c1", 50), ("c1", 900), ("c3", 10),
                   ("c2", 7), ("c4", 5)]


def test_scan_skips_organelle_and_other_genomes():
    rows = [{"original_name": "a", "classification": "chrom_assigned"},
            {"original_name": "b", "classification": "organelle_complete"},
            {"original_name": "c", "classification": "cobiont"},
            {"original_name": "d", "classification": "unplaced"},
            {"original_name": "e", "classification": "rDNA"}]
    assert drops.scan_contigs(rows) == {"a", "d"}
    assert drops.scan_contigs(rows, {"a", "b"}) == {"a"}


def test_fusion_verdicts_ignore_drops():
    from dnadis.misjoin import fusion_check as fc
    side_a = Side("chr1A", "A", 0, "+", 100_000, 0, 500_000, 0, 500_000)
    side_b = Side("chr2A", "A", 0, "+", 100_000, 500_000, MB, 0, 500_000)
    ref = idf.JunctionCall("x", Junction("c1", 2 * MB, 1, side_a, side_b, 400_000, 600_000),
                           "misjoin", "break", "medium", [])
    drop = idf.JunctionCall("x", Junction("c1", 2 * MB, 1, side_a, side_b, 1_000_000,
                                          1_000_000, kind=HIC_DROP),
                            "misjoin", "break", "medium", [])
    row = {"assigned_ref_id": "chr1A", "partner_ref_id": "chr2A", "original_name": "c1",
           "junction_pos": "1000000"}
    assert fc.junction_for_fusion(row, [drop, ref]) is ref


# ---------------------------------------------------------------------------
# End to end: a contig whose head no reference block marks
# ---------------------------------------------------------------------------
def _rand(n, rng):
    return "".join(rng.choice("ACGT") for _ in range(n))


def _mutate(seq, rate, rng):
    s = list(seq)
    for i in range(0, len(s), int(1 / rate)):
        s[i] = {"A": "C", "C": "G", "G": "T", "T": "A"}[s[i]]
    return "".join(s)


def _write_assembly(root: Path, name: str, contigs, rows, blocks=()):
    d = root / name
    d.mkdir(parents=True)
    with gzip.open(d / f"{name}.chrs.fasta.gz", "wt") as fh:
        for c, s in contigs.items():
            fh.write(f">{c}\n{s}\n")
    cols = ["contig", "original_name", "classification", "assigned_subgenome", "query_subgenome",
            "length", "reversed"]
    with (d / f"{name}.contig_summary.tsv").open("w") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(cols)
        for r in rows:
            w.writerow([r.get(k, "") for k in cols])
    mcols = ["contig", "contig_len", "ref_id", "chrom_id", "subgenome", "strand", "chain_id",
             "qstart", "qend", "qspan_bp", "union_bp", "matches", "aln_len", "identity", "score",
             "n_segments", "gene_count_chain", "ref_start", "ref_end"]
    with (d / f"{name}.macro_blocks.tsv").open("w") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(mcols)
        for b in blocks:
            w.writerow([b.contig, b.contig_len, b.ref_id, b.ref_id, b.subgenome, b.strand, 1,
                        b.qstart, b.qend, b.qend - b.qstart, b.union_bp, b.union_bp, b.union_bp,
                        b.identity, 1, 1, 0, b.ref_start, b.ref_end])


def _write_hic_bam(path, seqs, molecules, placement, n_pairs=120_000):
    pysam = pytest.importorskip("pysam")
    mol, p1, m2, p2 = simulate_pairs(molecules, n_pairs, seed=5, mean_dist=100_000)
    names = list(seqs)
    header = {"HD": {"VN": "1.6", "SO": "queryname"},
              "SQ": [{"SN": n, "LN": seqs[n]} for n in names]}
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        for i in range(n_pairs):
            for flag, m, p in ((0x41, mol[i], p1[i]), (0x81, m2[i], p2[i])):
                s, o = placement[molecules[m][0]]
                a = pysam.AlignedSegment()
                a.query_name = f"p{i:06d}"
                a.query_sequence = "A" * 50
                a.flag = flag
                a.reference_id = names.index(s)
                a.reference_start = int(min(o + p, seqs[s] - 50))
                a.cigartuples = [(0, 50)]
                a.mapping_quality = 40
                out.write(a)


def _write_reads(path, contig, length, skip):
    pysam = pytest.importorskip("pysam")
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": contig, "LN": length}]}
    n = 20_000
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        for i, s in enumerate(range(0, length - n, 500)):
            if s < skip[1] and s + n > skip[0]:
                continue
            a = pysam.AlignedSegment()
            a.query_name, a.query_sequence = f"r{i}", "A" * n
            a.reference_id, a.reference_start, a.cigartuples = 0, s, [(0, n)]
            a.mapping_quality = 60
            out.write(a)
    pysam.index(str(path))


@pytest.mark.skipif(shutil.which("minimap2") is None, reason="minimap2 not installed")
def test_identify_proposes_and_tests_a_hic_drop(tmp_path):
    pytest.importorskip("pysam")
    rng = random.Random(3)
    head = _rand(300_000, rng)          # another chromosome's end, not in the reference
    chr1 = _rand(400_000, rng)
    chr2 = _rand(400_000, rng)
    other = _rand(1_000_000, rng)
    target = head + chr1[:300_000]
    root = tmp_path / "out"
    blocks = [_blk("ptgX", "chr1A", 300_000, 600_000, 0, 300_000, length=600_000)]
    _write_assembly(root, "tgt", {"chr1A_f1": target, "chr5A": other}, [
        {"contig": "chr1A_f1", "original_name": "ptgX", "classification": "chrom_assigned",
         "assigned_subgenome": "A", "length": len(target)},
        {"contig": "chr5A", "original_name": "ptgY", "classification": "chrom_assigned",
         "assigned_subgenome": "A", "length": len(other)}], blocks)
    for k, name in enumerate(["sisA", "sisB"]):
        s1 = _mutate(chr1, 0.01 + k * 0.002, rng)
        s2 = _mutate(chr2[:200_000] + head + chr2[200_000:], 0.01 + k * 0.002, rng)
        _write_assembly(root, name, {"chr1A": s1, "chr2A": s2}, [
            {"contig": "chr1A", "original_name": "a", "classification": "chrom_assigned",
             "assigned_subgenome": "A", "length": len(s1)},
            {"contig": "chr2A", "original_name": "b", "classification": "chrom_assigned",
             "assigned_subgenome": "A", "length": len(s2)}])
    seqs = {"ptgX": len(target), "ptgY": len(other)}
    hic_bam = tmp_path / "hic.bam"
    _write_hic_bam(hic_bam, seqs, [("head", 300_000), ("chr1", 300_000), ("other", len(other))],
                   {"head": ("ptgX", 0), "chr1": ("ptgX", 300_000), "other": ("ptgY", 0)})
    outputs = sis.discover_assemblies(root)
    inputs = idf.IdentifyInputs(targets={"tgt": outputs["tgt"]}, sisters=outputs,
                                hic={"tgt": mh.HicInputs(bam=hic_bam)})
    params = idf.IdentifyParams()
    params.sisters.min_extend = 20_000
    params.sisters.flank = 150_000
    calls = idf.identify(inputs, tmp_path / "work", params, threads=2)["tgt"]
    assert [jc.junction.junction_id for jc in calls] == ["ptgX:h1"]
    jc = calls[0]
    assert jc.junction.kind == HIC_DROP
    assert jc.junction.left.ref_id == "" and jc.junction.right.ref_id == "chr1A"
    assert jc.call == "misjoin" and abs(jc.breaks[0].pos - 300_000) <= 10_000
    # sisters and Hi-C, but no reads: reviewed
    assert (jc.action, jc.confidence) == ("review", "low")
    assert drops.FLAG in jc.flags and drops.FLAG_UNCONFIRMED in jc.flags
    assert "hic_contradicts" not in jc.flags
    rows = idf.call_rows(jc)
    assert rows[0]["junction_type"] == HIC_DROP and rows[0]["left_ref"] == ""
    assert rows[0]["hic_verdict"] == "contradicts"
    assert "Hi-C cis contacts drop" in rows[0]["evidence"]
    joins = list(csv.DictReader((root / "tgt" / "tgt.hic_joins.tsv").open(), delimiter="\t"))
    assert [(r["kind"], r["junction_id"]) for r in joins] == [(HIC_DROP, "ptgX:h1")]
    assert joins[0]["action"] == "review"          # the final call, after the precaution

    # reads absent where a real join would have them: broken, high
    bam = tmp_path / "reads.bam"
    _write_reads(bam, "ptgX", len(target), (295_000, 305_000))
    inputs.bams = {"tgt": bam}
    jc = idf.identify(inputs, tmp_path / "work", params, threads=2)["tgt"][0]
    assert (jc.action, jc.confidence) == ("break", "high")
    assert "reads_absent" in jc.flags

    # turned off: no candidate
    params.hic_candidates = False
    assert idf.identify(inputs, tmp_path / "work", params, threads=2)["tgt"] == []
