"""Tests for ``dnadis.hic.agp``: reading, composition, lifting, joins, curator edits."""
from __future__ import annotations

import numpy as np
import pytest

from dnadis.hic import agp as ag


def write_agp(path, rows):
    """rows: (obj, beg, end, 'W', comp, cbeg, cend, strand) or (obj, beg, end, 'U', length)."""
    lines = []
    n = {}
    for r in rows:
        obj = r[0]
        n[obj] = n.get(obj, 0) + 1
        if r[3] == "W":
            lines.append("\t".join(map(str, [obj, r[1], r[2], n[obj], "W", r[4], r[5], r[6], r[7]])))
        else:
            lines.append("\t".join(map(str, [obj, r[1], r[2], n[obj], "U", r[4], "scaffold", "yes",
                                             "proximity_ligation"])))
    path.write_text("\n".join(lines) + "\n")
    return path


@pytest.fixture
def yahs(tmp_path):
    # contigs: c1 1000, c2 500, c3 800, c4 300
    # scaffold_1 = c1+ gap c2- gap c3+ ; scaffold_2 = c4+
    return ag.read_agp(write_agp(tmp_path / "yahs.agp", [
        ("scaffold_1", 1, 1000, "W", "c1", 1, 1000, "+"),
        ("scaffold_1", 1001, 1100, "U", 100),
        ("scaffold_1", 1101, 1600, "W", "c2", 1, 500, "-"),
        ("scaffold_1", 1601, 1700, "U", 100),
        ("scaffold_1", 1701, 2500, "W", "c3", 1, 800, "+"),
        ("scaffold_2", 1, 300, "W", "c4", 1, 300, "+"),
    ]))


def test_read_agp_converts_coordinates(yahs):
    parts = yahs.objects["scaffold_1"]
    assert parts[0] == ag.Seg(0, 1000, "c1", 0, 1000, "+")
    assert isinstance(parts[1], ag.Gap) and (parts[1].start, parts[1].end) == (1000, 1100)
    assert yahs.lengths() == {"scaffold_1": 2500, "scaffold_2": 300}
    assert len(yahs.sha1) == 40


def test_read_agp_refuses_overlap(tmp_path):
    p = write_agp(tmp_path / "bad.agp", [("s", 1, 100, "W", "c", 1, 100, "+"),
                                          ("s", 90, 200, "W", "d", 1, 111, "+")])
    with pytest.raises(ValueError, match="does not follow"):
        ag.read_agp(p)


def test_check_lengths(yahs):
    ag.check_lengths(yahs, {"scaffold_1": 2500, "scaffold_2": 300}, "--assembly-agp")
    with pytest.raises(ValueError, match="other length"):
        ag.check_lengths(yahs, {"scaffold_1": 2400, "scaffold_2": 300}, "--assembly-agp")


def test_resolve_through_reversed_piece(tmp_path, yahs):
    # curated chr1 = scaffold_1[1001..2500] reversed, then scaffold_2
    cur = ag.read_agp(write_agp(tmp_path / "cur.agp", [
        ("chr1", 1, 1500, "W", "scaffold_1", 1001, 2500, "-"),
        ("chr1", 1501, 1700, "U", 200),
        ("chr1", 1701, 2000, "W", "scaffold_2", 1, 300, "+"),
    ]))
    r = ag.resolve(cur, [yahs])["chr1"]
    segs = [p for p in r if isinstance(p, ag.Seg)]
    assert segs[0] == ag.Seg(0, 800, "c3", 0, 800, "-")
    assert segs[1] == ag.Seg(900, 1400, "c2", 0, 500, "+")
    assert segs[2] == ag.Seg(1700, 2000, "c4", 0, 300, "+")
    # the leading gap piece of scaffold_1 (1000-1100) ends the object range
    gaps = [p for p in r if isinstance(p, ag.Gap)]
    assert (gaps[0].start, gaps[0].end) == (800, 900)


def test_resolve_stops_at_named_leaves(tmp_path, yahs):
    cur = ag.read_agp(write_agp(tmp_path / "cur.agp", [
        ("chr1", 1, 2500, "W", "scaffold_1", 1, 2500, "+")]))
    r = ag.resolve(cur, [yahs], stop={"scaffold_1"})
    assert r["chr1"] == [ag.Seg(0, 2500, "scaffold_1", 0, 2500, "+")]


def test_merge_contiguous_pieces(tmp_path, yahs):
    # a curated object made of two abutting pieces of one contig
    cur = ag.read_agp(write_agp(tmp_path / "cur.agp", [
        ("chr1", 1, 400, "W", "scaffold_1", 1, 400, "+"),
        ("chr1", 401, 1000, "W", "scaffold_1", 401, 1000, "+"),
    ]))
    r = ag.resolve(cur, [yahs])["chr1"]
    assert r == [ag.Seg(0, 1000, "c1", 0, 1000, "+")]


def test_lift_vectorized(yahs):
    refs = {"c1": 1000, "c2": 500, "c3": 800, "c4": 300, "cX": 50}
    lift = ag.Lift(refs, ["scaffold_1", "scaffold_2"], ag.resolve(yahs, [], stop=set(refs)))
    ref_ids = np.array([0, 1, 1, 2, 3, 4])
    pos = np.array([10, 0, 499, 5, 299, 1])
    obj, opos = lift.lift(ref_ids, pos)
    assert obj.tolist() == [0, 0, 0, 0, 1, -1]
    # c2 is reversed at 1100-1600: c2:0 -> 1599, c2:499 -> 1100
    assert opos.tolist() == [10, 1599, 1100, 1705, 299, -1]


def test_lift_identity():
    lift = ag.Lift({"a": 100, "b": 50}, ["b", "a"])
    obj, opos = lift.lift(np.array([0, 1]), np.array([5, 7]))
    assert obj.tolist() == [1, 0] and opos.tolist() == [5, 7]


def test_resolve_object_named_like_its_component(tmp_path, yahs):
    # pretext-to-asm keeps the YaHS name of a scaffold the curator left alone
    cur = ag.read_agp(write_agp(tmp_path / "cur.agp", [
        ("chr1", 1, 2500, "W", "scaffold_1", 1, 2500, "+"),
        ("scaffold_2", 1, 300, "W", "scaffold_2", 1, 300, "-"),
    ]))
    r = ag.resolve(cur, [yahs])
    assert r["scaffold_2"] == [ag.Seg(0, 300, "c4", 0, 300, "-")]
    assert [p.comp for p in r["chr1"] if isinstance(p, ag.Seg)] == ["c1", "c2", "c3"]


def test_resolve_still_refuses_a_real_cycle(tmp_path):
    a = ag.read_agp(write_agp(tmp_path / "a.agp", [("x", 1, 10, "W", "y", 1, 10, "+")]))
    b = ag.read_agp(write_agp(tmp_path / "b.agp", [("y", 1, 10, "W", "x", 1, 10, "+"),
                                                    ("x", 1, 10, "W", "y", 1, 10, "+")]))
    with pytest.raises(ValueError, match="cycle"):
        ag.resolve(a, [b])


def test_lift_identity_skips_references_of_another_length():
    # a same-named reference longer than its object would spill into the next
    lift = ag.Lift({"a": 150, "b": 50}, ["a", "b"], lengths={"a": 100, "b": 50})
    o, p = lift.lift(np.array([0, 1]), np.array([120, 10]))
    assert o.tolist() == [-1, 1] and p.tolist() == [-1, 10]
    assert lift.covered == ["b"]


def test_lift_beyond_reference_length(yahs):
    with pytest.raises(ValueError, match="beyond its length"):
        ag.Lift({"c1": 900, "c2": 500, "c3": 800, "c4": 300}, ["scaffold_1"],
                ag.resolve(yahs, [], stop={"c1", "c2", "c3", "c4"}))


def test_joins_carry_gaps_and_ends(yahs):
    js = ag.joins(ag.resolve(yahs))
    assert len(js) == 2
    j = js[0]
    assert (j.obj, j.start, j.end) == ("scaffold_1", 1000, 1100)
    assert j.left == ("c1", 1000, "3") and j.right == ("c2", 500, "3")
    assert j.evidence == "proximity_ligation" and j.gap_type == "scaffold"


def test_curator_edits(tmp_path, yahs):
    # curated: chr1 = scaffold_1[1..1000] (c1) + scaffold_2 (c4)   -> curator join c1|c4,
    #                 curator break of c1|c2
    #          chr2 = scaffold_1[1101..2000] (c2 and the first 300 bp of c3)
    #          chr3 = scaffold_1[2001..2500] (the rest of c3)      -> cut inside c3
    cur = ag.read_agp(write_agp(tmp_path / "cur.agp", [
        ("chr1", 1, 1000, "W", "scaffold_1", 1, 1000, "+"),
        ("chr1", 1001, 1200, "U", 200),
        ("chr1", 1201, 1500, "W", "scaffold_2", 1, 300, "+"),
        ("chr2", 1, 900, "W", "scaffold_1", 1101, 2000, "+"),
        ("chr3", 1, 500, "W", "scaffold_1", 2001, 2500, "+"),
    ]))
    edits = ag.curator_edits(ag.resolve(cur, [yahs]), ag.resolve(yahs), tol=20)
    kinds = sorted((e.kind, e.snapped) for e in edits)
    assert kinds == [("curator_break", "baseline_join"), ("curator_break", "inside_segment"),
                     ("curator_join", "")]
    join = next(e for e in edits if e.kind == "curator_join")
    assert (join.obj, join.start, join.end) == ("chr1", 1000, 1200)
    assert ag.curator_join_ranges(edits) == {"chr1": [(1000, 1200)]}
    cut = next(e for e in edits if e.snapped == "inside_segment")
    assert sorted(cut.where) == [("chr2", 900), ("chr3", 0)]
    brk = next(e for e in edits if e.snapped == "baseline_join")
    assert ("chr1", 1000) in brk.where and ("chr2", 0) in brk.where
    ag.write_edits(edits, tmp_path / "edits.tsv")
    assert len((tmp_path / "edits.tsv").read_text().splitlines()) == 4


def test_no_edits_against_itself(yahs):
    r = ag.resolve(yahs)
    assert ag.curator_edits(r, r, tol=0) == []


def test_curator_tolerance(tmp_path, yahs):
    # a cut 15 bp into c3, beside the c2|c3 gap: snapped to that baseline join
    # within tol, a cut inside c3 without it
    cur = ag.read_agp(write_agp(tmp_path / "cur.agp", [
        ("chr1", 1, 1715, "W", "scaffold_1", 1, 1715, "+"),
        ("chr2", 1, 785, "W", "scaffold_1", 1716, 2500, "+"),
    ]))
    r = ag.resolve(cur, [yahs])
    edits = ag.curator_edits(r, ag.resolve(yahs), tol=20)
    assert [(e.kind, e.snapped) for e in edits] == [("curator_break", "baseline_join")]
    assert ("chr1", 1715) in edits[0].where
    edits = ag.curator_edits(r, ag.resolve(yahs), tol=0)
    assert [(e.kind, e.snapped) for e in edits] == [("curator_break", "inside_segment")]
    assert sorted(edits[0].where) == [("chr1", 1715), ("chr2", 0)]
