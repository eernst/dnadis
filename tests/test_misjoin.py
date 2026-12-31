"""Tests for ``dnadis misjoin`` (junctions, sister evidence, calls, breaking)."""
from __future__ import annotations

import csv
import gzip
import random
import re
import shutil
from dataclasses import replace
from pathlib import Path

import pytest

from dnadis.misjoin import breaker
from dnadis.misjoin import identify as idf
from dnadis.misjoin import reads as rd
from dnadis.misjoin import sisters as sis
from dnadis.misjoin.junctions import (
    COPY_SWITCH,
    Block,
    Junction,
    Side,
    build_runs,
    chromosome_number,
    find_junctions,
    find_partners,
    read_macro_blocks,
)

MB_COLS = [
    "contig", "contig_len", "ref_id", "chrom_id", "subgenome", "strand", "chain_id",
    "qstart", "qend", "qspan_bp", "union_bp", "matches", "aln_len", "identity", "score",
    "n_segments", "gene_count_chain", "ref_start", "ref_end",
]


def blk(contig, ref, strand, q0, q1, r0, r1, union=None, length=10_000_000, sg="A", ident=None):
    return Block(contig, length, ref, sg, strand, q0, q1, r0, r1,
                 union if union is not None else q1 - q0, ident)


def write_macro_blocks(path: Path, blocks):
    with path.open("w") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(MB_COLS)
        for b in blocks:
            w.writerow([b.contig, b.contig_len, b.ref_id, b.ref_id[:-1], b.subgenome, b.strand, 1,
                        b.qstart, b.qend, b.qend - b.qstart, b.union_bp, 0, 0,
                        b.identity if b.identity is not None else 0.9, 0, 1, 0,
                        b.ref_start, b.ref_end])


# ---------------------------------------------------------------------------
# Junctions
# ---------------------------------------------------------------------------
def test_switch_gives_one_junction_with_reference_positions():
    blocks = [
        blk("c1", "chr10A", "-", 0, 1_000_000, 6_000_000, 7_000_000),
        blk("c1", "chr10A", "+", 1_100_000, 1_400_000, 4_700_000, 5_000_000),
        blk("c1", "chr15A", "-", 1_600_000, 2_000_000, 8_400_000, 8_800_000),
        blk("c1", "chr15A", "+", 2_100_000, 3_000_000, 9_000_000, 9_900_000),
    ]
    js = find_junctions({"c1": blocks})
    assert len(js) == 1
    j = js[0]
    assert (j.start, j.end) == (1_400_000, 1_600_000)
    assert j.left.ref_id == "chr10A" and j.right.ref_id == "chr15A"
    # + block ending at the junction: its ref_end; - block starting there: its ref_end
    assert j.left.ref_pos == 5_000_000 and j.left.strand == "+"
    assert j.right.ref_pos == 8_800_000 and j.right.strand == "-"
    assert j.left.aligned_bp == 1_300_000
    assert (j.left.qstart, j.right.qend) == (0, 3_000_000)
    assert j.junction_id == "c1:j1"


def test_small_foreign_blocks_do_not_split_a_run():
    blocks = [
        blk("c1", "chr1A", "+", 0, 500_000, 0, 500_000),
        blk("c1", "chr13A", "-", 520_000, 530_000, 1_260_000, 1_270_000),   # repeat copy
        blk("c1", "chr7T", "+", 540_000, 570_000, 3_000_000, 3_030_000),     # < min_side_bp
        blk("c1", "chr1A", "+", 600_000, 1_200_000, 600_000, 1_200_000),
    ]
    runs = build_runs(blocks, min_block_bp=10_000, min_side_bp=50_000)
    assert [r.ref_id for r in runs] == ["chr1A"]
    assert find_junctions({"c1": blocks}) == []


def test_short_side_below_min_side_bp_is_not_a_junction():
    blocks = [
        blk("c1", "chr5A", "+", 0, 2_600_000, 18_000_000, 20_600_000),
        blk("c1", "chr11A", "+", 2_700_000, 2_740_000, 700_000, 740_000),
    ]
    assert find_junctions({"c1": blocks}, min_side_bp=50_000) == []
    assert len(find_junctions({"c1": blocks}, min_side_bp=30_000)) == 1


def test_repeat_array_piled_onto_one_reference_locus_is_flagged():
    # a 540 kb array inside a chr2A contig: two blocks, 63 kb aligned, on
    # 28.6 kb of chr9A (copies of one short reference repeat), density 0.12
    blocks = [
        blk("c1", "chr2A", "+", 0, 2_000_000, 1_000_000, 3_000_000),
        blk("c1", "chr9A", "+", 2_050_000, 2_400_000, 4_000_000, 4_028_600, union=42_000),
        blk("c1", "chr9A", "-", 2_400_000, 2_590_000, 4_005_000, 4_020_000, union=21_000),
        blk("c1", "chr2A", "+", 2_640_000, 4_000_000, 3_640_000, 5_000_000),
    ]
    js = find_junctions({"c1": blocks})
    assert [(j.left.ref_id, j.right.ref_id) for j in js] == [("chr2A", "chr9A"), ("chr9A", "chr2A")]
    assert [(j.left.piled, j.right.piled) for j in js] == [(False, True), (True, False)]
    assert not any(j.left.piled or j.right.piled
                   for j in find_junctions({"c1": blocks}, ref_span_gate=False))
    # a segment of chr9A inserted there covers as much reference as contig
    real = blocks[:1] + [
        blk("c1", "chr9A", "+", 2_050_000, 2_400_000, 4_000_000, 4_350_000, union=42_000),
        blk("c1", "chr9A", "+", 2_400_000, 2_590_000, 4_350_000, 4_540_000, union=21_000),
    ] + blocks[3:]
    js = find_junctions({"c1": real})
    assert [(j.left.ref_id, j.right.ref_id) for j in js] == [("chr2A", "chr9A"), ("chr9A", "chr2A")]
    assert not any(j.left.piled or j.right.piled for j in js)
    # two chains over the same contig stretch on one 60 kb locus: the
    # reference covers 0.6 of the contig span but less than half the
    # aligned bp (copies stacked on one locus)
    stacked = blocks[:1] + [
        blk("c1", "chr9A", "+", 2_050_000, 2_150_000, 4_000_000, 4_060_000, union=90_000),
        blk("c1", "chr9A", "-", 2_050_000, 2_150_000, 4_000_000, 4_060_000, union=90_000),
    ] + blocks[3:]
    assert all(j.left.piled or j.right.piled for j in find_junctions({"c1": stacked}))
    assert not any(j.left.piled or j.right.piled
                   for j in find_junctions({"c1": stacked[:2] + stacked[3:]}))
    (end,) = find_junctions({"c1": blocks[:3]})
    assert end.right.piled and not end.left.piled
    j = _junction()
    jc = idf.decide("asm", j, _units(["contradicts"] * 4), idf.IdentifyParams(), [])
    assert (jc.call, jc.action) == ("misjoin", "break")
    j.right.piled = True
    jc = idf.decide("asm", j, _units(["contradicts"] * 4), idf.IdentifyParams(), [])
    assert (jc.call, jc.action, jc.confidence) == ("misjoin", "review", "low")
    assert "piled_side" in jc.flags
    # a scaffold gap at the junction keeps the break when gap breaks are asked for
    jc = idf.decide("asm", j, _units(["contradicts"] * 4),
                    idf.IdentifyParams(break_scaffold_gaps=True), gaps=[(2_950_100, 2_950_200)])
    assert (jc.call, jc.action) == ("misjoin", "break") and jc.confidence != "low"
    assert {"piled_side", "scaffold_gap"} <= set(jc.flags)


def test_insertion_gives_two_junctions():
    blocks = [
        blk("c1", "chr16A", "-", 0, 800_000, 5_900_000, 6_700_000),
        blk("c1", "chr14A", "+", 900_000, 980_000, 7_600_000, 7_680_000),
        blk("c1", "chr16A", "+", 1_100_000, 2_000_000, 5_000_000, 5_900_000),
    ]
    js = find_junctions({"c1": blocks})
    assert [(j.left.ref_id, j.right.ref_id) for j in js] == [("chr16A", "chr14A"), ("chr14A", "chr16A")]
    assert [j.index for j in js] == [1, 2]


def test_reciprocal_partners():
    a = [blk("a", "chr15A", "-", 0, 2_400_000, 2_000_000, 4_400_000),
         blk("a", "chr14A", "-", 2_500_000, 8_000_000, 5_000_000, 12_570_000)]
    b = [blk("b", "chr15A", "+", 0, 600_000, 1_380_000, 1_980_000),
         blk("b", "chr14A", "+", 700_000, 1_000_000, 13_030_000, 13_330_000)]
    c = [blk("c", "chr15A", "+", 0, 600_000, 9_000_000, 9_600_000),
         blk("c", "chr14A", "+", 700_000, 1_000_000, 1_000_000, 1_300_000)]
    js = find_junctions({"a": a, "b": b, "c": c})
    p = find_partners(js, max_ref_dist=1_000_000)
    assert p == {"a:j1": "b:j1", "b:j1": "a:j1"}


def test_organelle_blocks_are_ignored(tmp_path):
    path = tmp_path / "x.macro_blocks.tsv"
    write_macro_blocks(path, [
        blk("c1", "chrC", "+", 0, 76_000, 100_000, 176_000),
        blk("c1", "chr8P", "+", 80_000, 150_000, 20_000_000, 20_070_000, sg="P"),
    ])
    blocks = read_macro_blocks(path)
    assert [b.ref_id for b in blocks["c1"]] == ["chr8P"]
    assert find_junctions(blocks) == []


def test_unplaced_scaffold_blocks_are_transparent(tmp_path):
    from dnadis.misjoin.junctions import read_reference_lengths
    ref = tmp_path / "reference"
    ref.mkdir()
    (ref / "reference.ref_lengths.tsv").write_text(
        "ref_id\tchrom_id\tsubgenome\tref_len\tkind\n"
        "chr1A\tchr1\tA\t30000000\tnuclear\n"
        "chr2A\tchr2\tA\t30000000\tnuclear\n"
        "scaf_47\tscaf_47\tNA\t2000000\tother\n"
        "scaf_59\tscaf_59\tNA\t2000000\tother\n")
    lengths, nuclear = read_reference_lengths(tmp_path)
    assert nuclear == {"chr1A", "chr2A"} and lengths["scaf_47"] == 2_000_000
    path = tmp_path / "x.macro_blocks.tsv"
    write_macro_blocks(path, [
        blk("c1", "chr1A", "+", 0, 1_000_000, 0, 1_000_000),
        blk("c1", "scaf_47", "+", 1_000_000, 1_400_000, 0, 400_000),     # knob array
        blk("c1", "scaf_59", "-", 1_400_000, 1_800_000, 0, 400_000),
        blk("c1", "chr1A", "+", 1_800_000, 3_000_000, 1_100_000, 2_300_000),
        blk("c1", "scaf_59", "+", 3_000_000, 3_300_000, 500_000, 800_000),
        blk("c1", "chr2A", "+", 3_300_000, 4_500_000, 5_000_000, 6_200_000),
    ])
    js = find_junctions(read_macro_blocks(path, nuclear))
    assert [(j.left.ref_id, j.right.ref_id) for j in js] == [("chr1A", "chr2A")]
    assert (js[0].start, js[0].end) == (3_000_000, 3_300_000)
    # without the kind column every non-organelle block counts
    assert len(find_junctions(read_macro_blocks(path))) == 5


def test_chromosome_number():
    assert chromosome_number("chr05A") == "5"
    assert chromosome_number("Chr12_P") == "12"
    assert chromosome_number("chrUn") is None


# ---------------------------------------------------------------------------
# Copy switches
# ---------------------------------------------------------------------------
MB = 1_000_000
COPY = dict(min_repeat_bp=3 * MB, min_copy_bp=500_000)


def _copy_contig(contig="c1", strand="+", ref="chr3A", length=46 * MB):
    """Two copies of one chromosome joined: 0-27 Mb of the contig aligns to
    the reference 0.3-23.8 Mb, then 28.2 Mb to the end to 7.0-25.4 Mb again,
    in blocks with gaps, an inverted block, a nested block and stray repeat
    hits elsewhere on the chromosome.  With *strand* ``-`` the contig is
    reversed."""
    def b(q0, q1, r0, r1, ident, st="+"):
        if strand == "-":
            q0, q1, st = length - q1, length - q0, "-" if st == "+" else "+"
        return blk(contig, ref, st, q0, q1, r0, r1, length=length, ident=ident)
    left = [b(q, q + 2 * MB, 300_000 + q * 87 // 100, 300_000 + (q + 2 * MB) * 87 // 100, 0.89)
            for q in range(0, 27 * MB, 2_500_000)]
    right = [b(q, q + 2 * MB, 7 * MB + (q - 28_200_000) * 108 // 100,
               7 * MB + (q + 2 * MB - 28_200_000) * 108 // 100, 0.94)
             for q in range(28_200_000, 45 * MB, 2_500_000)]
    extra = [
        b(10_100_000, 10_300_000, 9_000_000, 9_200_000, 0.88, st="-"),     # inversion
        b(5_200_000, 5_300_000, 4_800_000, 4_900_000, 0.90),               # nested
        b(14_000_000, 14_060_000, 20 * MB, 20_060_000, 0.95),             # stray repeat hits
        b(40_000_000, 40_050_000, 1 * MB, 1_050_000, 0.95),
    ]
    return sorted(left + right + extra, key=lambda x: x.sort_key)


@pytest.mark.parametrize("strand", ["+", "-"])
def test_copy_switch_where_a_reference_stretch_repeats(strand):
    blocks = _copy_contig(strand=strand)
    assert find_junctions({"c1": blocks}) == []          # off by default
    (j,) = find_junctions({"c1": blocks}, **COPY)
    assert j.kind == COPY_SWITCH
    assert j.left.ref_id == j.right.ref_id == "chr3A"
    assert (j.repeat.ref_start, j.repeat.ref_end) == (7 * MB, 23_790_000)
    assert 10 * MB <= j.repeat.bp <= 16 * MB
    first, second = (j.left, j.right) if strand == "+" else (j.right, j.left)
    assert round(first.identity, 2) == 0.89 and round(second.identity, 2) == 0.94
    assert (first.ref_pos, second.ref_pos) == (23_790_000, 7 * MB)
    # the stray hits and the inverted block stay in their copy's run
    if strand == "+":
        assert (j.start, j.end) == (27 * MB, 28_200_000)
        assert (j.left.qstart, j.right.qend) == (0, 45_200_000)
    else:
        assert (j.start, j.end) == (46 * MB - 28_200_000, 19 * MB)
        assert (j.left.qstart, j.right.qend) == (800_000, 46 * MB)


def test_copy_switch_between_chromosome_switches():
    blocks = _copy_contig(length=50 * MB) + [
        blk("c1", "chr9A", "+", 46 * MB, 50 * MB, 2 * MB, 6 * MB, length=50 * MB)]
    j1, j2 = find_junctions({"c1": blocks}, **COPY)
    assert (j1.kind, j1.index, j2.kind, j2.index) == (COPY_SWITCH, 1, "chromosome_switch", 2)
    assert j2.left.qstart == j1.right.qstart and j2.repeat is None


def _tandem(dup_bp, density=1.0):
    """A chromosome with a stretch of *dup_bp* repeated in tandem; with
    *density* < 1 the second pass aligns over only that share of it."""
    blocks = [blk("c1", "chr3A", "+", q, q + MB, q, q + MB) for q in range(0, 20 * MB, MB)]
    step = int(MB / density)
    second = [blk("c1", "chr3A", "+", 20 * MB + i * MB, 21 * MB + i * MB,
                  20 * MB - dup_bp + i * step, 21 * MB - dup_bp + i * step)
              for i in range(dup_bp // step)]
    rest = len(second)
    tail = [blk("c1", "chr3A", "+", (20 + rest + k) * MB, (21 + rest + k) * MB,
                (20 + k) * MB, (21 + k) * MB) for k in range(10)]
    return blocks + second + tail


def test_tandem_duplication_shorter_than_the_threshold_is_not_a_copy_switch():
    assert find_junctions({"c1": _tandem(2 * MB)}, **COPY) == []
    (j,) = find_junctions({"c1": _tandem(4 * MB)}, **COPY)
    assert j.kind == COPY_SWITCH and j.repeat.bp == 4 * MB


def test_scattered_shared_reference_is_not_a_copy_switch():
    # segmental duplications around a centromere: the second pass shares
    # 4 Mb with the first, spread over 16 Mb
    assert find_junctions({"c1": _tandem(16 * MB, density=0.25)}, **COPY) == []


def test_inversion_and_moved_segment_are_not_copy_switches():
    inv = [blk("c1", "chr3A", "+", 0, 10 * MB, 0, 10 * MB),
           blk("c1", "chr3A", "-", 10 * MB, 18 * MB, 10 * MB, 18 * MB),
           blk("c1", "chr3A", "+", 18 * MB, 30 * MB, 18 * MB, 30 * MB)]
    assert find_junctions({"c1": inv}, **COPY) == []
    # ref order A B C D, contig A C B D: the reference runs back, nothing repeats
    moved = [blk("c1", "chr3A", "+", 0, 5 * MB, 0, 5 * MB),
             blk("c1", "chr3A", "+", 5 * MB, 10 * MB, 10 * MB, 15 * MB),
             blk("c1", "chr3A", "+", 10 * MB, 15 * MB, 5 * MB, 10 * MB),
             blk("c1", "chr3A", "+", 15 * MB, 20 * MB, 15 * MB, 20 * MB)]
    assert find_junctions({"c1": moved}, **COPY) == []


def test_small_copy_side_is_not_a_copy_switch():
    blocks = [blk("c1", "chr3A", "+", 0, 20 * MB, 0, 20 * MB),
              blk("c1", "chr3A", "+", 20 * MB, 20_400_000, 5 * MB, 5_400_000)]
    assert find_junctions({"c1": blocks}, **COPY) == []
    blocks[1] = blk("c1", "chr3A", "+", 20 * MB, 24 * MB, 5 * MB, 9 * MB)
    (j,) = find_junctions({"c1": blocks}, **COPY)
    assert j.repeat.bp == 4 * MB


def test_copy_switch_partners_and_homeolog_flag():
    a = _copy_contig("a")
    b = [blk("b", "chr3A", "+", 0, 7 * MB, 0, 7 * MB),
         blk("b", "chr3A", "+", 7_200_000, 25 * MB, 24_700_000, 26 * MB)]
    js = find_junctions({"a": a}, **COPY)
    assert len(js) == 1 and not idf.is_homeolog_switch(js[0])
    # the other product of the switch lacks 7-24.7 Mb: no copy switch, no partner
    assert find_partners(js + find_junctions({"b": b}, **COPY)) == {}
    # copies of one switch (a duplicate contig, here reversed) are not partners
    c = _copy_contig("c", strand="-")
    assert find_partners(js + find_junctions({"c": c}, **COPY)) == {}


def test_copy_switch_across_a_short_run_of_another_chromosome():
    # 0.3 Mb between the copies aligns to another chromosome
    blocks = _copy_contig() + [blk("c1", "chr9A", "+", 27_400_000, 27_700_000, 5 * MB, 5_300_000)]
    j1, j2 = find_junctions({"c1": blocks}, **COPY)
    assert [j.kind for j in (j1, j2)] == ["chromosome_switch"] * 2
    (j,) = find_junctions({"c1": blocks}, **COPY, max_bridge_bp=2 * MB)
    assert j.kind == COPY_SWITCH and (j.start, j.end) == (27 * MB, 28_200_000)
    assert (j.repeat.ref_start, j.repeat.ref_end) == (7 * MB, 23_790_000)
    # an insert within one copy stays two chromosome switches
    one = [blk("c1", "chr3A", "+", q, q + MB, q, q + MB) for q in range(0, 20 * MB, MB)
           if q != 10 * MB] + [blk("c1", "chr9A", "+", 10_200_000, 10_500_000, 5 * MB, 5_300_000)]
    assert [j.kind for j in find_junctions({"c1": one}, **COPY, max_bridge_bp=2 * MB)] == [
        "chromosome_switch"] * 2


def test_copy_switch_sides_end_where_the_copies_do():
    # an inverted block and a stray hit at the end of the first copy
    blocks = sorted(_copy_contig() + [
        blk("c1", "chr3A", "-", 26_900_000, 27_000_000, 15 * MB, 15_100_000),
        blk("c1", "chr3A", "+", 27_000_000, 27_080_000, 2 * MB, 2_080_000),
    ], key=lambda x: x.sort_key)
    (j,) = find_junctions({"c1": blocks}, **COPY)
    assert j.kind == COPY_SWITCH and j.left.qend == 27_080_000
    assert (j.left.ref_pos, j.left.strand) == (23_790_000, "+")
    assert (j.right.ref_pos, j.right.strand) == (7 * MB, "+")


def test_copy_switch_after_a_bridged_one_keeps_each_repeat():
    # copy 1, a short run of another chromosome, copy 2, then copy 3
    blocks = _copy_contig() + [
        blk("c1", "chr9A", "+", 27_400_000, 27_700_000, 5 * MB, 5_300_000),
        blk("c1", "chr3A", "+", 46 * MB, 56 * MB, 10 * MB, 20 * MB, length=70 * MB),
    ]
    js = find_junctions({"c1": sorted(blocks, key=lambda x: x.sort_key)}, **COPY,
                        max_bridge_bp=2 * MB)
    assert [j.kind for j in js] == [COPY_SWITCH] * 2
    assert (js[0].repeat.ref_start, js[0].repeat.ref_end) == (7 * MB, 23_790_000)
    assert (js[1].repeat.ref_start, js[1].repeat.ref_end) == (10 * MB, 19_960_000)
    # a run between the copies that reaches past the second copy is not bridged
    long = blocks + [blk("c1", "chr9A", "+", 28 * MB, 60 * MB, 30 * MB, 62 * MB,
                         length=70 * MB)]
    kinds = [j.kind for j in find_junctions(
        {"c1": sorted(long, key=lambda x: x.sort_key)}, **COPY, max_bridge_bp=2 * MB)]
    assert "chromosome_switch" in kinds


def test_copy_segment_between_copy_switches_is_not_a_short_insert():
    a = _call("c", 1, "chr1A", "chr1A", (0, 2_000_000), (2_010_000, 2_200_000))
    b = _call("c", 2, "chr1A", "chr1A", (2_010_000, 2_200_000), (2_210_000, 5_000_000))
    a.junction.kind = b.junction.kind = COPY_SWITCH
    idf.mark_short_inserts([a, b], 300_000)
    assert [(x.call, x.action) for x in (a, b)] == [("misjoin", "break")] * 2
    assert not any("short_insert" in x.flags for x in (a, b))


def test_copy_repeat_must_exceed_the_carry_tolerance():
    p = idf.IdentifyParams(min_copy_repeat_bp=150_000)
    with pytest.raises(ValueError, match="copy-switch repeat"):
        idf.check_params(p)
    idf.check_params(idf.IdentifyParams(min_copy_repeat_bp=0))


def test_read_macro_blocks_keeps_identity(tmp_path):
    path = tmp_path / "mb.tsv"
    write_macro_blocks(path, [blk("c1", "chr3A", "+", 0, 100, 0, 100, ident=0.93)])
    (b,) = read_macro_blocks(path)["c1"]
    assert b.identity == pytest.approx(0.93)


def _copy_junction():
    blocks = [blk("q", "chr3A", "+", 0, 6 * MB, 0, 6 * MB, length=10 * MB, ident=0.95),
              blk("q", "chr3A", "+", 6 * MB, 10 * MB, 2 * MB, 6 * MB, length=10 * MB, ident=0.97)]
    (j,) = find_junctions({"q": blocks}, **COPY)
    return j


def test_sister_with_one_copy_contradicts_a_copy_switch():
    j = _copy_junction()
    assert j.kind == COPY_SWITCH and (j.start, j.end) == (6 * MB, 6 * MB)
    # one sister chromosome: the left flank ends at 6 Mb of it, the right
    # flank starts at 2 Mb of it, on the same contig
    hits = [hit(5_700_000, 6_000_000, "s3", 5_700_000, 6_000_000, 9 * MB),
            hit(6_000_000, 6_300_000, "s3", 2_000_000, 2_300_000, 9 * MB)]
    ev = sis.evaluate_unit(j, hits, "sisA", {"s3"}, P)
    assert ev.status == "contradicts"
    assert ev.left_continues and ev.right_continues
    assert (ev.x_left, ev.x_right) == (6 * MB, 6 * MB)
    # a sister with the same duplication carries it
    dup = [hit(5_700_000, 6_300_000, "s3", 9_700_000, 10_300_000, 14 * MB)]
    assert sis.evaluate_unit(j, dup, "sisB", {"s3"}, P).status == "carries"


def _copy_units(spec, sources=None):
    out = []
    for asm, unit, li, ri in spec:
        src = (sources or {}).get(asm, asm)
        out.append(sis.UnitEvidence(unit, "contradicts", "x", "y", 6 * MB, 6 * MB, True, True,
                                    identity=0.99, source=src + unit[len(asm):], assembly=asm,
                                    assembly_source=src, left_identity=li, right_identity=ri))
    return out


def test_copy_placement_from_sisters_with_separate_copies():
    units = _copy_units([
        ("hyb", "hyb_s1", 0.998, 0.962), ("hyb", "hyb_s2", 0.961, 0.997),   # different copies
        ("dip", "dip", 0.97, 0.99),                                         # one unit: no say
        ("tie", "tie_s1", 0.990, 0.990), ("tie", "tie_s2", 0.988, 0.970),   # left too close
        ("one", "one_s1", 0.998, 0.997), ("one", "one_s2", 0.960, 0.961),   # one copy
        # each flank aligned to its closest copy only (no secondary alignments)
        ("pri", "pri_s1", 0.998, None), ("pri", "pri_s2", None, 0.997),
        ("gap", "gap_s1", 0.998, None), ("gap", "gap_s2", None, None),
    ])
    assert sis.copy_placement(units, 0.005) == {
        "hyb": "different", "one": "same", "pri": "different"}


def test_copy_placement_across_haplotypes_of_one_source():
    # one copy per haplotype assembly of one run: compared as one sister
    units = _copy_units([
        ("h1", "h1", 0.998, 0.962), ("h2", "h2", 0.961, 0.997),
        ("p1", "p1", 0.998, 0.997), ("p2", "p2", 0.960, 0.961),
        # a scaffolded copy of the same contigs: tied, no say
        ("x", "x", 0.998, 0.962), ("x_scaf", "x_scaf", 0.998, 0.962),
        # independent assemblies are not compared
        ("y", "y", 0.998, 0.962), ("z", "z", 0.961, 0.997),
    ], sources={"h2": "h1", "p2": "p1", "x_scaf": "x"})
    assert sis.copy_placement(units, 0.005) == {"h1+h2": "different", "p1+p2": "same"}


def test_decide_copy_switch_reports_copies_and_identities():
    j = _copy_junction()
    units = _copy_units([("hyb", "hyb_s1", 0.998, 0.962), ("hyb", "hyb_s2", 0.961, 0.997),
                         ("dip", "dip", 0.97, 0.99)])
    jc = idf.decide("t", j, units, idf.IdentifyParams())
    assert (jc.call, jc.action) == ("misjoin", "break")
    assert jc.copy_placement == {"hyb": "different"}
    assert "flanks_on_different_copies" in jc.flags and "homeolog_switch" not in jc.flags
    (row,) = idf.call_rows(jc)
    assert row["junction_type"] == COPY_SWITCH
    assert (row["left_identity"], row["right_identity"]) == ("0.9500", "0.9700")
    assert (row["ref_repeat_start"], row["ref_repeat_end"], row["ref_repeat_bp"]) == (
        str(2 * MB), str(6 * MB), str(4 * MB))
    assert (row["different_copy_sisters"], row["same_copy_sisters"]) == ("hyb", "")
    assert "copy switch: chr3A 2,000,000-6,000,000 on both sides" in row["evidence"]
    assert "1 put the flanks on different copies, 0 on one" in row["evidence"]
    # a chromosome switch leaves the copy columns empty
    (other,) = idf.call_rows(idf.decide("t", _junction(), [], idf.IdentifyParams()))
    assert other["junction_type"] == "chromosome_switch" and other["ref_repeat_bp"] == ""


def test_copy_identities_measure_an_assembly_on_one_set_of_flanks():
    j = _call("c", 1, "chr1A", "chr1A", (0, 2 * MB), (2 * MB, 4 * MB)).junction
    j.kind = COPY_SWITCH
    p = sis.SisterParams()

    def hit(lo, contig, ident):
        # right of the switch the contig runs on 1.5 Mb back on the reference
        s0 = lo - (1_500_000 if lo >= 2 * MB else 0)
        return sis.Hit(lo, lo + 100_000, contig, s0, s0 + 100_000, 5 * MB, "+", ident, False)
    # each group is closest to one flank near the switch; only group s2 also
    # aligns in the refined flanks further out
    hits = [hit(1_800_000, "a", 0.999), hit(2_100_000, "a", 0.95),
            hit(1_800_000, "b", 0.95), hit(2_100_000, "b", 0.999),
            hit(500_000, "b", 0.97), hit(3_500_000, "b", 0.97)]
    units = [sis.UnitEvidence("h_s1", "contradicts", "a", "a", assembly="h"),
             sis.UnitEvidence("h_s2", "contradicts", "b", "b", assembly="h")]
    refined = ((450_000, 650_000), (3_450_000, 3_650_000))
    idf._copy_identities(j, units, [{"a"}, {"b"}], refined, {"h": hits}, p)
    assert [(u.left_identity, u.right_identity) for u in units] == [
        (0.999, 0.95), (0.95, 0.999)]
    assert sis.copy_placement(units, p.close_identity_delta) == {"h": "different"}
    # without the alignment that keeps secondaries, no identities
    idf._copy_identities(j, units, [{"a"}, {"b"}], None, None, p)
    assert sis.copy_placement(units, p.close_identity_delta) == {}


def test_copy_switch_breaks_only_with_flanks_on_different_copies():
    j = _copy_junction()
    p = idf.IdentifyParams()
    # contradicted, but no sister shows the copies: a duplication private to
    # this assembly looks the same
    one_copy = _copy_units([("a", "a", 0.97, 0.99), ("b", "b", 0.97, 0.99), ("c", "c", 0.97, 0.99)])
    jc = idf.decide("t", j, one_copy, p)
    assert (jc.call, jc.action, jc.confidence) == ("misjoin", "review", "low")
    assert "copy_unconfirmed" in jc.flags
    # a sister putting both flanks on one copy, or sisters disagreeing
    same = one_copy + _copy_units([("one", "one_s1", 0.998, 0.997), ("one", "one_s2", 0.96, 0.961)])
    jc = idf.decide("t", j, same, p)
    assert jc.action == "review" and {"copy_unconfirmed", "flanks_on_one_copy"} <= set(jc.flags)
    mixed = same + _copy_units([("hyb", "hyb_s1", 0.998, 0.962), ("hyb", "hyb_s2", 0.961, 0.997)])
    assert idf.decide("t", j, mixed, p).action == "review"
    # reads that split the switch break it
    jc = idf.decide("t", j, one_copy, p)
    ev = rd.ReadEvidence(split_reads=8, split_pos=6 * MB, spanning=0)
    idf.apply_reads(jc, [ev], p.reads)
    assert (jc.action, jc.confidence) == ("break", "high") and "reads_split" in jc.flags
    # a chromosome switch is not held back
    assert idf.decide("t", _junction(), _units(["contradicts"] * 4), p).action == "break"


# ---------------------------------------------------------------------------
# Sister evidence
# ---------------------------------------------------------------------------
def _junction():
    blocks = [
        blk("q", "chr10A", "+", 0, 2_600_000, 2_000_000, 4_600_000, length=5_600_000),
        blk("q", "chr15A", "+", 3_000_000, 5_600_000, 8_000_000, 10_600_000, length=5_600_000),
    ]
    (j,) = find_junctions({"q": blocks})
    return j


def hit(r0, r1, sister, s0, s1, slen, strand="+", ident=0.99, primary=True):
    return sis.Hit(r0, r1, sister, s0, s1, slen, strand, ident, primary)


P = sis.SisterParams()


def test_sister_carrying_the_join():
    j = _junction()
    # one sister contig collinear through the junction (50 kb insertion in the sister)
    hits = [
        hit(2_300_000, 2_950_000, "s1", 1_300_000, 1_950_000, 9_000_000),
        hit(2_950_000, 3_300_000, "s1", 2_000_000, 2_350_000, 9_000_000),
    ]
    ev = sis.evaluate_unit(j, hits, "sisA", {"s1"}, P)
    assert ev.status == "carries"


def test_same_genotype_carrier_does_not_count():
    j = _junction()
    hits = [hit(2_300_000, 3_300_000, "s1", 1_300_000, 2_300_000, 9_000_000, ident=1.0)]
    ev = sis.evaluate_unit(j, hits, "sisA", {"s1"}, P)
    assert ev.status == "carries_same_genotype"


def test_sister_contradicting_the_join_refines_the_break():
    j = _junction()
    # left side continues on sister contig s1 past the point where the
    # junction contig switches; the right side is on s2.
    hits = [
        hit(2_300_000, 2_941_000, "s1", 4_000_000, 4_641_000, 20_000_000),
        hit(2_959_000, 3_300_000, "s2", 7_000_000, 7_341_000, 30_000_000),
    ]
    ev = sis.evaluate_unit(j, hits, "sisA", {"s1", "s2"}, P)
    assert ev.status == "contradicts"
    assert ev.left_continues and ev.right_continues
    assert (ev.x_left, ev.x_right) == (2_941_000, 2_959_000)


def test_sister_contradicting_on_reverse_strand():
    j = _junction()
    # s1 aligned in reverse: contig 2.3-2.94 Mb = s1 5.0-4.36 Mb; s1 continues below 4.36 Mb
    hits = [
        hit(2_300_000, 2_940_000, "s1", 4_360_000, 5_000_000, 5_100_000, strand="-"),
        hit(2_960_000, 3_300_000, "s2", 0, 340_000, 20_000_000),
    ]
    ev = sis.evaluate_unit(j, hits, "sisA", {"s1", "s2"}, P)
    assert ev.status == "contradicts"
    assert ev.left_continues            # 4.36 Mb of s1 before the aligned part
    assert not ev.right_continues       # s2 starts at the junction


def test_sister_contigs_ending_at_the_junction():
    j = _junction()
    hits = [
        hit(2_300_000, 2_940_000, "s1", 0, 640_000, 650_000),
        hit(2_960_000, 3_300_000, "s2", 10_000, 350_000, 2_000_000),
    ]
    ev = sis.evaluate_unit(j, hits, "sisA", {"s1", "s2"}, P)
    assert ev.status == "ends"


def test_hits_outside_the_unit_or_below_identity_are_ignored():
    j = _junction()
    hits = [
        hit(2_300_000, 3_300_000, "other", 0, 1_000_000, 9_000_000),
        hit(2_300_000, 3_300_000, "s1", 0, 1_000_000, 9_000_000, ident=0.8),
    ]
    assert sis.evaluate_unit(j, hits, "sisA", {"s1"}, P).status == "absent"


def test_shared_segment_gives_two_breaks():
    j = _junction()
    # both sides' sister chains run through a shared 11 kb segment
    units = []
    for k in range(3):
        units.append(sis.UnitEvidence(f"u{k}", "contradicts", "a", "b",
                                      x_left=2_959_400 + k, x_right=2_948_200 - k,
                                      left_continues=True, right_continues=True))
    breaks, core = idf.locate_breaks(j, units, shared_min_bp=1_000)
    # the furthest left chain end and the earliest right chain start
    assert core == ("shared", 2_948_198, 2_959_402)
    assert [(b.pos, b.kind) for b in breaks] == [
        (2_948_198, "shared_left_edge"), (2_959_402, "shared_right_edge")]


def test_gap_gives_one_break_between_the_chains():
    j = _junction()
    units = [sis.UnitEvidence("u", "contradicts", "a", "b", x_left=2_941_000,
                              x_right=2_959_000, left_continues=True)]
    breaks, core = idf.locate_breaks(j, units, shared_min_bp=1_000)
    assert [(b.pos, b.lo, b.hi, b.kind) for b in breaks] == [(2_950_000, 2_941_000, 2_959_000, "single")]
    assert core == ("gap", 2_941_000, 2_959_000)


def test_break_bounded_by_the_closest_sisters():
    j = _junction()
    # the closest sister switches at 2.949-2.952 Mb; a divergent one's left
    # chain runs on along the other homeolog to 2.99 Mb
    units = [sis.UnitEvidence("close", "contradicts", "a", "b", x_left=2_952_000,
                              x_right=2_949_000, identity=0.999),
             sis.UnitEvidence("far", "contradicts", "a", "b", x_left=2_990_000,
                              x_right=2_960_000, identity=0.95)]
    breaks, core = idf.locate_breaks(j, units, shared_min_bp=1_000)
    assert core == ("shared", 2_949_000, 2_952_000)
    breaks, core = idf.locate_breaks(j, units, shared_min_bp=1_000, close_delta=0.1)
    assert core == ("shared", 2_949_000, 2_990_000)
    # a divergent sister's chain that stops short of the closest sisters'
    # switch still narrows the break
    units = [sis.UnitEvidence("close", "contradicts", "a", "b", x_left=2_900_000,
                              x_right=2_990_000, identity=0.999),
             sis.UnitEvidence("far", "contradicts", "a", "b", x_left=2_940_000,
                              x_right=2_960_000, identity=0.95)]
    breaks, core = idf.locate_breaks(j, units, shared_min_bp=1_000)
    assert core == ("gap", 2_940_000, 2_960_000)


def _ue(unit, status, xl, xr, ident, same=False):
    return sis.UnitEvidence(unit, status, "a", "b", x_left=xl, x_right=xr,
                            identity=ident, same_genotype=same, source=unit)


def test_closest_stops_rank_once_without_same_genotype_units():
    units = [_ue("own", "ends", 2_940_000, 2_945_000, 1.0, same=True),
             _ue("close", "contradicts", None, 2_949_000, 0.999),   # right chain only
             _ue("far", "contradicts", 2_990_000, 2_960_000, 0.95)]
    # the same-genotype unit is not the closest; the closest has no left
    # chain, which does not make the divergent one the closest on the left
    assert [u.unit for u in sis.closest_stops(units, "x_right", 0.005)] == ["close"]
    assert sis.closest_stops(units, "x_left", 0.005) == []
    assert [u.unit for u in sis.closest_stops(units, "x_left", 0.005, min_sources=2)] == ["far"]
    # only same-genotype units: they are used
    assert [u.unit for u in sis.closest_stops(units[:1], "x_left", 0.005)] == ["own"]
    breaks, core = idf.locate_breaks(_junction(), units, shared_min_bp=1_000)
    # the divergent left chain runs past the closest sister's switch: dropped,
    # and the same-genotype unit's stop counts like any other
    assert core == ("gap", 2_940_000, 2_945_000)


def test_no_sister_chain_falls_back_to_reference_interval():
    j = _junction()
    breaks, core = idf.locate_breaks(j, [], shared_min_bp=1_000)
    assert [(b.pos, b.lo, b.hi) for b in breaks] == [(2_800_000, 2_600_000, 3_000_000)]
    assert core is None


def _units(statuses):
    return [sis.UnitEvidence(f"u{i}", s, "a", "b", x_left=2_941_000, x_right=2_959_000,
                             left_continues=True, right_continues=True)
            for i, s in enumerate(statuses)]


def test_decide_carrier_keeps_the_join():
    jc = idf.decide("asm", _junction(), _units(["contradicts"] * 4 + ["carries"]), idf.IdentifyParams(), [])
    assert (jc.call, jc.action) == ("sister_supported", "keep")


def _units_sg(spec):
    """Units from (status, same_genotype) pairs."""
    us = _units([s for s, _ in spec])
    for u, (_, sg) in zip(us, spec):
        u.same_genotype = sg
    return us


def test_decide_genotype_specific_when_same_genotype_assemblies_agree():
    p = idf.IdentifyParams()
    units = _units_sg([("carries_same_genotype", True)] * 3 + [("contradicts", False)] * 8)
    jc = idf.decide("asm", _junction(), units, p, [])
    assert (jc.call, jc.action) == ("genotype_specific", "review")
    # one carrier of the same genotype could be built from the target's contigs
    units = _units_sg([("carries_same_genotype", True)] + [("contradicts", False)] * 8)
    assert idf.decide("asm", _junction(), units, p, []).call == "misjoin"


def test_decide_same_genotype_contradiction_restores_the_misjoin():
    units = _units_sg([("carries_same_genotype", True)] * 4 + [("contradicts", True)]
                      + [("contradicts", False)] * 7)
    jc = idf.decide("asm", _junction(), units, idf.IdentifyParams(), [])
    assert (jc.call, jc.action, jc.confidence) == ("misjoin", "break", "high")


def test_same_genotype_contradiction_lacking_sequence_does_not_count():
    # a same-genotype unit missing one copy of a duplication: one flank matches
    # another copy and continues; its contig on the other side starts where the
    # missing copy ends, past where the other sisters' right chains start
    def units(left, right, x_left=2_941_000, x_right=2_959_000, n_carry=3):
        us = _units_sg([("carries_same_genotype", True)] * n_carry + [("contradicts", True)]
                       + [("contradicts", False)] * 6)
        u = us[n_carry]
        u.left_continues, u.right_continues = left, right
        u.x_left, u.x_right = x_left, x_right
        return us
    p = idf.IdentifyParams()
    jc = idf.decide("asm", _junction(), units(True, False, x_right=3_100_000), p, [])
    assert (jc.call, jc.action) == ("genotype_specific", "review")
    assert "same_genotype_lacks_sequence" in jc.flags
    assert "not counted" in idf._evidence_text(jc)
    jc = idf.decide("asm", _junction(), units(False, True, x_left=2_800_000), p, [])
    assert jc.call == "genotype_specific"
    # no right contig at all, while the other sisters have one
    jc = idf.decide("asm", _junction(), units(True, False, x_right=None), p, [])
    assert jc.call == "genotype_specific"
    # stopping where the other sisters stop (a chromosome end, a repeat break)
    for left, right in [(True, False), (False, True), (True, True)]:
        jc = idf.decide("asm", _junction(), units(left, right), p, [])
        assert (jc.call, jc.action) == ("misjoin", "break")
        assert "same_genotype_lacks_sequence" not in jc.flags
    # within min_extend of the others
    jc = idf.decide("asm", _junction(), units(True, False, x_right=2_990_000), p, [])
    assert jc.call == "misjoin"
    # one stray source starting its right chain early does not set the reach
    us = units(True, False, x_right=3_000_000)
    us[4].x_right = 2_945_000
    assert idf.decide("asm", _junction(), us, p, []).call == "misjoin"
    # with too few same-genotype carriers the unit still counts as a contradiction
    jc = idf.decide("asm", _junction(), units(True, False, x_right=3_100_000, n_carry=1), p, [])
    assert (jc.call, jc.action) == ("misjoin", "break")
    assert jc.units and sum(u.status == "contradicts" for u in jc.units) == 7


def test_same_genotype_lacking_sequence_needs_other_sisters():
    us = _units_sg([("carries_same_genotype", True)] * 3 + [("contradicts", True)]
                   + [("ends", True)] + [("contradicts", False)] * 2)
    us[3].right_continues, us[3].x_right = False, 3_100_000
    for u in us[5:]:
        u.x_left = u.x_right = None
    jc = idf.decide("asm", _junction(), us, idf.IdentifyParams(), [])
    # the other stopping units are same-genotype or have no chains: nothing
    # to compare with, so the contradiction counts
    assert jc.call != "genotype_specific"
    assert "same_genotype_lacks_sequence" not in jc.flags


def test_decide_units_that_end_lower_confidence():
    p = idf.IdentifyParams()
    jc = idf.decide("asm", _junction(), _units(["contradicts"] * 9 + ["ends"]), p, [])
    assert jc.confidence == "high"
    jc = idf.decide("asm", _junction(), _units(["contradicts"] * 8 + ["ends"] * 2), p, [])
    assert (jc.call, jc.confidence) == ("misjoin", "medium")


def test_decide_sparse_sides_are_reviewed():
    blocks = [  # two runs of scattered hits, each ~4% aligned
        blk("q", "chr8A", "+", 0, 100_000, 1_000, 101_000, length=12_000_000),
        blk("q", "chr8A", "+", 2_900_000, 3_000_000, 2_000, 102_000, length=12_000_000),
        blk("q", "chr9A", "+", 3_100_000, 3_160_000, 5_000, 65_000, length=12_000_000),
        blk("q", "chr9A", "+", 4_500_000, 4_560_000, 9_000, 69_000, length=12_000_000),
    ]
    (j,) = find_junctions({"q": blocks})
    units = [sis.UnitEvidence(f"u{i}", "contradicts", x_left=3_050_000, x_right=3_050_000,
                              left_continues=True, right_continues=True) for i in range(4)]
    jc = idf.decide("asm", j, units, idf.IdentifyParams(), [])
    assert (jc.call, jc.action) == ("misjoin", "review") and "sparse_sides" in jc.flags
    # one dense side is enough
    jc = idf.decide("asm", _junction(), _units(["contradicts"] * 4), idf.IdentifyParams(), [])
    assert jc.action == "break" and "sparse_sides" not in jc.flags


def _call(contig, index, left, right, lq, rq, call="misjoin", flags=()):
    side = lambda ref, q: Side(ref, "A", 0, "+", q[1] - q[0], q[0], q[1], 0, 1)  # noqa: E731
    j = Junction(contig, 5_000_000, index, side(left, lq), side(right, rq), lq[1], rq[0])
    action = "break" if call in ("misjoin", "repeat_misjoin") else "keep"
    return idf.JunctionCall("asm", j, call, action, "high", [idf.Break(lq[1], lq[1], lq[1], "single")],
                            flags=list(flags))


def test_short_run_between_one_chromosome_is_an_insertion():
    a = _call("c", 1, "chr1A", "chr2A", (0, 2_000_000), (2_010_000, 2_066_000))
    b = _call("c", 2, "chr2A", "chr1A", (2_010_000, 2_066_000), (2_070_000, 5_000_000))
    idf.mark_short_inserts([a, b], 300_000)
    assert [(x.call, x.action) for x in (a, b)] == [("insertion", "review")] * 2
    assert all("short_insert" in x.flags for x in (a, b))
    # a long run, or one between two chromosomes, is left alone
    a = _call("c", 1, "chr1A", "chr2A", (0, 2_000_000), (2_010_000, 2_500_000))
    b = _call("c", 2, "chr2A", "chr1A", (2_010_000, 2_500_000), (2_510_000, 5_000_000))
    c = _call("c", 3, "chr1A", "chr3A", (2_510_000, 4_000_000), (4_010_000, 4_050_000))
    d = _call("c", 4, "chr3A", "chr4A", (4_010_000, 4_050_000), (4_060_000, 5_000_000))
    idf.mark_short_inserts([a, b, c, d], 300_000)
    assert [x.call for x in (a, b, c, d)] == ["misjoin"] * 4
    # a scaffold join keeps its break: cutting both gaps lifts the contig out
    a = _call("c", 1, "chr1A", "chr2A", (0, 2_000_000), (2_010_000, 2_066_000), flags=["scaffold_gap"])
    b = _call("c", 2, "chr2A", "chr1A", (2_010_000, 2_066_000), (2_070_000, 5_000_000), flags=["scaffold_gap"])
    idf.mark_short_inserts([a, b], 300_000)
    assert [x.action for x in (a, b)] == ["break", "break"]


def _sister(tmp_path, name, contigs, lengths, spans=None):
    s = sis.SisterAssembly(name, tmp_path / f"{name}.fa")
    for cname, ref, sg, group, length in contigs:
        s.contigs[cname] = sis.SisterContig(cname, sg, group, length, ref,
                                            tuple((spans or {}).get(cname, ())))
    s.ref_lengths = lengths
    return s


def test_sister_units_need_the_junction_chromosomes(tmp_path):
    lengths = {"chr10A": 20_000_000, "chr15A": 20_000_000}
    full = _sister(tmp_path, "full", [("a", "chr10A", "A", "", 19_000_000),
                                      ("b", "chr15A", "A", "", 12_000_000)], lengths)
    empty = _sister(tmp_path, "empty", [("a", "chr10A", "A", "", 300_000),
                                        ("b", "chr15A", "A", "", 2_000_000)], lengths)
    other_ref = _sister(tmp_path, "other", [("a", "Chr10", "A", "", 300_000)], {"Chr10": 20_000_000})
    derived = _sister(tmp_path, "scaf", [("a", "chr10A", "A", "", 19_000_000),
                                         ("b", "chr15A", "A", "", 19_000_000)], lengths)
    asms = {s.name: s for s in (full, empty, other_ref, derived)}
    units = idf._sister_units("asm", _junction(), asms, {}, sis.SisterParams(),
                              {"asm": {"scaf"}, "scaf": {"asm"}})
    # untestable sides (another reference's names) do not exclude a unit
    assert [u.unit for u in units] == ["full", "other"]
    assert full.covers("full", [("chr10A", "A"), ("chr15P", "P")], 0.5)   # P not held


def test_sister_unit_holds_a_chromosome_fused_to_another(tmp_path):
    lengths = {"chr1A": 20_000_000, "chr2A": 20_000_000}
    contigs = [("a", "chr1A", "A", "", 4_000_000), ("b", "chr2A", "A", "", 36_000_000)]
    s = _sister(tmp_path, "fused", contigs, lengths)
    assert not s.covers("fused", [("chr1A", "A")], 0.5)
    # contig b, assigned to chr2A, carries 16 Mb of chr1A as well
    s = _sister(tmp_path, "fused", contigs, lengths,
                {"b": (("chr2A", 0, 20_000_000), ("chr1A", 4_000_000, 20_000_000))})
    assert s.held_bp("fused", "chr1A", "A") == 16_000_000
    assert s.covers("fused", [("chr1A", "A"), ("chr2A", "A")], 0.5)
    # assigned length counts where the macro blocks span less
    assert s.held_bp("fused", "chr2A", "A") == 36_000_000


def test_homeolog_blocks_do_not_hold_a_chromosome(tmp_path):
    lengths = {"chr1A": 20_000_000, "chr1B": 20_000_000, "chr2A": 20_000_000}
    contigs = [("a", "chr2A", "A", "", 20_000_000), ("b", "chr1B", "B", "", 20_000_000),
               ("c", "chr2B", "B", "", 20_000_000)]
    s = _sister(tmp_path, "aabb", contigs, lengths, {
        "b": (("chr1B", 0, 20_000_000), ("chr1A", 0, 15_000_000)),     # homeolog alignment
    })
    assert s.held_bp("aabb", "chr1A", "A") == 0
    assert not s.covers("aabb", [("chr1A", "A"), ("chr2A", "A")], 0.5)
    # a chromosome of another subgenome fused to it still counts
    s = _sister(tmp_path, "aabb", contigs, lengths, {"c": (("chr1A", 0, 15_000_000),)})
    assert s.held_bp("aabb", "chr1A", "A") == 15_000_000


def test_load_sister_reads_macro_block_spans(tmp_path):
    root = tmp_path / "out"
    (root / "reference").mkdir(parents=True)
    (root / "reference" / "reference.ref_lengths.tsv").write_text(
        "ref_id\tchrom_id\tsubgenome\tref_len\tkind\n"
        "chr1A\tchr1\tA\t20000000\tnuclear\n"
        "chr2A\tchr2\tA\t20000000\tnuclear\n"
        "scaf_1\tscaf_1\tNA\t500000\tother\n")
    _write_assembly(root, "sis", {"chr2A": "ACGT"}, [
        {"contig": "chr2A", "original_name": "ptg2", "classification": "chrom_assigned",
         "assigned_subgenome": "A", "length": 30_000_000},
        {"contig": "debris_1", "original_name": "ptg9", "classification": "debris",
         "assigned_subgenome": "A", "length": 100_000}],
        [blk("ptg2", "chr2A", "+", 0, 20_000_000, 0, 20_000_000, length=30_000_000),
         blk("ptg2", "chr1A", "+", 20_000_000, 30_000_000, 10_000_000, 20_000_000, length=30_000_000),
         blk("ptg2", "scaf_1", "+", 5_000, 400_000, 0, 395_000, length=30_000_000),
         blk("ptg2", "chr1A", "+", 1_000, 6_000, 0, 5_000, length=30_000_000),
         # 12 kb of repeat hits over 4 Mb
         blk("ptg2", "chr1A", "+", 0, 4_000_000, 0, 4_000_000, union=12_000, length=30_000_000)])
    s = sis.load_sister(sis.AssemblyOutputs("sis", root / "sis"))
    assert list(s.contigs) == ["chr2A"]
    # scaffold and sub-minimum blocks are left out; the sparse block spans
    # what its aligned bp cover at the density of all blocks
    density = (30_000_000 + 12_000) / 34_000_000
    sparse = int(12_000 / density)
    assert s.contigs["chr2A"].ref_spans == (
        ("chr1A", 2_000_000 - sparse // 2, 2_000_000 - sparse // 2 + sparse),
        ("chr2A", 0, 20_000_000), ("chr1A", 10_000_000, 20_000_000))
    assert s.held_bp("sis", "chr1A", "A") == 10_000_000 + sparse


def test_hifiasm_runs():
    d = "/data/asm/l1-ul"
    assert sis.hifiasm_run(f"{d}/l1-ul.hic.hap1.p_ctg.fasta.gz") == f"{d}/l1-ul"
    assert sis.hifiasm_run(f"{d}/l1-ul.hic.hap1.p_ctg.FA.gz") == f"{d}/l1-ul"
    assert sis.hifiasm_run(f"{d}/l1-ul.hic.p_ctg.fa") == f"{d}/l1-ul"
    assert sis.hifiasm_run(f"{d}/l1-ul.bp.hap2.p_ctg.fna.bgz") == f"{d}/l1-ul"
    assert sis.hifiasm_run("l1-ul.hap2") == "l1-ul"
    assert sis.hifiasm_run("l1-ul.p_ctg") == "l1-ul"
    assert sis.hifiasm_run("asm1") is None
    assert sis.hifiasm_run("/data/asm1_rescaf.fasta.gz") is None
    groups = sis.same_run_groups({
        "a.p_ctg": f"{d}/l1-ul.hic.p_ctg.fasta.gz",
        "a.hap1": f"{d}/l1-ul.hic.hap1.p_ctg.fasta.gz",
        "b.p_ctg": "/data/asm/l1/l1.hic.p_ctg.fasta.gz",      # another run of one line
        "c.hap1": None, "c.hap2": None,                       # names only
        "d": None,
        # one FASTA path, the other assembly known by name
        "e.hic.hap1.p_ctg": "/data/e/e.hic.hap1.p_ctg.fa.gz", "e.hic.hap2.p_ctg": None,
        # same file name in another folder: another run
        "f1": "/data/f1/f.bp.p_ctg.fa", "f2": "/data/f2/f.bp.hap1.p_ctg.fa",
    })
    assert groups == {"a.p_ctg": {"a.hap1"}, "a.hap1": {"a.p_ctg"},
                      "c.hap1": {"c.hap2"}, "c.hap2": {"c.hap1"},
                      "e.hic.hap1.p_ctg": {"e.hic.hap2.p_ctg"},
                      "e.hic.hap2.p_ctg": {"e.hic.hap1.p_ctg"}}


def test_sources_join_derived_assemblies():
    derived = {"a": {"b"}, "b": {"a", "c"}, "c": {"b"}}
    assert sis.sources(["c", "b", "a", "d"], derived) == {"a": "a", "b": "a", "c": "a", "d": "d"}


def test_one_vote_per_source():
    units = _units(["contradicts"] * 2)
    jc = idf.decide("asm", _junction(), units, idf.IdentifyParams(), [])
    assert jc.call == "misjoin"
    for u in units:
        u.source = "run1"                 # primary and haplotype contigs of one run
    jc = idf.decide("asm", _junction(), units, idf.IdentifyParams(), [])
    assert (jc.call, jc.action) == ("unresolved", "review")


def test_sister_units_carry_their_source(tmp_path):
    lengths = {"chr10A": 20_000_000, "chr15A": 20_000_000}
    asms = {n: _sister(tmp_path, n, [("a", "chr10A", "A", g, 19_000_000),
                                     ("b", "chr15A", "A", g, 19_000_000)], lengths)
            for n, g in (("x.hap1", ""), ("x.hap2", ""), ("y", "s1"))}
    units = idf._sister_units("asm", _junction(), asms, {}, sis.SisterParams(),
                              {"x.hap1": {"x.hap2"}, "x.hap2": {"x.hap1"}})
    assert [(u.unit, u.source) for u in units] == [
        ("x.hap1", "x.hap1"), ("x.hap2", "x.hap1"), ("y_s1", "y_s1")]


def test_carrier_retested_outside_the_switch_other_units_show(tmp_path):
    # the switch is at 2.41-2.42 Mb, inside the reference junction's left
    # flank (2.3-2.6 Mb): 2.42-2.6 Mb is right-side sequence
    lengths = {"chr10A": 20_000_000, "chr15A": 20_000_000}
    asms = {n: _sister(tmp_path, n, [("a", "chr10A", "A", "", 19_000_000),
                                     ("b", "chr15A", "A", "", 19_000_000)], lengths)
            for n in ("brk", "div")}
    hits = {
        # broken at the switch: b holds most of the left flank
        "brk": [hit(2_100_000, 2_410_000, "a", 10_100_000, 10_410_000, 19_000_000),
                hit(2_420_000, 3_300_000, "b", 1_000_000, 1_880_000, 19_000_000)],
        "div": [hit(2_100_000, 2_410_000, "a", 10_100_000, 10_410_000, 19_000_000),
                hit(2_500_000, 3_300_000, "b", 1_000_000, 1_800_000, 19_000_000)],
    }
    j = _junction()
    first = sis.evaluate_unit(j, hits["brk"], "brk", {"a", "b"}, P)
    assert first.status == "carries"
    units = idf._sister_units("asm", j, asms, hits, sis.SisterParams())
    assert {u.unit: u.status for u in units} == {"brk": "contradicts", "div": "contradicts"}
    # a unit carrying the join across the switch still carries
    hits["brk"] = [hit(2_100_000, 3_300_000, "b", 1_000_000, 2_200_000, 19_000_000)]
    units = idf._sister_units("asm", j, asms, hits, sis.SisterParams())
    assert {u.unit: u.status for u in units} == {"brk": "carries", "div": "contradicts"}


def _stop(src, status, xl, xr):
    return sis.UnitEvidence(src, status, x_left=xl, x_right=xr, source=src)


def test_refined_flanks_need_other_side_sequence_in_a_flank():
    j = _junction()   # flanks (2.3-2.6 Mb) and (3.0-3.3 Mb), all that is aligned
    # left chains ending early (divergent sisters) do not move the flanks
    units = [_stop("a", "contradicts", 2_400_000, 3_000_000),
             _stop("b", "contradicts", 2_450_000, 3_010_000)]
    assert sis.refined_flanks(j, units, 300_000, 10_000) is None
    # right chains starting inside the left flank: it ends at the furthest
    # left chain end (of the sources less the most extreme), before the
    # array between the two
    units = [_stop("a", "contradicts", 2_400_000, 2_500_000),
             _stop("b", "ends", 2_410_000, 2_500_000),
             _stop("c", "contradicts", 2_390_000, 2_510_000),
             _stop("d", "carries", None, None)]
    assert sis.refined_flanks(j, units, 300_000, 10_000) == ((2_300_000, 2_400_000),
                                                             (3_000_000, 3_300_000))


def test_refined_flanks_drop_one_stray_chain_end_and_stay_in_the_region():
    j = _junction()
    # left chains run into the right flank; one right chain starts inside an
    # array at the switch, one at the far end of the region (a repeat anchor)
    units = [_stop("a", "contradicts", 3_050_000, 3_020_000),
             _stop("b", "contradicts", 3_050_000, 3_100_000),
             _stop("c", "contradicts", 3_050_000, 3_100_000),
             _stop("d", "contradicts", 3_050_000, 3_290_000)]
    assert sis.refined_flanks(j, units, 300_000, 10_000) == ((2_300_000, 2_600_000),
                                                             (3_100_000, 3_300_000))
    # a refined flank with too little aligned sequence: no refinement
    units = [_stop("a", "contradicts", 3_295_000, 3_296_000),
             _stop("b", "contradicts", 3_295_000, 3_296_000)]
    assert sis.refined_flanks(j, units, 300_000, 10_000) is None


def test_refined_flanks_bounded_by_the_closest_sisters():
    j = _junction()
    # divergent sisters' left chains run on along a homeolog to 2.58 Mb; the
    # closest one stops at 2.45 Mb
    units = [sis.UnitEvidence("a", "contradicts", x_left=2_450_000, x_right=2_500_000,
                              identity=0.995, source="a")]
    units += [sis.UnitEvidence(k, "contradicts", x_left=2_580_000, x_right=2_500_000,
                               identity=0.96, source=k) for k in ("b", "c")]
    assert sis.refined_flanks(j, units, 300_000, 10_000) == ((2_300_000, 2_450_000),
                                                             (3_000_000, 3_300_000))
    assert sis.refined_flanks(j, units, 300_000, 10_000, close_delta=0.05) == (
        (2_300_000, 2_500_000), (3_000_000, 3_300_000))


def test_refined_flanks_need_a_second_source_for_one_closest_sister():
    j = _junction()
    # the one closest sister's right chain is anchored on a repeat copy at
    # 2.35 Mb; the next closest starts at the switch, 2.5 Mb
    units = [sis.UnitEvidence("a", "contradicts", x_left=2_420_000, x_right=2_350_000,
                              identity=0.995, source="a"),
             sis.UnitEvidence("b", "contradicts", x_left=2_410_000, x_right=2_500_000,
                              identity=0.98, source="b")]
    assert sis.refined_flanks(j, units, 300_000, 10_000) == ((2_300_000, 2_410_000),
                                                             (3_000_000, 3_300_000))


def test_unit_losing_a_side_on_refined_flanks_keeps_its_first_status(tmp_path):
    lengths = {"chr10A": 20_000_000, "chr15A": 20_000_000}
    asms = {n: _sister(tmp_path, n, [("a", "chr10A", "A", "", 19_000_000),
                                     ("b", "chr15A", "A", "", 19_000_000)], lengths)
            for n in ("car", "d1", "d2")}
    stop = [hit(2_300_000, 2_410_000, "a", 10_100_000, 10_210_000, 19_000_000),
            hit(2_500_000, 3_300_000, "b", 1_000_000, 1_800_000, 19_000_000)]
    hits = {"d1": stop, "d2": stop,
            # carries, but aligned only from 2.45 Mb: nothing in the refined left flank
            "car": [hit(2_450_000, 3_300_000, "b", 1_000_000, 1_850_000, 19_000_000)]}
    units = idf._sister_units("asm", _junction(), asms, hits, sis.SisterParams())
    assert {u.unit: u.status for u in units} == {
        "car": "carries", "d1": "contradicts", "d2": "contradicts"}


def test_query_files_are_keyed_by_region_set(tmp_path):
    s = _sister(tmp_path, "sis", [("a", "chr1A", "A", "", 1_000)], {})
    seqs = {("t1", "c"): "ACGT" * 100, ("t2", "c"): "TTGA" * 100}
    r1 = sis.Region("t1|c|0", "t1", "c", 0, 100, ("A",))
    r2 = sis.Region("t2|c|0", "t2", "c", 0, 100, ("A",))
    (_, q1, paf1), = idf._query_files({"sis": s}, [r1], seqs, tmp_path, "regions")
    (_, q2, paf2), = idf._query_files({"sis": s}, [r2], seqs, tmp_path, "regions")
    # another run's targets: another query and another PAF for the same sister
    assert q1 != q2 and paf1 != paf2
    assert idf._query_files({"sis": s}, [r1], seqs, tmp_path, "regions")[0][2] == paf1
    # an assembly derived from the target is not aligned to its regions
    assert idf._query_files({"sis": s}, [r1], seqs, tmp_path, "regions", {"t1": {"sis"}}) == []


def test_discover_assemblies_of_a_missing_folder(tmp_path):
    assert sis.discover_assemblies(tmp_path / "nope") == {}


def test_discover_assemblies_gives_absolute_paths(tmp_path, monkeypatch):
    """A relative results folder (sisters aligned as jobs in another directory)."""
    _write_assembly(tmp_path / "res", "s1", {"c": "ACGT"}, [])
    monkeypatch.chdir(tmp_path)
    found = sis.discover_assemblies(Path("res"))
    assert found["s1"].chrs_fasta.is_absolute()
    assert found["s1"].chrs_fasta.resolve() == (tmp_path / "res" / "s1" / "s1.chrs.fasta.gz").resolve()


def test_sister_results_folder_without_assemblies_exits(tmp_path):
    from dnadis.misjoin.cli import sister_results_assemblies
    _write_assembly(tmp_path / "res", "s1", {"c": "ACGT"}, [])
    (tmp_path / "empty").mkdir()
    (folder, found), = sister_results_assemblies([tmp_path / "res"])
    assert set(found) == {"s1"}
    for bad, why in ((tmp_path / "empty", "no dnadis assembly outputs"),
                     (tmp_path / "missing", "no such folder")):
        with pytest.raises(SystemExit, match=f"--misjoin-sister-results .*: {why}"):
            sister_results_assemblies([tmp_path / "res", bad], flag="--misjoin-sister-results")


def test_collect_names_failed_sisters(caplog):
    from concurrent.futures import Future

    def fut(value=None, error=None):
        f = Future()
        f.set_exception(error) if error else f.set_result(value)
        return f
    with caplog.at_level("ERROR"):
        out = idf._collect({"a": fut(Path("a.paf")), "b": fut(error=OSError("no file")),
                            "c": fut(error=OSError("no file"))})
    assert out == {"a": Path("a.paf")}
    assert "Alignments to 2 of 3 sisters failed (b, c)" in caplog.text
    caplog.clear()
    with caplog.at_level("WARNING"):
        idf._collect({"a": fut(Path("a.paf")), "b": fut(error=OSError("no file"))}, copies=True)
    assert [r.levelname for r in caplog.records if "1 of 2" in r.message] == ["WARNING"]
    with pytest.raises(RuntimeError, match="every sister alignment failed"):
        idf._collect({"b": fut(error=OSError("no file"))})


def test_decide_same_genotype_carrier_does_not_keep():
    jc = idf.decide("asm", _junction(), _units(["contradicts"] * 3 + ["carries_same_genotype"]), idf.IdentifyParams(), [])
    assert (jc.call, jc.action, jc.confidence) == ("misjoin", "break", "high")
    assert [b.pos for b in jc.breaks] == [2_950_000]


def test_decide_repeat_between_the_sides_breaks_both_edges():
    jc = idf.decide("asm", _junction(), _units(["contradicts"] * 2), idf.IdentifyParams(), [(2_941_000, 2_959_000, 30)])
    assert jc.call == "repeat_misjoin"
    assert [(b.pos, b.kind) for b in jc.breaks] == [
        (2_941_000, "shared_left_edge"), (2_959_000, "shared_right_edge")]
    rows = idf.call_rows(jc)
    assert [r["break_id"] for r in rows] == ["q:j1a", "q:j1b"]
    assert rows[0]["core_copies"] == "30"


def test_decide_repeat_is_cut_out_but_not_extended():
    # sister chains leave 1.7 kb between the sides, inside a repeat copy:
    # the repeat labels that segment, it does not move the breaks
    units = [sis.UnitEvidence(f"u{i}", "contradicts", "a", "b", x_left=2_496_212, x_right=2_497_956,
                              left_continues=True, right_continues=True) for i in range(3)]
    jc = idf.decide("asm", _junction(), units, idf.IdentifyParams(),
                    [(2_496_200, 2_507_300, 28), (2_700_000, 2_710_000, 5)])
    assert jc.call == "repeat_misjoin"
    assert jc.core == ("repeat", 2_496_212, 2_497_956) and jc.core_copies == 28
    assert [b.pos for b in jc.breaks] == [2_496_212, 2_497_956]


def test_decide_partner_shared_segment_sets_both_edges():
    units = [sis.UnitEvidence(f"u{i}", "contradicts", "a", "b", x_left=2_496_212, x_right=2_497_956,
                              left_continues=True, right_continues=True) for i in range(3)]
    jc = idf.decide("asm", _junction(), units, idf.IdentifyParams(),
                    [(2_496_200, 2_505_800, 28)], shared=(2_496_210, 2_507_386))
    assert jc.core == ("partner_shared", 2_496_210, 2_507_386) and jc.core_copies == 28
    assert [b.pos for b in jc.breaks] == [2_496_210, 2_507_386]


def test_decide_scaffold_gap_takes_the_break_and_reads_do_not_count():
    units = _units(["contradicts"] * 3)
    jc = idf.decide("asm", _junction(), units, idf.IdentifyParams(),
                    gaps=[(100, 200), (2_950_100, 2_950_200)])
    assert [(b.pos, b.lo, b.hi, b.kind) for b in jc.breaks] == [
        (2_950_100, 2_950_100, 2_950_200, "scaffold_gap")]
    assert "scaffold_gap" in jc.flags
    # left to the scaffolder unless gap breaks are asked for
    assert (jc.action, jc.confidence) == ("review", "low")
    jc = idf.decide("asm", _junction(), units, idf.IdentifyParams(break_scaffold_gaps=True),
                    gaps=[(100, 200), (2_950_100, 2_950_200)])
    idf.apply_reads(jc, [rd.ReadEvidence(split_reads=0, spanning=0)], rd.ReadParams())
    assert jc.action == "break"
    # reads do not test a gap: the sisters' confidence, medium at most
    assert jc.confidence == "high"
    idf.apply_read_power(jc, True, idf.IdentifyParams(break_scaffold_gaps=True))
    assert jc.confidence == "medium" and not any(f.startswith("reads_") for f in jc.flags)
    jc2 = idf.decide("asm", _junction(), units, idf.IdentifyParams(break_scaffold_gaps=True),
                     gaps=[(2_950_100, 2_950_200)])
    idf.apply_reads(jc2, [rd.ReadEvidence(split_reads=20, split_pos=2_950_100, spanning=0)],
                    rd.ReadParams())
    assert "reads_split" not in jc2.flags and jc2.breaks[0].pos == 2_950_100


def test_decide_spanning_sisters_make_an_insertion():
    units = _units(["spans", "spans", "contradicts"])
    jc = idf.decide("asm", _junction(), units, idf.IdentifyParams(), [])
    assert (jc.call, jc.action) == ("insertion", "review")


def test_decide_without_sisters_is_reference_only():
    jc = idf.decide("asm", _junction(), [], idf.IdentifyParams(), [])
    assert (jc.call, jc.action) == ("reference_only", "review")
    assert idf.call_rows(jc)[0]["evidence"] == "reference only"


def test_decide_single_contradictor_is_unresolved():
    jc = idf.decide("asm", _junction(), _units(["contradicts", "ends", "absent"]), idf.IdentifyParams(), [])
    assert (jc.call, jc.action) == ("unresolved", "review")


def test_copy_profile_and_repeat_runs():
    # probe contig 0-30 kb aligned to three sisters: once over its whole
    # length, plus 30 copies of 10,000-21,200 in two of them
    p = sis.SisterParams()
    own = hit(0, 30_000, "c0", 5_000_000, 5_030_000, 9_000_000)
    copies = [hit(10_000, 21_200, f"c{k}", k * 100_000, k * 100_000 + 11_200, 9_000_000,
                  primary=False) for k in range(1, 31)]
    hits = {"s1": [own] + copies, "s2": [own] + copies, "s3": [own]}
    prof = sis.copy_profile(hits, 0, 30_000, p)
    assert prof[0] == (0, 1) and prof[150] == (15_000, 31)
    # only bins a copy covers fully count
    part = {"s1": [hit(10_050, 10_250, "x", 0, 200, 9e6)]}
    assert [c for _, c in sis.copy_profile(part, 10_000, 10_300, p)] == [0, 1, 0]
    assert sis.repeat_runs(prof, 3, 1_000, p.profile_bin) == [(10_000, 21_200, 31)]
    hits["s2"] = [own]
    assert sis.repeat_runs(sis.copy_profile(hits, 0, 30_000, p), 3, 1_000, 100) == []
    # low-identity copies do not count
    hits = {"s1": [own] + [hit(10_000, 21_200, "x", 0, 11_200, 9e6, ident=0.9)] * 5}
    assert sis.repeat_runs(sis.copy_profile(hits, 0, 30_000, p), 3, 1_000, 100) == []


def test_sister_spanning_an_inserted_run():
    # contig: chr16A, 80 kb of chr14A, chr16A; the sister's chr16A runs across
    blocks = [
        blk("q", "chr16A", "+", 0, 800_000, 5_000_000, 5_800_000, length=2_000_000),
        blk("q", "chr14A", "+", 820_000, 900_000, 7_600_000, 7_680_000, length=2_000_000),
        blk("q", "chr16A", "+", 920_000, 2_000_000, 5_800_000, 6_880_000, length=2_000_000),
    ]
    j1, _ = find_junctions({"q": blocks})
    hits = [
        hit(500_000, 810_000, "s16", 1_000_000, 1_310_000, 9_000_000),
        hit(905_000, 1_200_000, "s16", 1_312_000, 1_607_000, 9_000_000),
        hit(825_000, 895_000, "s14", 3_000_000, 3_070_000, 9_000_000),
    ]
    ev = sis.evaluate_unit(j1, hits, "u", {"s16", "s14"}, P)
    assert ev.status == "spans"


def test_cigar_inserts_in_query_order():
    # query from 100; two insertions of 1 kb or more, and a 40 bp one left out
    cg = "3000M2000I1000M500D40I5000M1500I2000M"
    q0, q1 = 100, 100 + 3000 + 2000 + 1000 + 40 + 5000 + 1500 + 2000
    assert sis.cigar_inserts(cg, q0, q1, 7000, "+") == (
        (3_100, 5_100, 10_000), (11_140, 12_640, 16_500))
    # on the minus strand the CIGAR walks the query from its end
    assert sis.cigar_inserts(cg, q0, q1, 7000, "-") == (
        (2_100, 3_600, 16_500), (9_640, 11_640, 10_000))
    assert sis.cigar_inserts("5000M900I5000M", 0, 10_900, 0, "+") == ()


@pytest.mark.parametrize("strand", ["+", "-"])
@pytest.mark.parametrize("ident", [0.99, 1.0])
def test_hit_across_an_inserted_run_does_not_carry_it(tmp_path, strand, ident):
    # contig: chr7A, 80 kb of chr9A, chr7A.  The sister lacks the chr9A run,
    # and the aligner crosses it inside one hit, as an insertion
    j1, j2 = find_junctions({"q": [
        blk("q", "chr7A", "+", 0, 1_200_000, 0, 1_200_000, length=2_480_000),
        blk("q", "chr9A", "+", 1_200_000, 1_280_000, 5_000_000, 5_080_000, length=2_480_000),
        blk("q", "chr7A", "+", 1_280_000, 2_480_000, 1_200_000, 2_400_000, length=2_480_000),
    ]})
    region = sis.Region("a|q|900000", "a", "q", 900_000, 1_580_000)

    def status(j, *ops):
        """Unit status with one hit over the region, the CIGAR *ops* in contig order."""
        cg = "".join(ops if strand == "+" else ops[::-1])
        t = sum(int(n) for n, op in re.findall(r"([0-9]+)([MID])", cg) if op != "I")
        paf = tmp_path / "s.paf"
        paf.write_text("\t".join(map(str, [
            region.name, 680_000, 0, 680_000, strand, "s7", 9_000_000, 3_000_000, 3_000_000 + t,
            600_000, 680_000, 60, "tp:A:P", f"de:f:{1 - ident:.4f}", f"cg:Z:{cg}"])) + "\n")
        hits = sis.parse_sister_paf(paf, {region.name: region})[region.name]
        return sis.evaluate_unit(j, hits, "u", {"s7"}, P).status

    carries = "carries_same_genotype" if ident == 1.0 else "carries"
    for j in (j1, j2):
        assert status(j, "300000M", "80000I", "300000M") == "spans"
        # two insertions with a short stretch of the run aligned between them
        assert status(j, "300000M", "40000I", "4000M", "36000I", "300000M") == "spans"
        # the sister holds the run, less a transposon in it
        assert status(j, "310000M", "12000I", "358000M") == carries
        # or lacks sequence elsewhere in the flank
        assert status(j, "100000M", "60000I", "520000M") == carries


def test_transposon_does_not_split_a_hit():
    left, right = (0, 300_000), (300_000, 600_000)

    def h(rstart, rend, *ins):
        """A hit whose insertions *ins* are (contig start, length)."""
        inserts, at = [], 0
        for a, n in ins:
            inserts.append((a, a + n, a - rstart - at))
            at += n
        return sis.Hit(rstart, rend, "s", 0, rend - rstart - at, 1_000_000, "+", 0.99, True,
                       inserts=tuple(inserts))

    def pieces(x, flanks=(left, right)):
        return [(y.rstart, y.rend) for y in sis._split_at_inserts(x, flanks, 10_000)]

    # a hit ending 13 kb into the flank, with a 7 kb insertion there
    assert pieces(h(0, 313_000, (302_000, 7_000))) == [(0, 313_000)]
    # a short (refined) flank with the same insertion
    assert pieces(h(0, 600_000, (302_000, 7_000)), (left, (300_000, 314_000))) == [(0, 600_000)]
    # a hit inside one flank with two insertions
    assert pieces(h(400_000, 418_000, (401_000, 4_000), (408_000, 6_000))) == [(400_000, 418_000)]
    # almost nothing but insertion in the flank: the sister lacks that sequence
    assert pieces(h(0, 340_000, (302_000, 36_000))) == [(0, 302_000)]
    assert pieces(h(260_000, 600_000, (262_000, 36_000))) == [(298_000, 600_000)]
    # also where the hit starts a little inside the run
    assert pieces(h(300_200, 420_000, (300_500, 80_000)), (left, (300_000, 381_000))) == [
        (300_200, 300_500), (381_000, 420_000)]


@pytest.mark.parametrize("strand", ["+", "-"])
def test_split_hit_does_not_rejoin_past_the_switch(strand):
    # chr7A, a 50 kb run of chr9A, chr7A; the sister lacks 42 kb of the run,
    # near enough on its contig for the parts to chain
    j1, j2 = find_junctions({"q": [
        blk("q", "chr7A", "+", 0, 1_200_000, 0, 1_200_000, length=2_450_000),
        blk("q", "chr9A", "+", 1_200_000, 1_250_000, 5_000_000, 5_050_000, length=2_450_000),
        blk("q", "chr7A", "+", 1_250_000, 2_450_000, 1_200_000, 2_400_000, length=2_450_000),
    ]})

    def h(end, a, b):
        """A hit from 900 kb to *end* with the insertion [a, b)."""
        n = end - 900_000 - (b - a)
        s = 3_000_000 + a - 900_000 if strand == "+" else 3_000_000 + end - b
        return sis.Hit(900_000, end, "s7", 3_000_000, 3_000_000 + n, 9_000_000, strand, 0.99,
                       True, inserts=((a, b, s),))

    # the last, or the first, 8 kb of the run aligned
    for x in (h(1_550_000, 1_200_000, 1_242_000), h(1_550_000, 1_208_000, 1_250_000)):
        for j in (j1, j2):
            assert sis.evaluate_unit(j, [x], "u", {"s7"}, P).status == "spans"
    # the hit ends inside the run: the left chain ends at the switch, not there
    ev = sis.evaluate_unit(j1, [h(1_240_200, 1_200_000, 1_234_000)], "u", {"s7"}, P)
    assert (ev.status, ev.x_left) == ("contradicts", 1_200_000)
    # the parts keep the hit's sister coordinates
    x = h(1_550_000, 1_200_000, 1_242_000)
    a, b = sis._split_at_inserts(x, sis.junction_flanks(j1, P.flank), P.min_flank_bp)
    assert (a.rstart, a.rend, b.rstart, b.rend) == (900_000, 1_200_000, 1_250_000, 1_550_000)
    assert (a.sister_at_left(), b.sister_at_right()) == (x.sister_at_left(), x.sister_at_right())
    assert abs(b.sister_at_left() - a.sister_at_right()) == 8_000


@pytest.mark.parametrize("ins", [7_000, 10_500])
def test_transposon_beside_the_junction_keeps_a_carrier(ins):
    j = _junction()
    (l0, l1), (r0, r1) = sis.junction_flanks(j, P.flank)
    at = l1 - l0 + 1_500          # aligned sister bp before the insertion
    first = sis.Hit(l0, r0 + 13_000, "s7", 3_000_000, 3_000_000 + r0 + 13_000 - l0 - ins,
                    9_000_000, "+", 0.99, True,
                    inserts=((r0 + 1_500, r0 + 1_500 + ins, 3_000_000 + at),))
    # the sister's alignment goes on in a second hit
    a = first.send + 5_000
    second = hit(r0 + 18_000, r1, "s7", a, a + r1 - r0 - 18_000, 9_000_000)
    assert sis.evaluate_unit(j, [first, second], "u", {"s7"}, P).status == "carries"
    if ins < 10_000:
        # or the hit is the only one on that side
        assert sis.evaluate_unit(j, [first], "u", {"s7"}, P).status == "carries"
        assert sis.evaluate_unit(j, [first], "u", {"s7"}, P,
                                 ((l0, l1), (r0, r0 + 14_000))).status == "carries"


def _nested_junction():
    """A chr9A run inside the extent of a chr7A macro block that reaches across it."""
    blocks = [
        blk("q", "chr7A", "+", 0, 2_000_000, 0, 2_000_000, union=1_700_000, length=2_000_000),
        blk("q", "chr9A", "+", 1_200_000, 1_400_000, 5_000_000, 5_200_000, length=2_000_000),
    ]
    (j,) = find_junctions({"q": blocks})
    return j


def test_nested_run_is_its_own_flank():
    j = _nested_junction()
    assert sis.nested(j)
    # the outer run before the inner one, and the inner run itself
    assert sis.junction_flanks(j, 300_000) == ((900_000, 1_200_000), (1_200_000, 1_400_000))
    assert sis.junction_flanks(j, 100_000) == ((1_100_000, 1_200_000), (1_200_000, 1_300_000))
    assert sis.switch_interval(j) == (1_200_000, 1_200_000)
    # left run inside the right one's extent: a shorter block at the same start
    (j,) = find_junctions({"q": [
        blk("q", "chr7A", "+", 300_000, 2_000_000, 0, 1_700_000, length=2_000_000),
        blk("q", "chr9A", "+", 300_000, 500_000, 5_000_000, 5_200_000, length=2_000_000),
    ]})
    assert (j.left.ref_id, sis.nested(j)) == ("chr9A", True)
    assert sis.junction_flanks(j, 300_000) == ((300_000, 500_000), (500_000, 800_000))
    assert sis.switch_interval(j) == (500_000, 500_000)
    assert not sis.nested(_junction())


def test_sister_through_a_nested_run():
    j = _nested_junction()
    # one sister contig collinear across the inner run: it holds the same sequence
    hits = [hit(900_000, 2_000_000, "s7", 3_000_000, 4_100_000, 9_000_000)]
    assert sis.evaluate_unit(j, hits, "u", {"s7"}, P).status == "carries"
    hits = [hit(900_000, 2_000_000, "s7", 3_000_000, 4_100_000, 9_000_000, ident=1.0)]
    assert sis.evaluate_unit(j, hits, "u", {"s7"}, P).status == "carries_same_genotype"
    # the sister lacks the inner run: the outer chromosome resumes after it
    hits = [hit(900_000, 1_200_000, "s7", 3_000_000, 3_300_000, 9_000_000),
            hit(1_400_000, 2_000_000, "s7", 3_300_000, 3_900_000, 9_000_000)]
    assert sis.evaluate_unit(j, hits, "u", {"s7"}, P).status == "spans"
    # the inner run lies elsewhere in the sister and the outer one continues past it
    hits = [hit(900_000, 1_190_000, "s7", 3_000_000, 3_290_000, 9_000_000),
            hit(1_210_000, 1_400_000, "s9", 100_000, 290_000, 9_000_000)]
    assert sis.evaluate_unit(j, hits, "u", {"s7", "s9"}, P).status == "contradicts"


def test_decide_nested_junction_needs_reads_to_break():
    j = _nested_junction()
    units = [sis.UnitEvidence(f"u{i}", "contradicts", "a", "b", x_left=1_190_000, x_right=1_210_000,
                              left_continues=True, right_continues=True) for i in range(4)]
    jc = idf.decide("asm", j, units, idf.IdentifyParams(), [])
    assert (jc.call, jc.action, jc.confidence) == ("misjoin", "review", "low")
    assert "nested_runs" in jc.flags
    idf.apply_reads(jc, [rd.ReadEvidence(split_reads=12, split_pos=1_200_000, spanning=0)],
                    rd.ReadParams())
    assert (jc.action, jc.confidence) == ("break", "high")


def test_nested_junction_breaks_at_the_inner_run_edge():
    j = _nested_junction()
    (b,), _ = idf.locate_breaks(j, [], 10_000)
    assert (b.pos, b.lo, b.hi) == (1_200_000, 1_200_000, 1_200_000)
    units = [sis.UnitEvidence("u", "contradicts", "a", "", x_left=1_190_000)]
    (b,), _ = idf.locate_breaks(j, units, 10_000)
    assert (b.pos, b.lo, b.hi) == (1_190_000, 1_190_000, 1_200_000)
    region = sis.build_regions({"asm": [j]}, 300_000)[0]
    assert (region.start, region.end) == (900_000, 1_400_000)


def test_both_edges_of_a_nested_run_need_reads():
    blocks = [
        blk("q", "chr7A", "+", 0, 2_000_000, 0, 2_000_000, union=1_700_000, length=6_000_000),
        blk("q", "chr9A", "+", 1_200_000, 1_400_000, 5_000_000, 5_200_000, length=6_000_000),
        blk("q", "chr7A", "+", 2_100_000, 6_000_000, 2_100_000, 6_000_000, length=6_000_000),
    ]
    j1, j2 = find_junctions({"q": blocks})
    assert sis.nested(j1) and not sis.nested(j2)
    units = [sis.UnitEvidence(f"u{i}", "contradicts", "a", "b", x_left=1_390_000,
                              x_right=1_410_000, left_continues=True, right_continues=True)
             for i in range(4)]
    calls = [idf.decide("asm", j, units, idf.IdentifyParams(), []) for j in (j1, j2)]
    assert [c.action for c in calls] == ["review", "break"]
    idf.mark_nested_edges(calls)
    assert [c.action for c in calls] == ["review", "review"]
    assert all("nested_runs" in c.flags for c in calls)


# ---------------------------------------------------------------------------
# Reads
# ---------------------------------------------------------------------------
def test_apply_reads_overrides_action():
    p = rd.ReadParams()
    jc = idf.decide("asm", _junction(), [], idf.IdentifyParams(), [])
    idf.apply_reads(jc, [rd.ReadEvidence(split_reads=12, split_pos=2_951_755, spanning=0)], p)
    assert (jc.action, jc.confidence) == ("break", "high")
    assert jc.breaks[0].pos == 2_951_755

    jc = idf.decide("asm", _junction(), _units(["contradicts"] * 3), idf.IdentifyParams(), [])
    idf.apply_reads(jc, [rd.ReadEvidence(split_reads=0, spanning=20)], p)
    assert jc.action == "keep" and "reads_span" in jc.flags

    # reads that both split and span: a sister-called break goes to review,
    # the position stays, and a keep stays a keep
    jc = idf.decide("asm", _junction(), _units(["contradicts"] * 3), idf.IdentifyParams(), [])
    assert jc.action == "break"
    pos = jc.breaks[0].pos
    idf.apply_reads(jc, [rd.ReadEvidence(split_reads=3, split_pos=pos + 6_000, spanning=2)], p)
    assert (jc.action, jc.confidence) == ("review", "low") and "reads_mixed" in jc.flags
    assert jc.breaks[0].pos == pos

    jc = idf.decide("asm", _junction(), _units(["carries"]), idf.IdentifyParams(), [])
    idf.apply_reads(jc, [rd.ReadEvidence(split_reads=15, split_pos=1, spanning=19)], p)
    assert jc.action == "keep" and "reads_mixed" in jc.flags


def test_cluster_below_the_split_share_withholds_a_read_keep():
    p = rd.ReadParams()
    # a cluster just below min_split_share, with as many reads spanning
    near = rd.ReadEvidence(split_reads=14, split_pos=2_955_000, split_through=16, spanning=15)
    assert not near.split_supported(p) and near.split_mixed(p)
    jc = idf.decide("asm", _junction(), _units(["contradicts"] * 3), idf.IdentifyParams(), [])
    assert (jc.action, jc.confidence) == ("break", "high")
    pos = jc.breaks[0].pos
    idf.apply_reads(jc, [near], p)
    assert (jc.action, jc.confidence) == ("review", "low")
    assert "reads_mixed" in jc.flags and "reads_span" not in jc.flags
    assert jc.breaks[0].pos == pos
    # a join the sisters carry stays kept
    jc = idf.decide("asm", _junction(), _units(["carries"] * 2), idf.IdentifyParams(), [])
    idf.apply_reads(jc, [near], p)
    assert (jc.action, jc.confidence) == ("keep", "high") and "reads_mixed" in jc.flags
    # below min_mixed_share (or fewer than min_split reads) the spanning reads keep it
    for ev in (rd.ReadEvidence(split_reads=5, split_pos=1, split_through=20, spanning=15),
               rd.ReadEvidence(split_reads=2, split_pos=1, split_through=0, spanning=15)):
        assert not ev.split_mixed(p)
        jc = idf.decide("asm", _junction(), _units(["contradicts"] * 3), idf.IdentifyParams(), [])
        idf.apply_reads(jc, [ev], p)
        assert jc.action == "keep" and "reads_span" in jc.flags
    # min_mixed_share at min_split_share: only a supported cluster withholds the keep
    jc = idf.decide("asm", _junction(), _units(["contradicts"] * 3), idf.IdentifyParams(), [])
    idf.apply_reads(jc, [near], rd.ReadParams(min_mixed_share=0.5))
    assert jc.action == "keep" and "reads_span" in jc.flags
    # fewer than min_spanning spanning reads: the reads decide nothing
    jc = idf.decide("asm", _junction(), _units(["contradicts"] * 3), idf.IdentifyParams(), [])
    idf.apply_reads(jc, [rd.ReadEvidence(split_reads=14, split_pos=1, split_through=16,
                                         spanning=2)], p)
    assert (jc.action, jc.confidence) == ("break", "high") and not jc.flags


def test_mixed_cluster_at_one_edge_withholds_a_read_keep():
    # a shared segment whose edges both have spanning reads: one edge's
    # cluster above min_split_share is not enough to break, but no keep
    p = rd.ReadParams()
    jc = idf.decide("asm", _junction(), _units(["contradicts"] * 3), idf.IdentifyParams(), [])
    b = jc.breaks[0]
    jc.breaks = [idf.Break(b.pos - 5_000, b.lo, b.pos - 5_000, "shared_left_edge"),
                 idf.Break(b.pos + 5_000, b.pos + 5_000, b.hi, "shared_right_edge")]
    jc.core = ("partner_shared", b.pos - 5_000, b.pos + 5_000)
    idf.apply_reads(jc, [rd.ReadEvidence(split_reads=10, split_pos=b.pos - 5_000,
                                         split_through=5, spanning=6),
                         rd.ReadEvidence(spanning=6)], p)
    assert (jc.action, jc.confidence) == ("review", "low") and "reads_mixed" in jc.flags


def test_read_keep_takes_its_confidence_from_the_reads():
    p = rd.ReadParams()
    clean = rd.ReadEvidence(spanning=12)
    few = rd.ReadEvidence(split_reads=4, split_pos=1, split_through=36, spanning=30)
    for statuses, before in ((["contradicts"] * 2, ("break", "medium")),
                             (["contradicts"] * 3, ("break", "high")),
                             ([], ("review", "low"))):
        for ev, conf in ((clean, "high"), (few, "medium")):
            jc = idf.decide("asm", _junction(), _units(statuses), idf.IdentifyParams(), [])
            assert (jc.action, jc.confidence) == before
            idf.apply_reads(jc, [ev], p)
            assert (jc.action, jc.confidence) == ("keep", conf) and "reads_span" in jc.flags
    # a join the sisters keep keeps the sisters' confidence
    jc = idf.decide("asm", _junction(), _units(["carries"]), idf.IdentifyParams(), [])
    assert (jc.action, jc.confidence) == ("keep", "medium")
    idf.apply_reads(jc, [clean], p)
    assert (jc.action, jc.confidence) == ("keep", "medium")


def _array_contig(seed=7):
    """30 kb unique, a 40,160 bp array of a 251 bp unit (1% substitutions), 30 kb unique."""
    rng = random.Random(seed)
    unit = "".join(rng.choice("ACGT") for _ in range(251))
    arr = "".join(c if rng.random() > 0.01 else rng.choice("ACGT") for c in unit * 160)
    left = "".join(rng.choice("ACGT") for _ in range(30_000))
    right = "".join(rng.choice("ACGT") for _ in range(30_000))
    return left + arr + right


def test_tandem_run_finds_array():
    seq = _array_contig()
    p = rd.ReadParams()
    lo, hi = rd.tandem_run(seq, 50_000, p)
    assert 29_000 <= lo <= 31_000 and 69_000 <= hi <= 71_000
    assert rd.tandem_run(seq, 31_500, p) == (lo, hi)      # near the edge
    assert rd.tandem_run(seq, 10_000, p) is None
    assert rd.tandem_run(seq, 85_000, p) is None


def test_mark_tandem_flags_break():
    seq = _array_contig()
    jc = idf.decide("asm", _junction(), _units(["contradicts"] * 3), idf.IdentifyParams(), [])
    jc.breaks[0].pos = 50_000
    idf.mark_tandem(jc, seq, rd.ReadParams())
    assert jc.breaks[0].tandem is not None and "tandem_repeat" in jc.flags
    row = idf.call_rows(jc)[0]
    assert row["tandem_start"] and "tandem array" in row["evidence"]


def test_telomere_arrays_merge_runs_per_strand():
    from dnadis.detection.telomere import telomere_arrays
    fwd = "TTTAGGG" * 50 + "TTCAGGG" + "TTTAGGG" * 50     # one variant repeat
    rev = "CCCTAAA" * 20
    seq = "ACGT" * 250 + fwd + "ACGT" * 500 + rev
    arrays = telomere_arrays(seq, offset=10)
    assert [(a[0], a[1], a[2], a[3]) for a in arrays] == [
        (1_010, 1_010 + len(fwd), 700, "+"),
        (1_010 + len(fwd) + 2_000, 1_010 + len(fwd) + 2_000 + 140, 140, "-"),
    ]


def _telomere_contig(arrays):
    """A 5.6 Mb contig without telomere repeats, with (position, strand, copies) arrays."""
    seq = list("ACGT" * 1_400_000)
    for pos, strand, n in arrays:
        unit = "TTTAGGG" if strand == "+" else "CCCTAAA"
        seq[pos:pos + 7 * n] = unit * n
    return "".join(seq)


@pytest.mark.parametrize("arrays, side, pos", [
    ([(2_945_000, "-", 300)], "right", 2_945_000),            # right side starts with a telomere
    ([(2_955_000 - 2_100, "+", 300)], "left", 2_955_000),      # left side ends with one
    ([(2_946_000, "+", 300), (2_948_200, "-", 300)], "both", 2_948_100),
])
def test_mark_telomere_at_break(arrays, side, pos):
    jc = idf.decide("asm", _junction(), _units(["contradicts"] * 2), idf.IdentifyParams(), [])
    assert (jc.call, jc.confidence) == ("misjoin", "medium")
    idf.mark_telomere(jc, _telomere_contig(arrays), idf.IdentifyParams())
    assert jc.telomere[0] == side and jc.breaks[0].pos == pos
    # the array places the break; a real fusion of chromosome ends carries one too
    assert jc.confidence == "medium" and "interstitial_telomere" in jc.flags
    row = idf.call_rows(jc)[0]
    assert row["telomere_side"] == side and row["telomere_bp"] in ("2100", "4200")
    assert "telomere array" in row["evidence"]


@pytest.mark.parametrize("arrays", [
    [(2_965_000, "+", 300)],     # right of the break, its chromosome end pointing away
    [(2_930_000, "-", 300)],     # left of the break, pointing away
    [(2_950_000, "-", 100)],     # 700 bp: too short
    [(2_900_000, "-", 300)],     # beyond the window
])
def test_mark_telomere_ignores_arrays_not_at_a_chromosome_end(arrays):
    jc = idf.decide("asm", _junction(), _units(["contradicts"] * 2), idf.IdentifyParams(), [])
    idf.mark_telomere(jc, _telomere_contig(arrays), idf.IdentifyParams())
    assert jc.telomere is None and jc.confidence == "medium" and jc.breaks[0].pos == 2_950_000


def test_mark_telomere_keeps_a_demoted_call_low():
    jc = idf.decide("asm", _junction(), _units(["contradicts"] * 2), idf.IdentifyParams(), [])
    jc.action, jc.confidence = "review", "low"      # e.g. nested or sparse sides
    idf.mark_telomere(jc, _telomere_contig([(2_945_000, "-", 300)]), idf.IdentifyParams())
    assert (jc.action, jc.confidence) == ("review", "low")
    assert "interstitial_telomere" in jc.flags


def test_mark_telomere_keeps_a_sister_supported_join():
    jc = idf.decide("asm", _junction(), _units(["carries"] * 2), idf.IdentifyParams(), [])
    idf.mark_telomere(jc, _telomere_contig([(2_945_000, "-", 300)]), idf.IdentifyParams())
    assert (jc.action, jc.telomere[0]) == ("keep", "right")
    assert "interstitial_telomere" in jc.flags


def test_read_evidence_inside_tandem_array(tmp_path):
    pysam = pytest.importorskip("pysam")
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "ctg", "LN": 100_000}]}
    path = tmp_path / "r.bam"
    reads = []
    # reads that lie inside the array (30-70 kb) and cover the break at 50 kb
    for k in range(4):
        reads.append((f"inside{k}", 32_000 + k, [(0, 36_000)]))
    # reads clipped inside the array, as reads from another array would be
    for k in range(5):
        reads.append((f"clip{k}", 55_000 + k, [(4, 8_000), (0, 25_000)]))
    # reads clipped at the array edge, and one read across the whole array
    for k in range(3):
        reads.append((f"edge{k}", 70_000, [(4, 5_000), (0, 10_000)]))
    reads.append(("across", 25_000, [(0, 50_000)]))
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        for name, start, cigar in sorted(reads, key=lambda x: x[1]):
            a = pysam.AlignedSegment()
            a.query_name = name
            a.query_sequence = "A" * sum(n for op, n in cigar if op in (0, 4))
            a.reference_id = 0
            a.reference_start = start
            a.cigartuples = cigar
            a.mapping_quality = 60
            out.write(a)
    pysam.index(str(path))
    bam = rd.open_alignments(path)
    p = rd.ReadParams()
    plain = rd.read_evidence(bam, "ctg", 49_000, 62_000, 50_000, 50_000, p)
    assert (plain.split_reads, plain.split_pos, plain.spanning) == (5, 55_002, 5)
    ev = rd.read_evidence(bam, "ctg", 49_000, 62_000, 50_000, 50_000, p, repeat=(30_000, 70_000))
    assert ev.spanning == 1          # only "across" covers the array plus flank
    ev = rd.read_evidence(bam, "ctg", 49_000, 72_000, 50_000, 50_000, p, repeat=(30_000, 70_000))
    assert (ev.split_reads, ev.split_pos) == (3, 70_000)


def test_read_evidence_from_bam(tmp_path):
    pysam = pytest.importorskip("pysam")
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "ctg", "LN": 100_000}]}
    path = tmp_path / "r.bam"
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        reads = []
        # five reads clipped at 50,000 (aligned left of it), three spanning reads
        for k in range(5):
            reads.append((f"split{k}", 40_000 + k * 10, [(0, 10_000 - k * 10), (4, 3_000)]))
        for k in range(3):
            reads.append((f"span{k}", 45_000 + k, [(0, 10_000)]))
        for name, start, cigar in sorted(reads, key=lambda x: x[1]):
            a = pysam.AlignedSegment()
            a.query_name = name
            qlen = sum(n for op, n in cigar if op in (0, 4))
            a.query_sequence = "A" * qlen
            a.reference_id = 0
            a.reference_start = start
            a.cigartuples = cigar
            a.mapping_quality = 60
            out.write(a)
    pysam.index(str(path))
    bam = rd.open_alignments(path)
    ev = rd.read_evidence(bam, "ctg", 49_000, 51_000, 50_000, 50_000, rd.ReadParams())
    assert (ev.split_reads, ev.split_pos, ev.spanning) == (5, 50_000, 3)
    assert rd.read_evidence(bam, "other", 0, 1, 0, 1, rd.ReadParams()) is None



def _write_bam(path, reads, length=200_000):
    """Indexed BAM of (name, start, cigar) primary alignments at MAPQ 60."""
    pysam = pytest.importorskip("pysam")
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "ctg", "LN": length}]}
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        for name, start, cigar in sorted(reads, key=lambda x: x[1]):
            a = pysam.AlignedSegment()
            a.query_name = name
            a.query_sequence = "A" * sum(n for op, n in cigar if op in (0, 4))
            a.reference_id = 0
            a.reference_start = start
            a.cigartuples = cigar
            a.mapping_quality = 60
            out.write(a)
    pysam.index(str(path))
    return rd.open_alignments(path)


def _swap_reads(rep=(100_000, 111_000), cross=0, read=20_000, step=500, length=300_000):
    """Reads of a contig joined through a repeat copy: those from the left
    end (clipped) at its far edge, those from the right start at its near
    edge, except *cross* reads across it."""
    reads = []
    for k, s in enumerate(range(0, length - read, step)):
        lo, hi = s, s + read
        if lo < rep[0] and hi > rep[1]:             # would cross: ends at an edge
            lo, hi = (lo, rep[1]) if k % 2 else (rep[0], hi)
        cigar = [(0, hi - lo)]
        if hi - lo < read:
            clip = (4, read - (hi - lo))
            cigar = cigar + [clip] if hi == rep[1] else [clip] + cigar
        reads.append((f"r{k}", lo, cigar))
    return reads + [(f"x{i}", rep[0] - 3_000 - i, [(0, read)]) for i in range(cross)]


def test_reads_to_both_edges_of_a_repeat_do_not_cross_it(tmp_path):
    p, rep = rd.ReadParams(min_split=10), (100_000, 111_000)
    for cross, keep in ((0, None), (1, "medium"), (3, "high")):
        bam = _write_bam(tmp_path / f"r{cross}.bam", _swap_reads(rep, cross), length=300_000)
        assert rd.spanning_reads(bam, "ctg", *rep, p) == cross
        ev = rd.read_evidence(bam, "ctg", *rep, *rep, p)
        assert ev.spanning >= p.min_spanning                # every point has reads
        assert 5_000 < ev.window_bp <= 11_000
        jc = idf.decide("asm", _junction(), _units(["contradicts"] * 3), idf.IdentifyParams(), [])
        before = (jc.action, jc.confidence)
        idf.apply_reads(jc, [ev], p)
        if keep is None:
            assert ev.uncrossed and (jc.action, jc.confidence) == before
            assert "reads_uncrossed" in jc.flags and "reads_span" not in jc.flags
            assert "(0 across the least crossed" in idf.call_rows(jc)[0]["evidence"]
            # nor does it hold a break as sequence placed at low MAPQ
            w = rd.read_power(bam, "ctg", 300_000, *rep, p)
            assert w.crossing_low == 0 and w.crossing_any >= 3
        else:
            assert not ev.uncrossed and (jc.action, jc.confidence) == ("keep", keep)
            assert "reads_span" in jc.flags
        # a join the sisters carry keeps their call and confidence
        jc = idf.decide("asm", _junction(), _units(["carries"] * 2), idf.IdentifyParams(), [])
        idf.apply_reads(jc, [ev], p)
        assert (jc.action, jc.confidence) == ("keep", "high")


def test_chance_gap_between_reads_is_not_an_uncrossed_window(tmp_path):
    """Reads that end around a window without being clipped leave it
    uncrossed by chance, and the reads through every point keep the join."""
    p, rep = rd.ReadParams(min_split=10), (100_000, 111_000)
    swap = _swap_reads(rep)
    for n_cut in (0, 1, 2):
        # reads from the left, clipped at the far edge of the repeat
        cut = [i for i, r in enumerate(swap) if r[2][-1][0] == 4 and r[2][-1][1] >= 3_000][:n_cut]
        reads = [r if i in cut else (r[0], r[1], [c for c in r[2] if c[0] == 0])
                 for i, r in enumerate(swap)]
        bam = _write_bam(tmp_path / f"g{n_cut}.bam", reads, length=300_000)
        assert rd.window_reads(bam, "ctg", *rep, 11_000, replace(p, cross_min_cut=0)) == 0
        ev = rd.read_evidence(bam, "ctg", *rep, *rep, p)
        assert ev.uncrossed == (n_cut == 2)
        jc = idf.decide("asm", _junction(), _units(["contradicts"] * 3), idf.IdentifyParams(), [])
        idf.apply_reads(jc, [ev], p)
        assert ("reads_span" in jc.flags) == (n_cut < 2)
        assert ((jc.action, jc.confidence) == ("keep", "high")) == (n_cut < 2)


def test_uncrossed_repeat_beside_a_second_wrong_join(tmp_path):
    """Another junction 10 kb from the interval, where reads stop too, does
    not narrow the window until reads cross it inside the repeat."""
    p, rep, cut = rd.ReadParams(), (100_000, 111_000), 121_000
    reads = []
    for name, lo, cigar in _swap_reads(rep):
        hi = lo + sum(n for op, n in cigar if op == 0)
        if lo < cut - 1_000 and hi > cut + 1_000:
            cigar = cigar[:-1] + [(0, cut - lo), (4, hi - cut)]
        reads.append((name, lo, cigar))
    bam = _write_bam(tmp_path / "two.bam", reads, length=300_000)
    ev = rd.read_evidence(bam, "ctg", *rep, *rep, p, keep_out=[(cut, cut + 500)])
    assert ev.spanning >= p.min_spanning and ev.uncrossed


def _flank_junction(left_end=100_000, right_start=200_000, length=600_000):
    (j,) = find_junctions({"ctg": [
        blk("ctg", "chr10A", "+", 0, left_end, 2_000_000, 2_000_000 + left_end, length=length),
        blk("ctg", "chr15A", "+", right_start, length, 8_000_000,
            8_000_000 + length - right_start, length=length)]})
    return j


def _between_flanks(tmp_path, skip, breaks, call="misjoin", gaps=()):
    """A sister-contradicted junction (flanks at 100 and 200 kb) with reads of
    20 kb every 1 kb, those over *skip* at MAPQ 0, after the read rules."""
    length = 600_000
    reads = _tiled_reads(length)
    if skip:
        reads = [(n, s, k, 0 if s < skip[1] and s + k > skip[0] else q) for n, s, k, q in reads]
    bam = _write_tiled_bam(tmp_path / "r.bam", reads, length)
    p = rd.ReadParams()
    jc = idf.decide("asm", _flank_junction(), _units(["contradicts"] * 4), idf.IdentifyParams(), [])
    jc.breaks, jc.call = breaks, call
    jc.core = ("shared", breaks[0].pos, breaks[1].pos) if len(breaks) == 2 else None
    evs = idf._call_read_evidence(bam, jc, [], p, "asm")
    keeps = idf._reads_would_keep(jc, evs, p)
    idf.use_reads(bam, jc, evs, None, [], gaps, [], p, idf.IdentifyParams(), "asm")
    return jc, bam, keeps


def test_uncrossed_stretches(tmp_path):
    length = 300_000
    bam = _write_tiled_bam(tmp_path / "r.bam", _tiled_reads(length, skip=(120_000, 130_000)), length)
    p = rd.ReadParams()
    ((a, b),) = rd.uncrossed_stretches(bam, "ctg", 50_000, 250_000, p)
    # fewer than three reads run through with 2 kb on each side
    assert 114_000 <= a <= 118_000 and 132_000 <= b <= 136_000
    assert rd.tiled_reads(bam, "ctg", 50_000, a - 1, p) >= p.min_spanning
    assert rd.tiled_reads(bam, "ctg", b + 1, 250_000, p) >= p.min_spanning
    assert rd.uncrossed_stretches(bam, "ctg", 150_000, 250_000, p) == []
    # no reads at all: the whole stretch
    assert rd.uncrossed_stretches(bam, "ctg", 122_000, 128_000, p) == [(122_000, 128_000)]


def test_reads_beside_an_array_do_not_keep_the_join(tmp_path):
    """Sister chains put the break beside a repeat array between the flanks:
    reads run through the interval, but none is placed across the array."""
    array = (120_000, 140_000)
    jc, bam, keeps = _between_flanks(tmp_path, array, [idf.Break(170_500, 170_000, 171_000, "single")])
    assert keeps                                    # judged on the interval alone
    assert (jc.call, jc.action) == ("misjoin", "break")
    assert "reads_uncrossed_flanks" in jc.flags and "reads_span" not in jc.flags
    (b,) = jc.breaks
    assert array[0] < b.pos < array[1]              # the break is in the array
    assert b.lo < array[0] and b.hi == 171_000      # and its interval holds both
    assert jc.sister_interval == (170_000, 171_000)
    ev = idf.call_rows(jc)[0]["evidence"]
    assert "break interval widened over it from 170,000-171,000" in ev
    # the reads are there, at MAPQ 0: no evidence that the join is absent
    jc.power = idf.break_power(bam, jc, None, [], [], idf.IdentifyParams(), "asm")
    idf.apply_read_power(jc, True, idf.IdentifyParams())
    assert (jc.action, jc.confidence) == ("break", "medium") and "reads_absent" not in jc.flags


def test_reads_through_every_point_between_the_flanks_keep_the_join(tmp_path):
    for skip in (None, (300_000, 320_000)):         # an array outside the flanks
        jc, _, _ = _between_flanks(tmp_path, skip, [idf.Break(170_500, 170_000, 171_000, "single")])
        assert (jc.action, jc.confidence) == ("keep", "high") and "reads_span" in jc.flags
        assert not jc.uncrossed and [(b.lo, b.hi) for b in jc.breaks] == [(170_000, 171_000)]


def test_repeat_segment_beside_an_array_becomes_one_break(tmp_path):
    edges = [idf.Break(170_000, 170_000, 170_000, "shared_left_edge"),
             idf.Break(173_000, 173_000, 173_000, "shared_right_edge")]
    jc, _, keeps = _between_flanks(tmp_path, (120_000, 140_000), edges, "repeat_misjoin")
    assert keeps and (jc.call, jc.action) == ("misjoin", "break")
    assert [b.kind for b in jc.breaks] == ["single"] and jc.breaks[0].hi == 173_000


def test_interval_is_not_widened_over_a_scaffold_gap(tmp_path):
    jc, _, keeps = _between_flanks(tmp_path, (120_000, 140_000),
                                   [idf.Break(170_500, 170_000, 171_000, "single")],
                                   gaps=[(129_000, 129_100)])
    # the wrong join can be at the gap or in the array around it
    assert keeps and (jc.action, jc.confidence) == ("review", "low") and jc.beside_gap
    assert "reads_uncrossed_flanks" in jc.flags and "reads_span" not in jc.flags
    assert "scaffold_gap" not in jc.flags
    assert "not the only place a wrong join can be" in idf.call_rows(jc)[0]["evidence"]
    assert [(b.pos, b.lo, b.hi) for b in jc.breaks] == [(170_500, 170_000, 171_000)]


def _flank_call(tmp_path, reads, clipped=(), seq=None, gaps=(), hic=False, flags=(), **settings):
    """The final call of a sister-contradicted junction (flanks at 100 and
    200 kb, sister interval 178.0-178.5 kb) that reads would keep on that
    interval: *reads* as ``_tiled_reads()`` gives them, and 20 kb reads
    clipped at each position of *clipped* that go on elsewhere.  *hic*: Hi-C
    contradicts the join; *settings*: ``IdentifyParams`` fields; a call with
    *flags* is held for review by them."""
    from dnadis.misjoin import hic as mh
    pysam = pytest.importorskip("pysam")
    length = 600_000
    header = {"HD": {"VN": "1.6", "SO": "coordinate"},
              "SQ": [{"SN": "ctg", "LN": length}, {"SN": "other", "LN": length}]}
    recs = [(s, n, k, q, None) for n, s, k, q in reads]
    recs += [(x - 6_000 - i, f"c{i}", 20_000, 60, x) for i, x in enumerate(clipped)]
    path = tmp_path / "r.bam"
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        for s, n, k, q, x in sorted(recs, key=lambda r: r[:2]):
            a = pysam.AlignedSegment()
            a.query_name, a.query_sequence, a.reference_id = n, "A" * k, 0
            a.reference_start, a.mapping_quality, a.cigartuples = s, q, [(0, k)]
            if x is not None:
                m = x - s
                a.cigartuples = [(0, m), (4, k - m)]
                a.set_tag("SA", f"other,1000,+,{m}S{k - m}M,60,0;")
            out.write(a)
    pysam.index(str(path))
    bam = rd.open_alignments(path)
    params, p = idf.IdentifyParams(**settings), rd.ReadParams()
    jc = idf.decide("asm", _flank_junction(), _units(["contradicts"] * 4), params, [])
    if flags:
        jc.flags, jc.action, jc.confidence = list(flags), "review", "low"
    jc.breaks, jc.core = [idf.Break(178_250, 178_000, 178_500, "single")], None
    evs = idf._call_read_evidence(bam, jc, [], p, "asm", gaps)
    assert idf._reads_would_keep(jc, evs, p)
    idf.use_reads(bam, jc, evs, seq, [], gaps, [], p, params, "asm")
    if idf._needs_power(jc, hic):
        jc.power = idf.break_power(bam, jc, seq, gaps, [], params, "asm")
    idf.mark_low_mapq_span(jc, params)
    if hic:
        _contradicting_hic(jc)
        mh.apply_hic(jc, params.keep_scaffold_gaps)
    idf.apply_read_power(jc, True, params)
    return jc


def _mapq_over(lo, hi, q, reads=None):
    """*reads* (default: 20 kb reads every 1 kb) with MAPQ *q* over [lo, hi)."""
    return [(n, s, k, q if s < hi and s + k > lo else m)
            for n, s, k, m in reads or _tiled_reads(600_000)]


@pytest.mark.parametrize("pos", [
    99_000,         # just outside the flanks
    128_000,        # where reads do not run through
    163_000,        # where they do: a heterozygous site
])
def test_split_reads_do_not_confirm_a_widened_break(tmp_path, pos):
    reads = _mapq_over(98_000, 135_000, 0)
    jc = _flank_call(tmp_path, reads, clipped=[pos] * 20)
    assert (jc.action, jc.confidence) == ("break", "medium") and "reads_split" not in jc.flags
    assert 100_000 < jc.breaks[0].pos < 137_000


def test_low_mapq_reads_through_a_widened_interval_hold_the_break(tmp_path):
    jc = _flank_call(tmp_path, _mapq_over(120_000, 135_000, 5), clipped=[128_000] * 5)
    assert jc.action == "review"
    assert {"reads_uncrossed_flanks", "reads_span_low_mapq"} <= set(jc.flags)


def test_missing_reads_do_not_confirm_a_widened_break(tmp_path):
    jc = _flank_call(tmp_path, _tiled_reads(600_000, step=700, skip=(152_000, 155_000)))
    assert (jc.action, jc.confidence) == ("break", "medium") and "reads_absent" in jc.flags


def test_chance_dip_between_the_flanks_does_not_undo_a_keep(tmp_path):
    # 15x of 15 kb reads at random places, seeds with a dip below three reads
    dips = 0
    for seed in range(40):
        rng = random.Random(seed)
        reads = [(f"r{i}", rng.randrange(585_000), 15_000, 60) for i in range(600)]
        bam = _write_tiled_bam(tmp_path / f"{seed}.bam", reads, 600_000)
        p = rd.ReadParams()
        runs = rd.uncrossed_stretches(bam, "ctg", 100_000, 500_000, p)
        for s, e in runs:
            dips += 1
            assert rd.stretch_chance(bam, "ctg", 600_000, s, e, 100_000, 500_000, p) > 0.05
        bam.close()
    assert dips >= 3
    # reads missing over 30 kb at that depth are not chance
    reads = [r for r in reads if r[1] + r[2] < 200_000 or r[1] > 230_000]
    bam = _write_tiled_bam(tmp_path / "m.bam", reads, 600_000)
    s, e = max(rd.uncrossed_stretches(bam, "ctg", 100_000, 500_000, p), key=lambda r: r[1] - r[0])
    assert rd.stretch_chance(bam, "ctg", 600_000, s, e, 100_000, 500_000, p) < 1e-6


@pytest.mark.parametrize("beside", [0.4, 0.05])
def test_reads_that_place_badly_between_the_flanks_do_not_undo_a_keep(tmp_path, beside):
    # 20x of 15 kb reads, 40% of those between the flanks at MAPQ 0 at random,
    # and as many or few beside them: fewer run through any point than their
    # depth says
    p, dips, counted = rd.ReadParams(), 0, 0
    for seed in range(20):
        rng = random.Random(seed)
        starts = [rng.randrange(585_000) for _ in range(800)]
        reads = [(f"r{i}", x, 15_000,
                  0 if rng.random() < (0.4 if 200_000 < x + 7_500 < 400_000 else beside) else 60)
                 for i, x in enumerate(starts)]
        bam = _write_tiled_bam(tmp_path / f"{seed}.bam", reads, 600_000)
        chances = [rd.stretch_chance(bam, "ctg", 600_000, s, e, 200_000, 400_000, p)
                   for s, e in rd.uncrossed_stretches(bam, "ctg", 200_000, 400_000, p)]
        dips += bool(chances)
        counted += any(c <= 0.05 for c in chances)
        bam.close()
    assert dips >= 5 and counted <= 1


def test_reads_that_place_badly_between_near_flanks_do_not_undo_a_keep(tmp_path):
    # 12.5x of 15 kb reads, half of those over a 10 kb hull at MAPQ 0 at
    # random: too little of it is left outside a dip to show how reads place
    p, lo, hi, dips, counted = rd.ReadParams(), 295_000, 305_000, 0, 0
    for seed in range(40):
        rng = random.Random(seed)
        starts = [rng.randrange(585_000) for _ in range(500)]
        reads = [(f"r{i}", x, 15_000,
                  0 if rng.random() < (0.5 if lo - 5_000 < x + 7_500 < hi + 5_000 else 0.05) else 60)
                 for i, x in enumerate(starts)]
        bam = _write_tiled_bam(tmp_path / f"{seed}.bam", reads, 600_000)
        chances = [rd.stretch_chance(bam, "ctg", 600_000, s, e, lo, hi, p)
                   for s, e in rd.uncrossed_stretches(bam, "ctg", lo, hi, p)]
        dips += bool(chances)
        counted += any(c <= 0.05 for c in chances)
        bam.close()
    assert dips >= 10 and counted <= 1
    # an array filling the hull, no read placed over it, is not chance
    reads = _mapq_over(296_000, 304_000, 0)
    bam = _write_tiled_bam(tmp_path / "array.bam", reads, 600_000)
    (run,) = rd.uncrossed_stretches(bam, "ctg", lo, hi, p)
    assert rd.stretch_chance(bam, "ctg", 600_000, *run, lo, hi, p) < 0.01


@pytest.mark.parametrize("side", [(200_000, 320_000), (0, 98_000)])
def test_uncrossed_array_beside_a_flank_where_reads_place_badly(tmp_path, side):
    # reads place at MAPQ 0 along one flank: that is no lack of read depth
    jc = _flank_call(tmp_path, _mapq_over(120_000, 135_000, 0, _mapq_over(*side, 0)))
    assert (jc.action, jc.confidence) == ("break", "medium")
    assert (116_001, 138_999) in jc.uncrossed and jc.sister_interval


def test_split_reads_tell_a_wrong_join_from_a_dip_in_read_depth(tmp_path):
    # 8x of 20 kb reads, those at 150 kb cut there; then two of them split
    x = 150_000
    reads = [(n, s, min(k, x - s) if s < x else k, q)
             for n, s, k, q in _tiled_reads(600_000, step=2_500)]
    (tmp_path / "a").mkdir()
    (tmp_path / "b").mkdir()
    bam = _write_tiled_bam(tmp_path / "a" / "x.bam", reads, 600_000)
    p = rd.ReadParams()
    (run,) = [r for r in rd.uncrossed_stretches(bam, "ctg", 100_000, 200_000, p) if r[0] <= x <= r[1]]
    limit = idf.IdentifyParams().absence_max_p
    assert rd.stretch_chance(bam, "ctg", 600_000, *run, 100_000, 200_000, p) > limit
    jc = _flank_call(tmp_path / "a", reads)
    assert (jc.action, jc.confidence) == ("keep", "high") and not jc.uncrossed
    jc = _flank_call(tmp_path / "b", reads, clipped=[x] * p.cross_min_cut)
    assert (jc.action, jc.confidence) == ("break", "medium") and jc.uncrossed == [run]


def _cut_at_gap(reads, gap):
    out = []
    for n, s, k, q in reads:                    # reads end at the gap
        if s < gap[0]:
            k = min(k, gap[0] - s)
        elif s < gap[1]:
            s, k = gap[1], s + k - gap[1]
        out.append((n, s, k, q))
    return out


@pytest.mark.parametrize("hic, settings, action, confidence", [
    (False, {}, "review", "low"),                       # a join the scaffolder made
    (False, {"break_scaffold_gaps": True}, "break", "medium"),
    (True, {}, "break", "high"),
    (True, {"keep_scaffold_gaps": True}, "review", "low"),
])
def test_break_moves_to_the_one_place_reads_do_not_run_through(
        tmp_path, hic, settings, action, confidence):
    gap = (129_000, 129_100)
    jc = _flank_call(tmp_path, _cut_at_gap(_tiled_reads(600_000), gap), gaps=[gap], hic=hic,
                     **settings)
    assert (jc.call, jc.action, jc.confidence) == ("misjoin", action, confidence)
    assert [(b.pos, b.lo, b.hi, b.kind) for b in jc.breaks] == [(*gap[:1], *gap, "scaffold_gap")]
    assert {"scaffold_gap", "reads_uncrossed_flanks"} <= set(jc.flags) and jc.power == []
    assert "reads_span" not in jc.flags
    ev = idf.call_rows(jc)[0]["evidence"]
    assert "break moved to the scaffold gap in it from 178,000-178,500" in ev
    assert "100 bp scaffold gap" in ev


@pytest.mark.parametrize("hic", [False, True])
@pytest.mark.parametrize("flags", [(), ("nested_runs",)])
def test_break_is_held_where_a_scaffold_gap_is_not_the_only_place(tmp_path, hic, flags):
    gap, gap2 = (129_000, 129_100), (160_000, 160_100)
    cut = _cut_at_gap(_tiled_reads(600_000), gap)
    cases = {
        "gap in an array": (_cut_at_gap(_mapq_over(120_000, 140_000, 0), gap), [gap]),
        "gap and an array": (_mapq_over(150_000, 165_000, 0, cut), [gap]),
        "two gaps": (_cut_at_gap(cut, gap2), [gap, gap2]),
    }
    for name, (reads, gaps) in cases.items():
        (tmp_path / name).mkdir()
        jc = _flank_call(tmp_path / name, reads, gaps=gaps, hic=hic, flags=flags,
                         break_scaffold_gaps=not hic)
        assert (jc.call, jc.action, jc.confidence) == ("misjoin", "review", "low"), name
        assert jc.beside_gap and jc.power == [] and "scaffold_gap" not in jc.flags, name


def _through_shared_repeat(reads, rep):
    """*reads* at a wrong join through the repeat *rep*, which another contig
    shares: those of each side run to its far edge."""
    out = []
    for n, s, k, q in reads:
        if s < rep[0] and s + k > rep[1]:
            out += [(n + "l", s, rep[1] - s, q), (n + "r", rep[0], s + k - rep[0], q)]
        else:
            out.append((n, s, k, q))
    return out


@pytest.mark.parametrize("n_split, held", [(1, False), (2, True), (6, True)])
@pytest.mark.parametrize("hic", [False, True])
def test_break_does_not_move_to_a_gap_when_reads_split_elsewhere(tmp_path, n_split, held, hic):
    gap, rep = (129_000, 129_100), (150_000, 164_000)
    reads = _cut_at_gap(_through_shared_repeat(_tiled_reads(600_000), rep), gap)
    jc = _flank_call(tmp_path, reads, clipped=[rep[1]] * n_split, gaps=[gap], hic=hic,
                     break_scaffold_gaps=not hic)
    # reads run through the repeat: only the gap is uncrossed
    assert len(jc.uncrossed) == 1 and jc.uncrossed[0][0] < gap[0] < jc.uncrossed[0][1]
    if held:
        assert (jc.action, jc.confidence) == ("review", "low") and jc.beside_gap
        assert [b.kind for b in jc.breaks] == ["single"] and "scaffold_gap" not in jc.flags
    else:
        assert jc.action == "break" and [b.kind for b in jc.breaks] == ["scaffold_gap"]


@pytest.mark.parametrize("at", [129_000, 98_500])
def test_reads_split_at_a_gap_do_not_hold_the_break(tmp_path, at):
    # reads end at the gap the break moves to, and at one just outside the flanks
    gaps = [(98_500, 98_600), (129_000, 129_100)]
    jc = _flank_call(tmp_path, _cut_at_gap(_tiled_reads(600_000), gaps[1]), clipped=[at] * 6,
                     gaps=gaps, hic=True)
    assert (jc.action, jc.confidence) == ("break", "high")
    assert [(b.pos, b.kind) for b in jc.breaks] == [(129_000, "scaffold_gap")]


def test_scaffold_gap_just_outside_the_flanks_does_not_undo_a_keep(tmp_path):
    gap = (98_500, 98_600)
    reads = _cut_at_gap(_tiled_reads(600_000), gap)
    jc = _flank_call(tmp_path, reads, gaps=[gap])
    assert (jc.action, jc.confidence) == ("keep", "high") and not jc.uncrossed
    # reads also missing over an array beside that gap
    jc = _flank_call(tmp_path, _mapq_over(98_600, 135_000, 0, reads), gaps=[gap])
    assert (jc.action, jc.confidence) == ("break", "medium") and jc.sister_interval


def test_telomere_in_an_uncrossed_stretch_places_the_widened_break(tmp_path):
    rng = random.Random(4)
    array = "TTTAGGG" * 600
    reads = _mapq_over(120_000, 135_000, 0)
    seq = "".join(rng.choices("ACGT", k=600_000))
    end = 122_000 + len(array)
    jc = _flank_call(tmp_path, reads, seq=seq[:122_000] + array + seq[end:])
    assert "interstitial_telomere" in jc.flags and jc.telomere[0] == "left"
    assert abs(jc.breaks[0].pos - end) <= 10
    # an array that reads run through is not where the join is wrong
    jc = _flank_call(tmp_path, reads, seq=seq[:160_000] + array + seq[160_000 + len(array):])
    assert jc.telomere is None and 120_000 < jc.breaks[0].pos < 135_000


def test_unreadable_reads_between_the_flanks_leave_the_other_calls(monkeypatch, tmp_path, caplog):
    def fail(*a, **k):
        raise OSError("truncated file")
    length = 400_000
    root = tmp_path / "out"
    _write_assembly(root, "tgt", {"chr1A_f1": _rand(length, random.Random(5))}, [
        {"contig": "chr1A_f1", "original_name": "ctg", "classification": "chrom_assigned",
         "assigned_subgenome": "A", "length": length, "reversed": "no"}], [
        blk("ctg", "chr1A", "+", 0, 190_000, 0, 190_000, length=length),
        blk("ctg", "chr2A", "+", 210_000, length, 210_000, length, length=length)])
    _write_tiled_bam(tmp_path / "r.bam", _tiled_reads(length), length).close()

    def call():
        inputs = idf.IdentifyInputs(targets=sis.discover_assemblies(root), sisters={},
                                    bams={"tgt": tmp_path / "r.bam"})
        (jc,) = idf.identify(inputs, tmp_path / "work", idf.IdentifyParams(), threads=1,
                             use_sisters=False)["tgt"]
        return jc

    assert call().action == "keep"
    monkeypatch.setattr(rd, "uncrossed_stretches", fail)
    with caplog.at_level("WARNING"):
        jc = call()
    assert (jc.call, jc.action) == ("reference_only", "review") and jc.reads == []
    assert "reads between the flanks not read" in caplog.text


def test_join_the_sisters_carry_is_not_tested_between_the_flanks(tmp_path):
    jc = idf.decide("asm", _flank_junction(), _units(["carries"] * 2), idf.IdentifyParams(), [])
    ev = rd.ReadEvidence(spanning=9)
    assert not idf._reads_would_keep(jc, [ev] * len(jc.breaks), rd.ReadParams())


def test_window_reads_and_crossable_width(tmp_path):
    p = rd.ReadParams()
    # contiguous: 20 kb reads every 1 kb run through 16 kb each, so 16 - w/1000 cross w
    reads = [(f"r{s}", s, [(0, 20_000)]) for s in range(0, 280_001, 1_000)]
    bam = _write_bam(tmp_path / "even.bam", reads, length=300_000)
    w = rd.crossable_width(bam, "ctg", 300_000, 140_000, 180_000, p)
    assert 10_400 <= w <= 11_400
    # the more windows an interval holds, the more reads each needs
    assert rd.crossable_width(bam, "ctg", 300_000, 140_000, 160_000, p) > w > rd.crossable_width(
        bam, "ctg", 300_000, 100_000, 200_000, p)
    assert rd.crossable_width(bam, "ctg", 300_000, 140_000, 180_000,
                              replace(p, cross_max_p=0.001)) < w
    assert rd.crossable_width(bam, "ctg", 300_000, 140_000, 143_000, p) == 3_000
    # no read is cut in any window
    assert rd.window_reads(bam, "ctg", 140_000, 180_000, w, p) is None
    p = replace(p, cross_min_cut=0)         # all windows
    assert rd.window_reads(bam, "ctg", 140_000, 180_000, 0, p) == rd.tiled_reads(
        bam, "ctg", 140_000, 180_000, p)
    assert rd.window_reads(bam, "ctg", 140_000, 180_000, w, p) >= 4
    # wider than the interval: reads across all of it
    assert rd.window_reads(bam, "ctg", 140_000, 145_000, 50_000, p) == rd.spanning_reads(
        bam, "ctg", 140_000, 145_000, p)
    # sides cut short by a gap or another junction are left out; none: not measured
    out = [(130_500, 139_000), (181_000, 190_000)]
    assert rd.crossable_width(bam, "ctg", 300_000, 140_000, 180_000, p, out[:1]) is not None
    assert rd.crossable_width(bam, "ctg", 300_000, 140_000, 180_000, p, out) is None
    # a side cut short does not narrow the window: only the window starts that
    # fit count, and a short side counts only without a longer one
    for cut in (11_000, 20_000, 40_000):
        right, left = (180_000 + cut, 181_000 + cut), (139_000 - cut, 140_000 - cut)
        assert rd.crossable_width(bam, "ctg", 300_000, 140_000, 180_000, p, [right]) == pytest.approx(
            w, abs=300)
        assert rd.crossable_width(bam, "ctg", 300_000, 140_000, 180_000, p,
                                  [left, right]) == pytest.approx(w, rel=0.2)
    # too few reads beside the interval to expect any across it
    thin = _write_bam(tmp_path / "thin.bam", reads[::8], length=300_000)
    assert rd.crossable_width(thin, "ctg", 300_000, 140_000, 180_000, p) == 0


def test_tiled_reads_need_every_point_of_the_interval(tmp_path):
    # reads tile 50-150 kb, three deep, except for a stretch at 100-110 kb
    # that only one read runs through
    reads = [(f"r{k}{s}", s + k * 100, [(0, 20_000)])
             for s in range(40_000, 150_000, 10_000) for k in range(3)
             if not 90_000 <= s <= 100_000]
    reads.append(("one", 95_000, [(0, 20_000)]))
    bam = _write_bam(tmp_path / "t.bam", reads)
    p = rd.ReadParams()
    assert rd.tiled_reads(bam, "ctg", 60_000, 80_000, p) >= 3
    assert rd.tiled_reads(bam, "ctg", 60_000, 140_000, p) == 1
    assert rd.tiled_reads(bam, "ctg", 190_000, 195_000, p) == 0
    ev = rd.read_evidence(bam, "ctg", 60_000, 140_000, 60_000, 140_000, p)
    assert ev.spanning == 1
    # the shared-segment rule: one read across all of it
    ev = rd.read_evidence(bam, "ctg", 60_000, 80_000, 60_000, 80_000, p, whole=True)
    assert ev.spanning == 0


def test_split_cluster_with_reads_running_through_is_not_a_break(tmp_path):
    # five reads end at 50 kb (clipped); 12 run through it
    reads = [(f"split{k}", 40_000 + k * 10, [(0, 10_000 - k * 10), (4, 3_000)]) for k in range(5)]
    reads += [(f"through{k}", 44_000 + k * 100, [(0, 12_000)]) for k in range(12)]
    bam = _write_bam(tmp_path / "s.bam", reads)
    p = rd.ReadParams()
    ev = rd.read_evidence(bam, "ctg", 49_000, 51_000, 49_000, 51_000, p)
    assert (ev.split_reads, ev.split_pos, ev.split_through) == (5, 50_000, 12)
    assert not ev.split_supported(p)
    assert rd.ReadEvidence(split_reads=5, split_through=4).split_supported(p)
    # sisters call a misjoin; the reads neither confirm nor refute it
    jc = idf.decide("asm", _junction(), _units(["contradicts"] * 3), idf.IdentifyParams(), [])
    jc.breaks[0].lo, jc.breaks[0].hi = 2_900_000, 3_000_000
    idf.apply_reads(jc, [rd.ReadEvidence(split_reads=80, split_pos=2_920_000,
                                         split_through=120, spanning=0)], p)
    assert jc.action == "break" and jc.breaks[0].pos == 2_950_000
    assert not {"reads_split", "reads_mixed", "reads_span"} & set(jc.flags)


def test_repeat_edges_take_split_reads_from_their_own_side(tmp_path):
    # shared segment 50,000-53,000: 8 reads end at its right edge, 4 at its left
    reads = [(f"r{k}", 40_000 + k * 10, [(0, 13_000 - k * 10), (4, 3_000)]) for k in range(8)]
    reads += [(f"l{k}", 50_000, [(4, 3_000), (0, 10_000)]) for k in range(4)]
    bam = _write_bam(tmp_path / "e.bam", reads)
    p = rd.ReadParams()
    breaks = idf._edges(50_000, 53_000)
    evs = [rd.read_evidence(bam, "ctg", b.lo, b.hi, 50_000, 53_000, p, None, True, bounds)
           for b, bounds in zip(breaks, idf._split_bounds(breaks))]
    assert [e.split_pos for e in evs] == [50_000, 53_000]
    # without bounds, both edges would take the larger cluster at 53,000
    assert rd.read_evidence(bam, "ctg", 50_000, 50_000, 50_000, 53_000, p,
                            None, True).split_pos == 53_000


def _repeat_call():
    jc = idf.decide("asm", _junction(), _units(["contradicts"] * 3), idf.IdentifyParams(), [])
    jc.call, jc.breaks, jc.core = "repeat_misjoin", idf._edges(50_000, 63_000), ("shared", 50_000, 63_000)
    return jc


def test_repeat_segment_split_at_one_edge_is_broken_there_only(tmp_path):
    # shared segment 50,000-63,000: reads from the left run into it and end at
    # 50,000 (clipped; their rest aligns elsewhere); reads from the right run
    # through 63,000 into the segment; no read covers the segment
    reads = [(f"l{k}", 50_000, [(4, 3_000), (0, 9_000 + k * 100)]) for k in range(8)]
    reads += [(f"t{k}", 40_000 + k * 500, [(0, 10_500)]) for k in range(2)]
    reads += [(f"r{k}", 55_000 + k * 200, [(0, 15_000)]) for k in range(10)]
    bam = _write_bam(tmp_path / "o.bam", reads)
    p = rd.ReadParams()
    jc = _repeat_call()
    evs = [rd.read_evidence(bam, "ctg", b.lo, b.hi, 50_000, 63_000, p, None, True, bounds,
                            idf.edge_window(b, [], p.flank))
           for b, bounds in zip(jc.breaks, idf._split_bounds(jc.breaks))]
    assert evs[0].split_supported(p) and not evs[1].split_supported(p)
    assert evs[1].edge_through == 10 and max(e.spanning for e in evs) == 0
    idf.apply_reads(jc, evs, p)
    assert (jc.call, jc.action, jc.confidence) == ("misjoin", "break", "high")
    assert [b.pos for b in jc.breaks] == [50_000] and len(jc.reads) == 1
    assert "reads_one_edge" in jc.flags and jc.kept_edge == (63_000, 10)
    rows = idf.call_rows(jc)
    assert [r["break_pos"] for r in rows] == ["50000"]
    assert "other edge of the segment (63,000) not broken: 10 reads run through it" in rows[0]["evidence"]
    assert "through the edge" not in rows[0]["evidence"]

    # repeat sequence continues 10 kb right of the segment: the reads through
    # 63,000 end inside it, so they do not place the segment and both edges stay
    runs = [(62_000, 73_000, 4)]
    assert idf.edge_window(jc.breaks[0], runs, p.flank) == (50_000, 50_000)
    jc = _repeat_call()
    assert idf.edge_window(jc.breaks[1], runs, p.flank) == (63_000, 73_000)
    evs = [rd.read_evidence(bam, "ctg", b.lo, b.hi, 50_000, 63_000, p, None, True, bounds,
                            idf.edge_window(b, runs, p.flank))
           for b, bounds in zip(jc.breaks, idf._split_bounds(jc.breaks))]
    assert evs[1].edge_through == 0
    idf.apply_reads(jc, evs, p)
    assert jc.call == "repeat_misjoin" and len(jc.breaks) == 2


def test_edge_window_only_for_shared_edges():
    gap = idf.Break(5_000, 5_000, 5_100, "scaffold_gap")
    assert idf.edge_window(gap, [(0, 10_000, 5)], 2_000) is None
    assert idf.edge_window(idf.Break(5_000, 4_000, 6_000, "single"), [], 2_000) is None
    left, right = idf._edges(50_000, 63_000)
    # a run inside the segment, or more than flank outside the edge, does not widen it
    runs = [(52_000, 60_000, 4), (40_000, 47_000, 3), (66_000, 70_000, 3)]
    assert idf.edge_window(left, runs, 2_000) == (50_000, 50_000)
    assert idf.edge_window(right, runs, 2_000) == (63_000, 63_000)
    assert idf.edge_window(left, [(44_000, 49_000, 3)], 2_000) == (44_000, 50_000)


def test_edge_through_inside_a_tandem_array(tmp_path):
    # the other edge lies in a 40 kb array: reads shorter than the array do
    # not count as through it, so both edges stay
    reads = [(f"r{k}", 40_000 + k * 1_000, [(0, 15_000)]) for k in range(10)]
    bam = _write_bam(tmp_path / "a.bam", reads)
    p = rd.ReadParams()
    ev = rd.read_evidence(bam, "ctg", 50_000, 50_000, 30_000, 50_000, p, (30_000, 70_160),
                          True, None, (50_000, 50_000))
    assert ev.edge_through == 0
    assert rd.read_evidence(bam, "ctg", 50_000, 50_000, 30_000, 50_000, p, None,
                            True, None, (50_000, 50_000)).edge_through == 9
    split = rd.ReadEvidence(split_reads=8, split_pos=30_000, split_through=1)
    jc = _repeat_call()
    idf.apply_reads(jc, [split, ev], p)
    assert len(jc.breaks) == 2 and "reads_one_edge" not in jc.flags


def test_repeat_segment_keeps_both_edges_without_reads_through_the_other():
    p = rd.ReadParams()
    split = rd.ReadEvidence(split_reads=8, split_pos=50_000, split_through=1, edge_through=1)
    # too few reads through the other edge: both breaks stay
    jc = _repeat_call()
    idf.apply_reads(jc, [split, rd.ReadEvidence(edge_through=2)], p)
    assert jc.call == "repeat_misjoin" and len(jc.breaks) == 2
    assert "reads_one_edge" not in jc.flags
    # reads cover the whole segment: not a one-edge break
    jc = _repeat_call()
    idf.apply_reads(jc, [rd.ReadEvidence(split_reads=8, split_pos=50_000, split_through=1,
                                         spanning=2, edge_through=3),
                         rd.ReadEvidence(spanning=2, edge_through=20)], p)
    assert len(jc.breaks) == 2 and "reads_one_edge" not in jc.flags
    # both edges split: both breaks stay, confirmed
    jc = _repeat_call()
    idf.apply_reads(jc, [split, rd.ReadEvidence(split_reads=6, split_pos=63_000,
                                                split_through=0, edge_through=0)], p)
    assert len(jc.breaks) == 2 and "reads_split" in jc.flags
    # a sister-supported join is reviewed, not broken
    jc = _repeat_call()
    jc.call, jc.action = "sister_supported", "keep"
    idf.apply_reads(jc, [split, rd.ReadEvidence(edge_through=20)], p)
    assert (jc.action, jc.confidence) == ("review", "low") and len(jc.breaks) == 1


def test_reads_do_not_break_a_sister_supported_join():
    jc = idf.decide("asm", _junction(), _units(["carries"] * 3), idf.IdentifyParams(), [])
    idf.apply_reads(jc, [rd.ReadEvidence(split_reads=12, split_pos=2_950_000, spanning=0)],
                    rd.ReadParams())
    assert (jc.action, jc.confidence) == ("review", "low") and "reads_split" in jc.flags


def test_mark_tandem_finds_an_array_at_the_interval_end():
    seq = _array_contig()            # array at 30,000-70,160
    jc = idf.decide("asm", _junction(), _units(["contradicts"] * 3), idf.IdentifyParams(), [])
    b = jc.breaks[0]
    b.pos, b.lo, b.hi = 10_000, 5_000, 31_000
    idf.mark_tandem(jc, seq, rd.ReadParams())
    assert b.tandem is not None and b.tandem[0] <= 31_000 and "tandem_repeat" in jc.flags
    b.tandem, b.hi = None, 20_000
    jc.flags.remove("tandem_repeat")
    idf.mark_tandem(jc, seq, rd.ReadParams())
    assert b.tandem is None and "tandem_repeat" not in jc.flags


# ---------------------------------------------------------------------------
# Breaking
# ---------------------------------------------------------------------------
def test_plan_pieces():
    assert breaker.plan_pieces("c", 100, []) == [breaker.Piece("c", "c", 0, 100)]
    assert breaker.plan_pieces("c", 100, [60, 30, 30, 0, 100, 150]) == [
        breaker.Piece("c_b1", "c", 0, 30),
        breaker.Piece("c_b2", "c", 30, 60),
        breaker.Piece("c_b3", "c", 60, 100),
    ]


def test_plan_pieces_trims_gap_ns():
    seq = "ACGTA" + "N" * 10 + "CCGGT"
    assert breaker.plan_pieces("c", len(seq), [5], seq) == [
        breaker.Piece("c_b1", "c", 0, 5), breaker.Piece("c_b2", "c", 15, 20)]
    assert breaker.plan_pieces("c", len(seq), [5, 15], seq) == [
        breaker.Piece("c_b1", "c", 0, 5), breaker.Piece("c_b2", "c", 15, 20)]


def _write_tsv(path: Path, rows):
    with path.open("w") as fh:
        w = csv.DictWriter(fh, fieldnames=idf.COLUMNS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for r in rows:
            w.writerow({k: r.get(k, "") for k in idf.COLUMNS})


def test_break_fasta_and_agp(tmp_path):
    fa = tmp_path / "in.fa"
    fa.write_text(">a desc\nACGTACGTAC\nGTACGTACGT\n>b\nTTTTTGGGGG\n>c\nCCCCC\n")
    tsv = tmp_path / "m.tsv"
    _write_tsv(tsv, [
        {"assembly": "x", "contig": "a", "break_pos": "5", "action": "break",
         "confidence": "high"},
        {"assembly": "x", "contig": "a", "break_pos": "12", "action": "break",
         "confidence": "high"},
        {"assembly": "x", "contig": "b", "break_pos": "5", "action": "review",
         "confidence": "low"},
        {"assembly": "x", "contig": "c", "break_pos": "2", "action": "break",
         "confidence": "medium"},
    ])
    breaks = breaker.read_breaks(tsv)
    assert breaks == {"a": [5, 12]}
    # breaks on sister evidence alone (medium) only when asked for
    assert breaker.read_breaks(tsv, min_confidence="medium") == {"a": [5, 12], "c": [2]}
    assert breaker.read_breaks(tsv, None, min_confidence=None) == {
        "a": [5, 12], "b": [5], "c": [2]}
    out = tmp_path / "out.fasta.gz"
    agp = tmp_path / "out.agp"
    pieces = breaker.break_fasta(fa, breaks, out, agp, wrap=4)
    assert [p.name for p in pieces] == ["a_b1", "a_b2", "a_b3"]
    with gzip.open(out, "rt") as fh:
        text = fh.read()
    recs = {}
    for block in text.split(">")[1:]:
        lines = block.strip().split("\n")
        recs[lines[0]] = "".join(lines[1:])
    assert recs == {"a_b1": "ACGTA", "a_b2": "CGTACGT", "a_b3": "ACGTACGT",
                    "b": "TTTTTGGGGG", "c": "CCCCC"}
    rows = [line.split("\t") for line in agp.read_text().splitlines() if not line.startswith("#")]
    assert rows[1] == ["a_b2", "1", "7", "1", "W", "a", "6", "12", "+"]
    assert rows[3] == ["b", "1", "10", "1", "W", "b", "1", "10", "+"]
    # each piece's sequence is the input at its AGP coordinates
    src = "ACGTACGTACGTACGTACGT"
    for r in rows[:3]:
        assert recs[r[0]] == src[int(r[6]) - 1:int(r[7])]


def test_break_rejects_unknown_contig_and_multi_assembly_tsv(tmp_path):
    fa = tmp_path / "in.fa"
    fa.write_text(">a\nACGT\n")
    with pytest.raises(ValueError, match="not in"):
        breaker.break_fasta(fa, {"zz": [2]}, tmp_path / "o.fa.gz", tmp_path / "o.agp")
    assert sorted(x.name for x in tmp_path.iterdir()) == ["in.fa"]
    tsv = tmp_path / "m.tsv"
    _write_tsv(tsv, [{"assembly": "x", "contig": "a", "break_pos": "2", "action": "break",
                      "confidence": "high"},
                     {"assembly": "y", "contig": "a", "break_pos": "2", "action": "break",
                      "confidence": "high"}])
    with pytest.raises(ValueError, match="several assemblies"):
        breaker.read_breaks(tsv)
    assert breaker.read_breaks(tsv, assembly="y") == {"a": [2]}
    # without a confidence column only an explicit 'any' applies the rows
    bare = tmp_path / "bare.tsv"
    bare.write_text("contig\tbreak_pos\taction\na\t2\tbreak\n")
    with pytest.raises(ValueError, match="no confidence column"):
        breaker.read_breaks(bare)
    assert breaker.read_breaks(bare, min_confidence=None) == {"a": [2]}
    empty = tmp_path / "empty.tsv"
    empty.write_text("")
    assert breaker.read_breaks(empty) == {}


# ---------------------------------------------------------------------------
# End to end on a synthetic results folder
# ---------------------------------------------------------------------------
def _rand(n, rng):
    return "".join(rng.choice("ACGT") for _ in range(n))


def _mutate(seq, rate, rng):
    s = list(seq)
    for i in range(0, len(s), int(1 / rate)):
        s[i] = {"A": "C", "C": "G", "G": "T", "T": "A"}[s[i]]
    return "".join(s)


def _write_assembly(root: Path, name: str, contigs, summary_rows, blocks=()):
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
        for r in summary_rows:
            w.writerow([r.get(k, "") for k in cols])
    write_macro_blocks(d / f"{name}.macro_blocks.tsv", blocks)


@pytest.mark.skipif(shutil.which("minimap2") is None, reason="minimap2 not installed")
def test_identify_end_to_end(tmp_path):
    rng = random.Random(7)
    chr1 = _rand(400_000, rng)
    chr2 = _rand(400_000, rng)
    # target contig: chr1[0:200k] + chr2[200k:400k], a join no sister has
    target = chr1[:200_000] + chr2[200_000:]
    root = tmp_path / "out"
    blocks = [
        blk("ptgX", "chr1A", "+", 0, 190_000, 0, 190_000, length=400_000),
        blk("ptgX", "chr2A", "+", 210_000, 400_000, 210_000, 400_000, length=400_000),
    ]
    _write_assembly(root, "tgt", {"chr1A_f1": target},
                    [{"contig": "chr1A_f1", "original_name": "ptgX", "classification": "chrom_assigned",
                      "assigned_subgenome": "A", "length": 400_000, "reversed": "no"}], blocks)
    for k, name in enumerate(["sisA", "sisB"]):
        s1, s2 = _mutate(chr1, 0.01 + k * 0.002, rng), _mutate(chr2, 0.01 + k * 0.002, rng)
        _write_assembly(root, name, {"chr1A": s1, "chr2A": s2}, [
            {"contig": "chr1A", "original_name": "a", "classification": "chrom_assigned",
             "assigned_subgenome": "A", "length": len(s1)},
            {"contig": "chr2A", "original_name": "b", "classification": "chrom_assigned",
             "assigned_subgenome": "A", "length": len(s2)},
        ])
    # a sister built from the target's own contig carries the join, at 100% identity
    _write_assembly(root, "derived", {"chr1A": target}, [
        {"contig": "chr1A", "original_name": "ptgX", "classification": "chrom_assigned",
         "assigned_subgenome": "A", "length": len(target)}])

    from dnadis.misjoin.cli import main
    assert main(["identify", str(root), "-a", "tgt", "-t", "2",
                 "--min-extend", "20000", "--flank", "150000"]) == 0
    rows = list(csv.DictReader((root / "tgt" / "tgt.misjoins.tsv").open(), delimiter="\t"))
    assert len(rows) == 1
    r = rows[0]
    assert (r["call"], r["action"]) == ("misjoin", "break")
    # sisters alone, no reads: medium at most
    assert r["confidence"] == "medium" and "no_read_evidence" in r["flags"].split(",")
    assert r["contradictors"] == "sisA,sisB"
    assert r["same_genotype_carriers"] == "derived"
    assert abs(int(r["break_pos"]) - 200_000) <= 1_000

    # break the input with that row: only when medium breaks are asked for
    fa = tmp_path / "in.fa"
    fa.write_text(f">ptgX\n{target}\n")
    tsv = str(root / "tgt" / "tgt.misjoins.tsv")
    assert main(["break", str(fa), tsv, "-o", str(tmp_path / "kept.fa")]) == 0
    agp = (tmp_path / "kept.agp").read_text().splitlines()
    assert [ln.split("\t")[0] for ln in agp if not ln.startswith("#")] == ["ptgX"]
    assert main(["break", str(fa), tsv, "-o", str(tmp_path / "broken.fa"),
                 "--min-confidence", "medium"]) == 0
    agp = (tmp_path / "broken.agp").read_text().splitlines()
    assert [ln.split("\t")[0] for ln in agp if not ln.startswith("#")] == ["ptgX_b1", "ptgX_b2"]

    # reads that would cross a real join, none crossing this one: high, and broken
    pytest.importorskip("pysam")
    reads = _tiled_reads(400_000, step=250, skip=(195_000, 205_000))
    _write_tiled_bam(tmp_path / "absent.bam", reads, 400_000, contig="ptgX")
    assert main(["identify", str(root), "-a", "tgt", "-t", "2", "--min-extend", "20000",
                 "--flank", "150000", "--bam", f"tgt={tmp_path / 'absent.bam'}"]) == 0
    r = list(csv.DictReader((root / "tgt" / "tgt.misjoins.tsv").open(), delimiter="\t"))[0]
    assert (r["action"], r["confidence"]) == ("break", "high")
    assert "reads_absent" in r["flags"].split(",")
    assert r["reads_spanning_any_mapq"] == "0" and float(r["expected_spanning"]) >= 10
    assert float(r["p_no_spanning"]) <= 0.05
    assert main(["break", str(fa), tsv, "-o", str(tmp_path / "absent.fa")]) == 0
    agp = (tmp_path / "absent.agp").read_text().splitlines()
    assert [ln.split("\t")[0] for ln in agp if not ln.startswith("#")] == ["ptgX_b1", "ptgX_b2"]

    # two reads at MAPQ 0 cross it: not unlikely enough at a real join
    reads += [("c1", 185_000, 30_000, 0), ("c2", 186_000, 30_000, 0)]
    _write_tiled_bam(tmp_path / "mapq0.bam", reads, 400_000, contig="ptgX")
    assert main(["identify", str(root), "-a", "tgt", "-t", "2", "--min-extend", "20000",
                 "--flank", "150000", "--bam", f"tgt={tmp_path / 'mapq0.bam'}"]) == 0
    r = list(csv.DictReader((root / "tgt" / "tgt.misjoins.tsv").open(), delimiter="\t"))[0]
    assert (r["action"], r["confidence"]) == ("break", "medium")
    assert "reads_inconclusive" in r["flags"].split(",")
    assert r["reads_spanning_any_mapq"] == "2"


@pytest.mark.skipif(shutil.which("minimap2") is None, reason="minimap2 not installed")
def test_identify_copy_switch_end_to_end(tmp_path):
    rng = random.Random(11)
    base = "".join(rng.choices("ACGT", k=1_000_000))
    copy_a, copy_b = _mutate(base, 0.02, rng), _mutate(base, 0.03, rng)
    # target contig: copy A to 700 kb, then copy B from 300 kb: 300-700 kb twice
    target = copy_a[:700_000] + copy_b[300_000:]
    root = tmp_path / "out"
    blocks = [
        blk("ptgC", "chr3A", "+", 0, 700_000, 0, 700_000, length=1_400_000, ident=0.98),
        blk("ptgC", "chr3A", "+", 700_000, 1_400_000, 300_000, 1_000_000, length=1_400_000,
            ident=0.97),
    ]
    row = {"classification": "chrom_assigned", "assigned_subgenome": "A", "length": 1_000_000}
    _write_assembly(root, "tgt", {"chr3A": target}, [
        {**row, "contig": "chr3A", "original_name": "ptgC", "length": len(target),
         "reversed": "no"}], blocks)
    # a sister holding both copies in separate groups, and one holding one copy
    _write_assembly(root, "hyb", {"chr3A_s1": _mutate(copy_a, 0.002, rng),
                                  "chr3A_s2": _mutate(copy_b, 0.0025, rng)}, [
        {**row, "contig": "chr3A_s1", "original_name": "a", "query_subgenome": "s1"},
        {**row, "contig": "chr3A_s2", "original_name": "b", "query_subgenome": "s2"}])
    _write_assembly(root, "dip", {"chr3A": _mutate(base, 0.004, rng)}, [
        {**row, "contig": "chr3A", "original_name": "c"}])

    from dnadis.misjoin.cli import main
    with pytest.raises(SystemExit):     # at most the sister carry tolerance
        main(["identify", str(root), "-a", "tgt", "--min-copy-repeat-bp", "150000"])
    assert main(["identify", str(root), "-a", "tgt", "-t", "2", "--flank", "150000",
                 "--min-copy-repeat-bp", "300000", "--min-copy-side-bp", "100000"]) == 0
    tsv = root / "tgt" / "tgt.misjoins.tsv"
    (r,) = list(csv.DictReader(tsv.open(), delimiter="\t"))
    assert r["junction_type"] == COPY_SWITCH
    assert (r["call"], r["action"]) == ("misjoin", "break")
    assert r["contradictors"] == "dip,hyb_s1,hyb_s2"
    assert r["different_copy_sisters"] == "hyb" and r["same_copy_sisters"] == ""
    assert "flanks_on_different_copies" in r["flags"].split(",")
    assert (r["ref_repeat_start"], r["ref_repeat_end"]) == ("300000", "700000")
    assert abs(int(r["break_pos"]) - 700_000) <= 1_000

    fa = tmp_path / "in.fa"
    fa.write_text(f">ptgC\n{target}\n")
    assert r["confidence"] == "medium" and "no_read_evidence" in r["flags"].split(",")
    assert main(["break", str(fa), str(tsv), "-o", str(tmp_path / "broken.fa"),
                 "--min-confidence", "medium"]) == 0
    agp = [ln.split("\t") for ln in (tmp_path / "broken.agp").read_text().splitlines()
           if not ln.startswith("#")]
    assert [a[0] for a in agp] == ["ptgC_b1", "ptgC_b2"]
    assert agp[0][7] == r["break_pos"]


@pytest.mark.skipif(shutil.which("minimap2") is None, reason="minimap2 not installed")
def test_identify_copy_switch_with_nearly_identical_sister_copies(tmp_path):
    rng = random.Random(11)
    base = "".join(rng.choices("ACGT", k=1_000_000))
    copy_a, copy_b = _mutate(base, 0.02, rng), _mutate(base, 0.03, rng)
    target = copy_a[:700_000] + copy_b[300_000:]
    root = tmp_path / "out"
    blocks = [
        blk("ptgC", "chr3A", "+", 0, 700_000, 0, 700_000, length=1_400_000, ident=0.98),
        blk("ptgC", "chr3A", "+", 700_000, 1_400_000, 300_000, 1_000_000, length=1_400_000,
            ident=0.97),
    ]
    row = {"classification": "chrom_assigned", "assigned_subgenome": "A", "length": 1_000_000}
    _write_assembly(root, "tgt", {"chr3A": target}, [
        {**row, "contig": "chr3A", "original_name": "ptgC", "length": len(target),
         "reversed": "no"}], blocks)
    # both groups hold copy A: primary alignments would put each flank on
    # either group at random, so the sister places neither
    _write_assembly(root, "hyb", {"chr3A_s1": _mutate(copy_a, 0.0005, rng),
                                  "chr3A_s2": _mutate(copy_a, 0.0005, rng)}, [
        {**row, "contig": "chr3A_s1", "original_name": "a", "query_subgenome": "s1"},
        {**row, "contig": "chr3A_s2", "original_name": "b", "query_subgenome": "s2"}])

    from dnadis.misjoin.cli import main
    assert main(["identify", str(root), "-a", "tgt", "-t", "2", "--flank", "150000",
                 "--min-copy-repeat-bp", "300000", "--min-copy-side-bp", "100000"]) == 0
    (r,) = list(csv.DictReader((root / "tgt" / "tgt.misjoins.tsv").open(), delimiter="\t"))
    assert r["junction_type"] == COPY_SWITCH
    assert r["different_copy_sisters"] == "" and r["same_copy_sisters"] == ""
    assert r["action"] != "break" and "copy_unconfirmed" in r["flags"].split(",")


@pytest.mark.skipif(shutil.which("minimap2") is None, reason="minimap2 not installed")
def test_partner_segments_find_the_swapped_repeat(tmp_path):
    rng = random.Random(3)
    rep = _rand(8_000, rng)
    a1, b1, a2, b2 = (_rand(60_000, rng) for _ in range(4))
    # contig x: chrA - R - chrB; contig y: chrB' - R - chrA' (the reciprocal product)
    x = a1 + rep + b1
    y = b2 + rep + a2
    seqs = {("asm", "x"): x, ("asm", "y"): y}
    probes = {
        "px": sis.Region("px", "asm", "x", 30_000, 98_000),
        "py": sis.Region("py", "asm", "y", 30_000, 98_000),
    }
    got = idf._partner_segments(
        junctions={}, partners={"asm": {"x:j1": "y:j1", "y:j1": "x:j1"}},
        probe_of={("asm", "x:j1"): "px", ("asm", "y:j1"): "py"},
        interval_of={("asm", "x:j1"): (59_000, 61_000), ("asm", "y:j1"): (67_000, 69_000)},
        probes=probes, seqs=seqs, work_dir=tmp_path, params=idf.IdentifyParams(),
    )
    assert got == {("asm", "x:j1"): (60_000, 68_000), ("asm", "y:j1"): (60_000, 68_000)}


@pytest.mark.skipif(shutil.which("minimap2") is None, reason="minimap2 not installed")
def test_partner_segments_of_partners_that_are_not_reciprocal(tmp_path):
    rng = random.Random(3)
    rep = _rand(8_000, rng)
    a1, b1, a2, b2 = (_rand(60_000, rng) for _ in range(4))
    seqs = {("asm", "x"): a1 + rep + b1, ("asm", "y"): b2 + rep + a2,
            ("asm", "z"): _rand(128_000, rng)}
    probes = {c: sis.Region(c, "asm", c, 30_000, 98_000) for c in "xyz"}
    # y names x, but x names z: y still gets the segment it shares with x;
    # x shares nothing with its own partner
    got = idf._partner_segments(
        junctions={}, partners={"asm": {"y:j1": "x:j1", "x:j1": "z:j1", "z:j1": "x:j1"}},
        probe_of={("asm", f"{c}:j1"): c for c in "xyz"},
        interval_of={("asm", "x:j1"): (59_000, 61_000), ("asm", "y:j1"): (67_000, 69_000),
                     ("asm", "z:j1"): (60_000, 62_000)},
        probes=probes, seqs=seqs, work_dir=tmp_path, params=idf.IdentifyParams(),
    )
    assert got == {("asm", "y:j1"): (60_000, 68_000)}


# ---------------------------------------------------------------------------
# Reads with insertions or deletions relative to the contig (SA tags)
# ---------------------------------------------------------------------------
def _write_sa_bam(path, records, contigs=(("ctg", 200_000), ("te", 50_000))):
    """Indexed BAM of (name, contig, start, cigar, flag, mapq, sa) records.

    *cigar* is a SAM CIGAR string (hard clips allowed); *sa* the SA tag
    value or None.  Sequences are placeholders of the right length.
    """
    pysam = pytest.importorskip("pysam")
    header = {"HD": {"VN": "1.6", "SO": "coordinate"},
              "SQ": [{"SN": n, "LN": ln} for n, ln in contigs]}
    tid = {n: i for i, (n, _) in enumerate(contigs)}
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        for name, contig, start, cigar, flag, mapq, sa in sorted(
                records, key=lambda x: (tid[x[1]], x[2])):
            a = pysam.AlignedSegment()
            a.query_name = name
            a.flag = flag
            a.reference_id = tid[contig]
            a.reference_start = start
            a.cigarstring = cigar
            a.query_sequence = "A" * a.query_length
            a.mapping_quality = mapq
            if sa:
                a.set_tag("SA", sa)
            out.write(a)
    pysam.index(str(path))
    return rd.open_alignments(path)


def _insert_reads():
    """Reads at a 10 kb transposon insertion at ctg:100,000 that the contig lacks.

    ``in*``: 8 kb | 10 kb transposon (MAPQ 1 elsewhere) | 8 kb, the two
    contig pieces rejoining at 100,000; ``rv*`` the same on the reverse
    strand with the primary alignment on the transposon copy; ``endl*`` /
    ``endr*``: reads ending inside the transposon; ``thr*``: reads of an
    allele without the insertion, through 100,000.
    """
    recs = []
    for k in range(5):
        recs += [
            (f"in{k}", "ctg", 92_000, "8000M18000S", 0, 60,
             "ctg,100001,+,18000S8000M,60,0;te,1001,+,8000S10000M8000S,1,0;"),
            (f"in{k}", "ctg", 100_000, "18000H8000M", 2048, 60,
             "ctg,92001,+,8000M18000S,60,0;te,1001,+,8000S10000M8000S,1,0;"),
        ]
    for k in range(2):
        # reverse strand: CIGARs along the reference, the read starts at the right
        recs += [
            (f"rv{k}", "te", 1_000, "8000S10000M8000S", 16, 1,
             "ctg,92001,-,8000M18000S,60,0;ctg,100001,-,18000S8000M,60,0;"),
            (f"rv{k}", "ctg", 92_000, "8000M18000H", 2064, 60,
             "te,1001,-,8000S10000M8000S,1,0;ctg,100001,-,18000S8000M,60,0;"),
            (f"rv{k}", "ctg", 100_000, "18000H8000M", 2064, 60,
             "te,1001,-,8000S10000M8000S,1,0;ctg,92001,-,8000M18000S,60,0;"),
        ]
    for k in range(5):
        recs.append((f"endl{k}", "ctg", 92_000 + k * 100, f"{8000 - k * 100}M5000S", 0, 60,
                     f"te,1001,+,{8000 - k * 100}S5000M,1,0;"))
        recs.append((f"endr{k}", "ctg", 100_000, f"4000S{8000 + k * 100}M", 0, 60,
                     f"te,6001,+,4000M{8000 + k * 100}S,0,0;"))
    recs += [(f"thr{k}", "ctg", 95_000 + k * 100, "10000M", 0, 60, None) for k in range(2)]
    return recs


def test_clip_kinds_from_sa_tags(tmp_path):
    bam = _write_sa_bam(tmp_path / "k.bam", _insert_reads() + [
        # unique continuation on another contig, and no SA (clip unaligned)
        ("far", "ctg", 92_000, "8000M8000S", 0, 60, "te,20001,+,8000S8000M,60,0;"),
        ("bare", "ctg", 92_000, "8000M8000S", 0, 60, None),
        # transposon then 6 kb that align nowhere: may be the real continuation
        ("part", "ctg", 92_000, "8000M11000S", 0, 60, "te,1001,+,8000S5000M6000S,1,0;"),
    ])
    p = rd.ReadParams()
    kinds = {}
    for r in bam.fetch("ctg", 99_000, 101_000):
        for right, (pos, clip) in zip((False, True), rd._clip_ends(r)):
            if pos == 100_000 and clip >= p.min_clip:
                kinds.setdefault(r.query_name, set()).add(rd.clip_kind(r, right, p))
    assert kinds == {**{f"in{k}": {"insert"} for k in range(5)},
                     **{f"rv{k}": {"insert"} for k in range(2)},
                     **{f"end{s}{k}": {"repeat"} for s in "lr" for k in range(5)},
                     "far": {"split"}, "bare": {"split"}, "part": {"split"}}


def _insertion_reads(ins, at=105_000, read=20_000, step=500, length=300_000):
    """Reads of a correct contig whose sample has *ins* bp of transposon at
    *at* that the contig lacks: aligned in two pieces across it, or ending in
    it with the rest on a repeat copy (MAPQ 0)."""
    recs = []
    for k, s in enumerate(range(0, length + ins - read, step)):
        left = max(0, min(s + read, at) - s)                    # bp before and after it
        right = max(0, s + read - max(s, at + ins))
        mid = read - left - right
        if not mid:
            recs.append((f"r{k}", "ctg", s if left else s - ins, f"{read}M", 0, 60, None))
            continue
        a, b = f"{left}M{read - left}S", f"{read - right}S{right}M"
        te = f"te,1001,+,{left}S{mid}M{right}S,0,0;".replace(",0S", ",").replace("M0S", "M")
        if left >= 500 and right >= 500:
            recs.append((f"r{k}", "ctg", at - left, a, 0, 60, f"ctg,{at + 1},+,{b},60,0;{te}"))
            recs.append((f"r{k}", "ctg", at, b, 2048, 60, f"ctg,{at - left + 1},+,{a},60,0;{te}"))
        elif left >= 500:
            recs.append((f"r{k}", "ctg", at - left, a, 0, 60, te))
        elif right >= 500:
            recs.append((f"r{k}", "ctg", at, b, 0, 60, te))
    return recs


def test_reads_ending_in_a_missing_insertion_are_not_cut(tmp_path):
    """Reads run through an insertion the contig lacks but are too short to
    cross the window too; the others end inside it: the join is kept."""
    p, iv = rd.ReadParams(), (100_000, 111_000)
    for ins in (8_000, 10_000, 12_000):
        bam = _write_sa_bam(tmp_path / f"i{ins}.bam", _insertion_reads(ins),
                            contigs=(("ctg", 300_000), ("te", 50_000)))
        assert rd.window_reads(bam, "ctg", *iv, 11_000, replace(p, cross_min_cut=0)) == 0
        ev = rd.read_evidence(bam, "ctg", *iv, *iv, p)
        assert ev.split_reads == 0 and ev.split_repeat > 0 and ev.spanning >= p.min_spanning
        assert ev.window_bp == 11_000 and ev.window_reads is None and not ev.uncrossed
        assert rd.read_power(bam, "ctg", 300_000, *iv, p).crossing_low == ev.spanning
        jc = idf.decide("asm", _junction(), _units(["contradicts"] * 3), idf.IdentifyParams(), [])
        idf.apply_reads(jc, [ev], p)
        assert (jc.action, jc.confidence) == ("keep", "high") and "reads_span" in jc.flags


def _gap_reads(gap=(96_700, 102_000), read=18_000, step=1_500, length=300_000):
    """Reads of a correct contig (``_write_sa_bam()`` records) none of which
    starts in *gap*: reads run through every point of 100-116 kb, but none
    crosses the windows of 8.7 kb starting around 104 kb."""
    starts = [93_500] + [s for s in range(0, length - read, step) if not gap[0] <= s <= gap[1]]
    return [(f"r{s}", "ctg", s, f"{read}M", 0, 60, None) for s in starts]


def test_reads_that_fold_back_are_not_cut(tmp_path):
    """Nanopore reads holding both strands of a molecule: the clipped part
    aligns to the other strand of the sequence just aligned."""
    p, iv = rd.ReadParams(), (100_000, 116_000)
    # [98, 105) kb of the contig, then back over the other strand of it; or
    # on to that strand of another place
    fold = [(f"f{i}", "ctg", 98_000 + i, "7000M14000S", 0, 60,
             f"ctg,{91_001 + i},-,14000M7000S,60,0;") for i in (0, 100)]
    split = [r[:6] + (r[6].replace("ctg,91", "ctg,191"),) for r in fold]
    left = [(f"l{i}", "ctg", 107_000 + i, "14000S7000M", 16, 60,
             f"ctg,{107_001 + i},+,7000S14000M,60,0;") for i in (0, 100)]
    # on to another contig, which it turns back in: 7 kb of ctg, 5 kb of
    # other, the same 5 kb and 7 kb on the other strand
    turn = [(f"t{i}", "ctg", 98_000 + i, "7000M17000S", 0, 60,
             "other,10001,+,7000S5000M12000S,60,0;other,10001,-,7000S5000M12000S,60,0;"
             f"ctg,{98_001 + i},-,7000M17000S,60,0;") for i in (0, 100)]
    # the same with the 5 kb in no contig
    unplaced = [r[:6] + (r[6][r[6].index("ctg,"):],) for r in turn]
    # 27 kb of ctg, a 3 kb repeat with an inverted copy 19 kb upstream, then
    # 12 kb of another contig
    repeat = [(f"i{i}", "ctg", 78_000 + i, "27000M15000S", 0, 60,
               f"ctg,{83_001 + i},-,12000S3000M27000S,60,0;other,10001,+,30000S12000M,60,0;")
              for i in (0, 100)]
    # an arm that stops 3 kb short of the turn
    short = [(f"a{i}", "ctg", 98_000 + i, "7000M17000S", 0, 60,
              f"ctg,{94_001 + i},-,14000M10000S,60,0;") for i in (0, 100)]
    # an inverted duplication in the sample: reads that turn at one place
    same = [(f"d{i}", "ctg", 98_000, "7000M14000S", 0, 60, "ctg,91001,-,14000M7000S,60,0;")
            for i in range(3)]
    for name, extra, cut in (("none", [], False), ("fold", fold, False), ("left", left, False),
                             ("split", split, True), ("turn", turn, True),
                             ("unplaced", unplaced, True), ("repeat", repeat, True),
                             ("short", short, False), ("same", same, True),
                             ("same2", same[:2], False)):
        bam = _write_sa_bam(tmp_path / f"{name}.bam", _gap_reads() + extra,
                            contigs=(("ctg", 300_000), ("other", 50_000)))
        ev = rd.read_evidence(bam, "ctg", *iv, *iv, p)
        assert ev.spanning >= p.min_spanning and ev.uncrossed == cut, name
        low = rd.read_power(bam, "ctg", 300_000, *iv, p).crossing_low
        assert (low == 0) == cut, name


def test_reads_of_another_tandem_array_are_not_cut(tmp_path):
    """Clipped ends inside a tandem array at the break do not count, as for
    the split reads; at its edge they do."""
    p, iv, array = rd.ReadParams(), (100_000, 116_000), (102_000, 108_000)
    for end, cut in ((105_000, False), (107_000, True)):
        extra = [(f"f{i}", "ctg", end - 7_000 + i, "7000M14000S", 0, 60, None) for i in (0, 100)]
        bam = _write_sa_bam(tmp_path / f"a{end}.bam", _gap_reads() + extra,
                            contigs=(("ctg", 300_000),))
        ev = rd.read_evidence(bam, "ctg", *iv, *iv, p, repeat=array)
        assert ev.spanning >= p.min_spanning and ev.uncrossed == cut
        assert rd.read_evidence(bam, "ctg", *iv, *iv, p).uncrossed      # no array there
        low = rd.read_power(bam, "ctg", 300_000, *iv, p, repeat=array).crossing_low
        assert (low == 0) == cut


def test_reads_across_an_insertion_are_not_split(tmp_path):
    bam = _write_sa_bam(tmp_path / "i.bam", _insert_reads())
    p = rd.ReadParams()
    ev = rd.read_evidence(bam, "ctg", 99_000, 101_000, 99_000, 101_000, p)
    # before: 17 clipped reads at 100,000 and 2 through, a supported break
    assert (ev.split_reads, ev.split_pos) == (0, None)
    assert (ev.split_insert, ev.split_repeat) == (7, 10)
    # the 7 reads across the insertion run through, joined from their pieces
    # (the reverse-strand ones have their primary alignment on the transposon)
    assert ev.spanning == 9
    assert rd.spanning_reads(bam, "ctg", 95_000, 105_000, p) == 7
    jc = idf.decide("asm", _junction(), _units(["carries"]), idf.IdentifyParams(), [])
    idf.apply_reads(jc, [ev], p)
    assert "reads_mixed" not in jc.flags and "reads_span" in jc.flags
    assert ("clipped at 100,000 but not split: 7 rejoin the contig, 10 end in repeat copies"
            in idf._evidence_text(jc))


def test_duplication_in_the_read_does_not_rejoin(tmp_path):
    # the read returns 15 kb behind where it left and stops where it left (a
    # duplication in the read followed by other sequence): it does not show
    # what follows 100,000, so the end stays split, also when the piece runs
    # a few hundred bp past it
    recs = [("dup", "ctg", 92_000, "8000M20000S", 0, 60, "ctg,85001,+,8000S15000M5000S,60,0;"),
            ("dup", "ctg", 85_000, "8000H15000M5000H", 2048, 60, "ctg,92001,+,8000M20000S,60,0;"),
            ("slop", "ctg", 92_000, "8000M20000S", 0, 60, "ctg,85001,+,8000S15300M4700S,60,0;"),
            # a small overlap where the pieces meet still rejoins
            ("tsd", "ctg", 92_000, "8000M18000S", 0, 60, "ctg,99991,+,18000S8000M,60,0;"),
            # a 5 kb tandem copy the assembly collapsed: the read returns 5 kb
            # behind and runs on 15 kb past 100,000
            ("tandem", "ctg", 92_000, "8000M20000S", 0, 60, "ctg,95001,+,8000S20000M,60,0;"),
            # the same, with the read ending 500 bp past 100,000
            ("short", "ctg", 92_000, "8000M5500S", 0, 60, "ctg,95001,+,8000S5500M,60,0;"),
            # returns 25 kb behind, more than rejoin_max_gap
            ("far", "ctg", 92_000, "8000M30000S", 0, 60, "ctg,75001,+,8000S30000M,60,0;")]
    bam = _write_sa_bam(tmp_path / "u.bam", recs)
    p = rd.ReadParams()
    reads = {r.query_name: r for r in bam.fetch("ctg", 99_000, 100_100)
             if r.reference_end == 100_000}
    kinds = {n: rd.clip_kind(r, True, p) for n, r in reads.items()}
    assert kinds == {"dup": "split", "slop": "split", "tsd": "insert", "tandem": "insert",
                     "short": "insert", "far": "split"}
    assert rd.joined_span(reads["tandem"], p) == (92_000, 115_000, 2)
    assert rd.joined_span(reads["dup"], p) == (92_000, 100_000, 1)
    # through 100,000 with 2 kb on each side: the tandem and tsd reads
    assert rd.spanning_reads(bam, "ctg", 100_000, 100_000, p) == 2


def test_joined_pieces_do_not_share_read_bases(tmp_path):
    # the second piece aligns 2 kb of the read the first one already aligns:
    # not one read through the contig; 500 bp is alignment slack
    recs = [("ovl", "ctg", 92_000, "8000M12000S", 0, 60, "ctg,100501,+,6000S10000M4000S,60,0;"),
            ("ok", "ctg", 92_000, "8000M12000S", 0, 60, "ctg,100501,+,7500S10000M2500S,60,0;")]
    bam = _write_sa_bam(tmp_path / "o.bam", recs)
    p = rd.ReadParams()
    spans = {r.query_name: rd.joined_span(r, p) for r in bam.fetch("ctg", 99_000, 100_100)}
    assert spans == {"ovl": (92_000, 100_000, 1), "ok": (92_000, 110_500, 2)}


def test_pieces_count_hard_and_soft_clips_together():
    pysam = pytest.importorskip("pysam")
    header = pysam.AlignmentHeader.from_dict({"SQ": [{"SN": "ctg", "LN": 100_000}]})
    a = pysam.AlignedSegment(header)
    a.reference_id, a.reference_start, a.cigarstring = 0, 1_000, "200H300S5000M100S50H"
    a.flag = 16
    own, _, length = rd.read_pieces(a)
    assert length == 5_650
    assert (own.qstart, own.qend) == (150, 5_150)      # reverse: trailing clips come first
    assert rd._clip_ends(a) == [(1_000, 500), (6_000, 150)]


def test_reads_lacking_a_stretch_of_the_contig_rejoin_it(tmp_path):
    # reads skip ctg:150,000-160,000 (a copy the contig has and the reads lack);
    # others skip 30 kb, more than rejoin_max_gap: a stretch that may be a whole side
    recs = []
    for k in range(4):
        recs += [(f"del{k}", "ctg", 140_000, "10000M8000S", 0, 60, "ctg,160001,+,10000S8000M,60,0;"),
                 (f"del{k}", "ctg", 160_000, "10000H8000M", 2048, 60, "ctg,140001,+,10000M8000S,60,0;")]
    for k in range(4):
        recs += [(f"skip{k}", "ctg", 40_000, "10000M8000S", 0, 60, "ctg,80001,+,10000S8000M,60,0;"),
                 (f"skip{k}", "ctg", 80_000, "10000H8000M", 2048, 60, "ctg,40001,+,10000M8000S,60,0;")]
    bam = _write_sa_bam(tmp_path / "d.bam", recs)
    p = rd.ReadParams()
    ev = rd.read_evidence(bam, "ctg", 149_000, 161_000, 149_000, 161_000, p)
    assert (ev.split_reads, ev.split_insert, ev.spanning) == (0, 4, 4)
    ev = rd.read_evidence(bam, "ctg", 49_000, 51_000, 49_000, 51_000, p)
    assert (ev.split_reads, ev.split_pos, ev.split_insert, ev.spanning) == (4, 50_000, 0, 0)
    # junction sides are runs of at least min_side_bp: no rejoin may skip one
    params = idf.IdentifyParams(min_side_bp=15_000)
    assert idf.junction_read_params(params).rejoin_max_gap == 14_999
    assert idf.junction_read_params(idf.IdentifyParams()).rejoin_max_gap == p.rejoin_max_gap
    params.reads.rejoin_max_gap = -5
    assert idf.junction_read_params(params).rejoin_max_gap == 0


# ---------------------------------------------------------------------------
# Sister contigs collinear across the junction with large insertions
# ---------------------------------------------------------------------------
def test_sister_carrying_the_join_across_large_insertions():
    j = _junction()
    # s1 holds both sides in order with 100 kb and 150 kb more sequence than
    # the contig between them: the diagonal drifts 250 kb, more than carry_tol
    hits = [
        hit(2_300_000, 2_600_000, "s1", 1_000_000, 1_300_000, 9_000_000),
        hit(2_650_000, 2_900_000, "s1", 1_450_000, 1_700_000, 9_000_000),
        hit(3_000_000, 3_300_000, "s1", 1_950_000, 2_250_000, 9_000_000),
    ]
    assert sis.evaluate_unit(j, hits, "sisA", {"s1"}, P).status == "carries"
    # without the hit between the sides, the 250 kb jump is too far to walk
    assert sis.evaluate_unit(j, hits[::2], "sisA", {"s1"}, P).status == "nearby"
    # the sister's insertions put the sides more than near_dist apart
    far = [hit(2_300_000, 2_600_000, "s1", 1_000_000, 1_300_000, 9_000_000),
           hit(2_620_000, 2_680_000, "s1", 1_490_000, 1_550_000, 9_000_000),
           hit(2_700_000, 2_760_000, "s1", 1_750_000, 1_810_000, 9_000_000),
           hit(2_780_000, 2_840_000, "s1", 2_010_000, 2_070_000, 9_000_000),
           hit(2_860_000, 2_920_000, "s1", 2_270_000, 2_330_000, 9_000_000),
           hit(2_940_000, 3_300_000, "s1", 2_540_000, 2_900_000, 9_000_000)]
    assert sis.evaluate_unit(j, far, "sisA", {"s1"}, P).status == "carries"
    assert sis.evaluate_unit(j, far[:1] + far[-1:], "sisA", {"s1"}, P).status == "contradicts"


def test_sister_walk_reaching_into_the_other_flank():
    j = _junction()
    # the walk from the left side reaches 20 kb into the right flank; the
    # right flank's largest hit lies 330 kb further along s1 (an insertion
    # in the sister inside the right side)
    hits = [
        hit(2_300_000, 2_600_000, "s1", 1_000_000, 1_300_000, 9_000_000),
        hit(2_600_000, 2_900_000, "s1", 1_400_000, 1_700_000, 9_000_000),
        hit(2_900_000, 3_020_000, "s1", 1_780_000, 1_900_000, 9_000_000),
        hit(3_030_000, 3_300_000, "s1", 2_240_000, 2_510_000, 9_000_000),
    ]
    assert sis.evaluate_unit(j, hits, "sisA", {"s1"}, P).status == "carries"
    # less than min_flank_bp in the right flank: not enough to carry
    short = hits[:2] + [hit(2_900_000, 3_005_000, "s1", 1_780_000, 1_885_000, 9_000_000)] + hits[3:]
    assert sis.evaluate_unit(j, short, "sisA", {"s1"}, P).status == "nearby"
    # the right flank's largest hit lies 1.6 Mb past the walk's end on s1
    # (beyond near_dist): s1 holds the right side elsewhere, and the 20 kb in
    # line with the walk (repeat copies) do not carry the join
    far = hits[:3] + [hit(3_030_000, 3_300_000, "s1", 3_500_000, 3_770_000, 9_000_000)]
    assert sis.evaluate_unit(j, far, "sisA", {"s1"}, P).status == "contradicts"
    lanchor, ranchor = far[1], far[3]
    assert not sis._walks_across(far, lanchor, ranchor, far[1], far[3],
                                 (2_700_000, 3_000_000), (3_000_000, 3_300_000), P)


def test_collinear_hit_in_the_other_flank_does_not_carry_when_another_contig_holds_it():
    j = _junction()
    # s1 continues 12 kb into the right flank, but s2 holds the right side
    hits = [
        hit(2_300_000, 2_600_000, "s1", 1_000_000, 1_300_000, 20_000_000),
        hit(2_610_000, 2_900_000, "s1", 1_380_000, 1_670_000, 20_000_000),
        hit(3_000_000, 3_012_000, "s1", 1_760_000, 1_772_000, 20_000_000),
        hit(3_000_000, 3_300_000, "s2", 7_000_000, 7_300_000, 30_000_000, primary=True),
    ]
    ev = sis.evaluate_unit(j, hits, "sisA", {"s1", "s2"}, P)
    assert (ev.left_contig, ev.right_contig, ev.status) == ("s1", "s2", "contradicts")


def test_walk_follows_the_sister_in_order():
    a = hit(2_300_000, 2_600_000, "s1", 1_000_000, 1_300_000, 9_000_000)
    back = hit(2_650_000, 2_800_000, "s1", 1_150_000, 1_300_000, 9_000_000)   # behind on s1
    nxt = hit(2_820_000, 3_000_000, "s1", 1_420_000, 1_600_000, 9_000_000)
    rev = hit(2_700_000, 2_760_000, "s1", 1_350_000, 1_410_000, 9_000_000, strand="-")
    assert sis._walk([a, back, nxt, rev], a, True, P.carry_tol, P.span_slack) == [a, nxt]
    # walking back from nxt, the hit behind on s1 precedes it, and a does not
    assert sis._walk([a, back, nxt, rev], nxt, False, P.carry_tol, P.span_slack) == [nxt, back]
    # reverse strand: the sister runs backwards along the contig
    r1 = hit(2_300_000, 2_600_000, "s1", 5_000_000, 5_300_000, 9_000_000, strand="-")
    r2 = hit(2_700_000, 2_900_000, "s1", 4_700_000, 4_900_000, 9_000_000, strand="-")
    assert sis._walk([r1, r2], r1, True, P.carry_tol, P.span_slack) == [r1, r2]
    assert sis._walk([r1, r2], r2, False, P.carry_tol, P.span_slack) == [r2, r1]


def test_ungrouped_unit_of_a_grouped_assembly(tmp_path):
    lengths = {"chr10A": 20_000_000, "chr15A": 20_000_000}
    # one copy of chr10A (no group); chr15A in two groups
    s = _sister(tmp_path, "grp", [("a", "chr10A", "A", "", 19_000_000),
                                  ("b1", "chr15A", "A", "s1", 19_000_000),
                                  ("b2", "chr15A", "A", "s2", 19_000_000),
                                  ("f", "chr15A", "A", "", 400_000)], lengths)
    sides = [("chr10A", "A"), ("chr15A", "A")]
    assert s.covers("grp", sides, 0.5)
    # the groups still need chr10A themselves
    assert not s.covers("grp_s1", sides, 0.5)
    # the ungrouped contigs must hold one side
    t = _sister(tmp_path, "frag", [("a", "chr10A", "A", "", 300_000),
                                   ("b1", "chr15A", "A", "s1", 19_000_000),
                                   ("c1", "chr10A", "A", "s1", 19_000_000)], lengths)
    assert not t.covers("frag", sides, 0.5)
    # an assembly without groups still needs both
    u = _sister(tmp_path, "one", [("a", "chr10A", "A", "", 19_000_000)], lengths)
    assert not u.covers("one", sides, 0.5)
    units = idf._sister_units("asm", _junction(), {"grp": s}, {}, sis.SisterParams())
    assert [u.unit for u in units] == ["grp"]


def test_secondary_alignments_count_when_asked(tmp_path):
    pysam = pytest.importorskip("pysam")
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "ctg", "LN": 100_000}]}
    path = tmp_path / "sec.bam"
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        for k in range(4):
            a = pysam.AlignedSegment()
            a.query_name, a.flag = f"r{k}", 256
            a.query_sequence = "A" * 10_000
            a.reference_id, a.reference_start = 0, 45_000 + k
            a.cigartuples, a.mapping_quality = [(0, 10_000)], 0
            out.write(a)
    pysam.index(str(path))
    bam = rd.open_alignments(path)
    p = rd.ReadParams(min_mapq=0)
    assert rd.read_evidence(bam, "ctg", 50_000, 50_000, 50_000, 50_000, p).spanning == 0
    p.secondary = True
    assert rd.read_evidence(bam, "ctg", 50_000, 50_000, 50_000, 50_000, p).spanning == 4


# ---------------------------------------------------------------------------
# Precaution: what reads could show at a break (read_power, apply_read_power)
# ---------------------------------------------------------------------------
def test_p_no_reads_poisson_negative_binomial_and_lower_bound():
    import math
    m, sd, p0 = rd.p_no_reads([10] * 20)
    assert (m, sd) == (10, 0) and p0 == pytest.approx(math.exp(-10))
    assert rd.p_no_reads([]) == (0.0, 0.0, 1.0)
    # counts that vary more than a Poisson: negative binomial, a larger chance of 0
    _, _, p_nb = rd.p_no_reads([2, 18] * 10)
    assert p_nb > math.exp(-10)
    # two uneven windows put the mean's lower bound near 0
    assert rd.p_no_reads([2, 8])[2] > 0.5


def test_control_starts_stay_in_reach_and_out_of_the_junction():
    starts = rd.control_starts(100_000, 110_000, 400_000, 50_000, [(95_000, 115_000)], 20)
    assert starts and len(starts) <= 20
    for s in starts:
        assert 50_000 <= s <= 150_000 and (s + 10_000 <= 95_000 or s >= 115_000)
    mid = 105_000
    dist = [abs(s + 5_000 - mid) for s in starts]
    assert dist == sorted(dist)
    # a contig with no room beside the junction gives no controls
    assert rd.control_starts(0, 10_000, 12_000, 50_000, [(0, 12_000)], 20) == []


def _write_tiled_bam(path, reads, length, contig="ctg"):
    """Indexed BAM of (name, start, read length, MAPQ) full-length alignments."""
    pysam = pytest.importorskip("pysam")
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": contig, "LN": length}]}
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        for name, start, n, q in sorted(reads, key=lambda x: x[1]):
            a = pysam.AlignedSegment()
            a.query_name = name
            a.query_sequence = "A" * n
            a.reference_id = 0
            a.reference_start = start
            a.cigartuples = [(0, n)]
            a.mapping_quality = q
            out.write(a)
    pysam.index(str(path))
    return rd.open_alignments(path)


def _tiled_reads(length, step=1_000, n=20_000, q=60, skip=None, low_mapq=None):
    """Reads of *n* bp every *step* bp; none crossing *skip* (lo, hi);
    MAPQ 0 for reads starting in *low_mapq* (lo, hi)."""
    reads = []
    for i, s in enumerate(range(0, length - n, step)):
        if skip and s < skip[1] and s + n > skip[0]:
            continue
        mq = 0 if low_mapq and low_mapq[0] <= s < low_mapq[1] else q
        reads.append((f"r{i}", s, n, mq))
    return reads


def test_read_power_counts_secondary_alignments_as_crossing(tmp_path):
    pysam = pytest.importorskip("pysam")
    length = 600_000
    reads = _tiled_reads(length, skip=(300_000, 301_000))
    path = tmp_path / "a.bam"
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "ctg", "LN": length}]}
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        for name, start, n, q in sorted(reads + [("sec", 290_000, 20_000, 0)], key=lambda x: x[1]):
            a = pysam.AlignedSegment()
            a.query_name, a.query_sequence = name, "A" * n
            a.reference_id, a.reference_start, a.cigartuples = 0, start, [(0, n)]
            a.mapping_quality = q
            a.is_secondary = name == "sec"
            out.write(a)
    pysam.index(str(path))
    w = rd.read_power(rd.open_alignments(path), "ctg", length, 300_000, 301_000, rd.ReadParams())
    # its primary alignment is on another copy: it still crosses here
    assert w.crossing_any == 1 and w.crossing_low == 0


def test_check_params_refuses_unsound_read_power_settings():
    idf.check_params(idf.IdentifyParams())
    for kw in ({"power_windows": 4}, {"absence_max_p": 1.5}, {"anchor_min_ratio": -0.1},
               {"min_expected_reads": -1}, {"power_reach": 0}):
        with pytest.raises(ValueError):
            idf.check_params(idf.IdentifyParams(**kw))
    for mixed, split in ((0.6, 0.5), (-0.1, 0.5), (0.5, 1.2)):
        with pytest.raises(ValueError):
            idf.check_params(idf.IdentifyParams(
                reads=rd.ReadParams(min_mixed_share=mixed, min_split_share=split)))
    for mixed in (0.0, 0.5):
        idf.check_params(idf.IdentifyParams(reads=rd.ReadParams(min_mixed_share=mixed)))


def test_read_power_expects_reads_where_none_cross(tmp_path):
    length = 600_000
    bam = _write_tiled_bam(tmp_path / "a.bam", _tiled_reads(length, skip=(300_000, 301_000)), length)
    w = rd.read_power(bam, "ctg", length, 300_000, 301_000, rd.ReadParams())
    # a 1 kb window plus 2 kb on each side: 20 kb reads every 1 kb give ~15
    assert len(w.controls) == 20 and 14 <= w.expected <= 16
    assert w.crossing_any == 0 and w.p_none < 1e-4
    assert w.anchors_unique(0.8)
    assert rd.read_power(bam, "other", 1, 0, 1, rd.ReadParams()) is None


def test_read_power_anchor_test_fails_where_reads_place_with_mapq_0(tmp_path):
    length = 600_000
    reads = _tiled_reads(length, skip=(300_000, 301_000), low_mapq=(270_000, 331_000))
    bam = _write_tiled_bam(tmp_path / "a.bam", reads, length)
    w = rd.read_power(bam, "ctg", length, 300_000, 301_000, rd.ReadParams())
    assert w.expected > 3 and not w.anchors_unique(0.8)


def test_read_power_counts_low_mapq_crossings(tmp_path):
    length = 600_000
    reads = _tiled_reads(length, low_mapq=(281_000, 299_000))
    bam = _write_tiled_bam(tmp_path / "a.bam", reads, length)
    w = rd.read_power(bam, "ctg", length, 300_000, 301_000, rd.ReadParams(min_mapq=20))
    assert w.crossing_any >= 3
    # MAPQ 0 reads count at any MAPQ only
    assert w.crossing_low < w.crossing_any


def _power(expected=15.0, p_none=1e-5, crossing_any=0, crossing_low=0, n=20,
           anchors=(1.0, 1.0), control=1.0):
    return rd.ReadPower([int(expected)] * n, expected, 0.0, p_none, anchors, control,
                        crossing_any, crossing_low)


def _sister_break():
    jc = idf.decide("asm", _junction(), _units(["contradicts"] * 4), idf.IdentifyParams(), [])
    assert (jc.action, jc.confidence) == ("break", "high")
    return jc


@pytest.mark.parametrize("power, action, confidence, flag", [
    (None, "break", "medium", "no_read_evidence"),
    ([_power(crossing_low=3, crossing_any=3)], "review", "low", "reads_span_low_mapq"),
    ([_power(expected=1.0, p_none=0.4)], "break", "medium", "reads_uninformative"),
    ([_power(n=3)], "break", "medium", "reads_uninformative"),
    ([_power(anchors=(0.2, 1.0))], "break", "medium", "reads_uninformative"),
    ([None], "break", "medium", "reads_uninformative"),
    ([_power()], "break", "high", "reads_absent"),
    ([_power(p_none=0.1)], "break", "medium", "reads_inconclusive"),
    ([_power(crossing_any=1, crossing_low=1)], "break", "medium", "reads_inconclusive"),
])
def test_apply_read_power_caps_sister_only_breaks(power, action, confidence, flag):
    jc = _sister_break()
    jc.power = power or []
    idf.apply_read_power(jc, power is not None, idf.IdentifyParams())
    assert (jc.action, jc.confidence, flag in jc.flags) == (action, confidence, True)


def test_apply_read_power_leaves_read_confirmed_breaks():
    jc = _sister_break()
    idf.apply_reads(jc, [rd.ReadEvidence(split_reads=10, split_pos=2_950_000, spanning=0)],
                    rd.ReadParams())
    idf.apply_read_power(jc, True, idf.IdentifyParams())
    assert (jc.action, jc.confidence) == ("break", "high")
    assert not any(f in jc.flags for f in ("reads_uninformative", "reads_inconclusive"))


def _contradicting_hic(jc):
    from dnadis.hic import evidence as he
    jc.hic = [he.PointEvidence(he.Point(jc.junction.contig, b.pos, 1, 1), [],
                               verdict="contradicts") for b in jc.breaks]


def test_low_mapq_hold_survives_hic_contradiction():
    # reads at MAPQ >= 1 cross the join: Hi-C, blind at low MAPQ too, does not
    # override the hold
    from dnadis.misjoin import hic as mh
    jc = _sister_break()
    jc.power = [_power(crossing_low=3, crossing_any=3)]
    _contradicting_hic(jc)
    idf.mark_low_mapq_span(jc, idf.IdentifyParams())
    mh.apply_hic(jc)
    idf.apply_read_power(jc, True, idf.IdentifyParams())
    assert (jc.action, jc.confidence) == ("review", "low")
    assert {"hic_contradicts", "reads_span_low_mapq"} <= set(jc.flags)


def test_low_mapq_span_blocks_hic_lift_of_a_held_misjoin():
    from dnadis.misjoin import hic as mh
    jc = _sister_break()
    jc.action, jc.confidence = "review", "low"
    jc.flags.append("sparse_sides")
    assert idf._needs_power(jc, hic_on=True) and not idf._needs_power(jc, hic_on=False)
    jc.power = [_power(crossing_low=4, crossing_any=4)]
    _contradicting_hic(jc)
    idf.mark_low_mapq_span(jc, idf.IdentifyParams())
    mh.apply_hic(jc)
    assert jc.action == "review"
    # without low-MAPQ reads the lift happens
    jc2 = _sister_break()
    jc2.action, jc2.confidence = "review", "low"
    jc2.flags.append("sparse_sides")
    jc2.power = [_power()]
    _contradicting_hic(jc2)
    idf.mark_low_mapq_span(jc2, idf.IdentifyParams())
    mh.apply_hic(jc2)
    assert (jc2.action, jc2.confidence) == ("break", "high")


def test_read_power_columns_in_rows():
    jc = _sister_break()
    jc.power = [_power()]
    idf.apply_read_power(jc, True, idf.IdentifyParams())
    row = idf.call_rows(jc)[0]
    assert row["expected_spanning"] == "15.0" and row["reads_spanning_any_mapq"] == "0"
    assert float(row["p_no_spanning"]) == pytest.approx(1e-5)
