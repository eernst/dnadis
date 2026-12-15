"""Tests for dnadis.detection.rearrangements.

Focus on the off-target gates and the terminal/whole-arm test that decide
whether marginal protein-mode evidence should produce a translocation call.
"""
from __future__ import annotations

import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from dnadis.detection.rearrangements import (
    _is_gametolog,
    _is_homeolog,
    _partner_key,
    detect_rearrangements,
)


def _macro_row(
    contig: str,
    contig_len: int,
    ref_id: str,
    *,
    qstart: int,
    qend: int,
    union_bp: int,
    n_segments: int,
    gene_count: int,
    strand: str = "+",
    chain_id: int = 1,
    matches: int | None = None,
    aln_len: int | None = None,
    identity: float = 0.99,
    ref_start: int = 0,
    ref_end: int = 0,
    ref_ivs: list | None = None,
    query_ivs: list | None = None,
) -> tuple:
    """Build a 19-field macro_block tuple matching chain_parsing's output;
    21 fields with the merged alignment-block intervals (``ref_ivs`` and
    ``query_ivs``) that chain parsing appends."""
    qspan_bp = qend - qstart
    if matches is None:
        matches = union_bp
    if aln_len is None:
        aln_len = union_bp
    return (
        contig,
        contig_len,
        ref_id,
        ref_id,
        "NA",
        strand,
        chain_id,
        qstart,
        qend,
        qspan_bp,
        union_bp,
        matches,
        aln_len,
        f"{identity:.6f}",
        float(union_bp),
        n_segments,
        gene_count,
        ref_start,
        ref_end,
    ) + ((tuple(ref_ivs), tuple(query_ivs or [(qstart, qend)]))
         if ref_ivs is not None else ())


# ---------------------------------------------------------------------------
# Off-target gate tests
# ---------------------------------------------------------------------------

def test_lm7210_marginal_evidence_no_translocation():
    """The lm7210 chr12→chr1 case: 2 chains, 1+1 genes, ~771 bp matches,
    52 kb genomic span. Should NOT produce any translocation call after
    union_bp/gene/segment gates are applied.
    """
    contig_len = 15_870_478
    rows = [
        # On-target chr12: dominant, many segments and genes
        _macro_row(
            "chr12", contig_len, "chr12",
            qstart=13_485, qend=11_502_071,
            union_bp=1_837_501, n_segments=580, gene_count=577,
        ),
        _macro_row(
            "chr12", contig_len, "chr12",
            qstart=11_765_606, qend=15_814_781, chain_id=2,
            union_bp=774_461, n_segments=153, gene_count=152,
        ),
        # Off-target chr1: two thin chains, 1 gene + 1 gene, ~52 kb span
        _macro_row(
            "chr12", contig_len, "chr1",
            qstart=1_439_213, qend=1_491_777, strand="-",
            union_bp=618, n_segments=2, gene_count=1,
        ),
        _macro_row(
            "chr12", contig_len, "chr1",
            qstart=4_349_123, qend=4_349_276, strand="-", chain_id=2,
            union_bp=153, n_segments=1, gene_count=1,
        ),
    ]
    calls = detect_rearrangements(
        macro_block_rows=rows,
        best_ref={"chr12": "chr12"},
        ref_lengths={"chr12": 16_000_000, "chr1": 15_000_000},
        query_lengths={"chr12": contig_len},
    )
    # No translocation should fire — gene/segment/union_bp gates reject it.
    assert all(c.partner_ref_id != "chr1" for c in calls)


def test_off_target_below_union_bp_gate_rejected():
    """Off-target span >= 50 kb but aligned content < 10 kb → no call."""
    contig_len = 10_000_000
    rows = [
        _macro_row(
            "ctg1", contig_len, "chrA",
            qstart=0, qend=8_000_000,
            union_bp=2_000_000, n_segments=300, gene_count=300,
        ),
        # Off-target: 60 kb genomic span but only 2 kb aligned content
        _macro_row(
            "ctg1", contig_len, "chrB",
            qstart=4_000_000, qend=4_060_000,
            union_bp=2_000, n_segments=10, gene_count=5,
        ),
    ]
    calls = detect_rearrangements(
        macro_block_rows=rows,
        best_ref={"ctg1": "chrA"},
        ref_lengths={"chrA": 10_000_000, "chrB": 10_000_000},
        query_lengths={"ctg1": contig_len},
    )
    assert all(c.partner_ref_id != "chrB" for c in calls)


def test_off_target_below_gene_floor_rejected():
    """Off-target with sufficient span/segments/union but only 2 genes → no call."""
    contig_len = 10_000_000
    rows = [
        _macro_row(
            "ctg1", contig_len, "chrA",
            qstart=0, qend=8_000_000,
            union_bp=2_000_000, n_segments=300, gene_count=300,
        ),
        _macro_row(
            "ctg1", contig_len, "chrB",
            qstart=4_000_000, qend=4_080_000,
            union_bp=20_000, n_segments=10, gene_count=2,
        ),
    ]
    calls = detect_rearrangements(
        macro_block_rows=rows,
        best_ref={"ctg1": "chrA"},
        ref_lengths={"chrA": 10_000_000, "chrB": 10_000_000},
        query_lengths={"ctg1": contig_len},
    )
    assert all(c.partner_ref_id != "chrB" for c in calls)


def test_off_target_below_segment_floor_rejected():
    """Off-target with sufficient span/genes/union but only 2 segments → no call."""
    contig_len = 10_000_000
    rows = [
        _macro_row(
            "ctg1", contig_len, "chrA",
            qstart=0, qend=8_000_000,
            union_bp=2_000_000, n_segments=300, gene_count=300,
        ),
        _macro_row(
            "ctg1", contig_len, "chrB",
            qstart=4_000_000, qend=4_080_000,
            union_bp=20_000, n_segments=2, gene_count=5,
        ),
    ]
    calls = detect_rearrangements(
        macro_block_rows=rows,
        best_ref={"ctg1": "chrA"},
        ref_lengths={"chrA": 10_000_000, "chrB": 10_000_000},
        query_lengths={"ctg1": contig_len},
    )
    assert all(c.partner_ref_id != "chrB" for c in calls)


# ---------------------------------------------------------------------------
# Terminal/whole-arm tests
# ---------------------------------------------------------------------------

def test_off_target_deep_inside_contig_not_whole_arm():
    """Substantial off-target evidence sitting deep inside the contig
    (well past the 100 kb terminal threshold) must be classified as a
    generic 'translocation', not 'whole_arm_translocation'.
    """
    contig_len = 16_000_000
    rows = [
        _macro_row(
            "ctg1", contig_len, "chrA",
            qstart=0, qend=15_000_000,
            union_bp=4_000_000, n_segments=500, gene_count=400,
        ),
        # Off-target block at 1.4–1.5 Mb — > 100 kb from the 5' terminus.
        _macro_row(
            "ctg1", contig_len, "chrB",
            qstart=1_400_000, qend=1_460_000,
            union_bp=20_000, n_segments=10, gene_count=5,
        ),
    ]
    calls = detect_rearrangements(
        macro_block_rows=rows,
        best_ref={"ctg1": "chrA"},
        ref_lengths={"chrA": 16_000_000, "chrB": 15_000_000},
        query_lengths={"ctg1": contig_len},
    )
    chrB_calls = [c for c in calls if c.partner_ref_id == "chrB"]
    assert chrB_calls, "expected a translocation call for chrB"
    assert all(c.rearrangement_type == "translocation" for c in chrB_calls)


def test_off_target_at_5prime_terminus_is_whole_arm():
    """Off-target evidence reaching within 100 kb of the 5' end → whole_arm."""
    contig_len = 16_000_000
    rows = [
        _macro_row(
            "ctg1", contig_len, "chrA",
            qstart=2_000_000, qend=15_000_000,
            union_bp=4_000_000, n_segments=500, gene_count=400,
        ),
        _macro_row(
            "ctg1", contig_len, "chrB",
            qstart=10_000, qend=1_500_000,
            union_bp=400_000, n_segments=80, gene_count=50,
        ),
    ]
    calls = detect_rearrangements(
        macro_block_rows=rows,
        best_ref={"ctg1": "chrA"},
        ref_lengths={"chrA": 16_000_000, "chrB": 15_000_000},
        query_lengths={"ctg1": contig_len},
    )
    chrB_calls = [c for c in calls if c.partner_ref_id == "chrB"]
    assert chrB_calls
    assert any(c.rearrangement_type == "whole_arm_translocation" for c in chrB_calls)
    wa = next(c for c in chrB_calls if c.rearrangement_type == "whole_arm_translocation")
    assert "5'" in wa.evidence


def test_off_target_at_3prime_terminus_is_whole_arm():
    """Off-target evidence reaching within 100 kb of the 3' end → whole_arm."""
    contig_len = 16_000_000
    rows = [
        _macro_row(
            "ctg1", contig_len, "chrA",
            qstart=0, qend=14_000_000,
            union_bp=4_000_000, n_segments=500, gene_count=400,
        ),
        _macro_row(
            "ctg1", contig_len, "chrB",
            qstart=14_500_000, qend=15_990_000,
            union_bp=400_000, n_segments=80, gene_count=50,
        ),
    ]
    calls = detect_rearrangements(
        macro_block_rows=rows,
        best_ref={"ctg1": "chrA"},
        ref_lengths={"chrA": 16_000_000, "chrB": 15_000_000},
        query_lengths={"ctg1": contig_len},
    )
    chrB_calls = [c for c in calls if c.partner_ref_id == "chrB"]
    assert chrB_calls
    wa = [c for c in chrB_calls if c.rearrangement_type == "whole_arm_translocation"]
    assert wa and "3'" in wa[0].evidence


def test_nucleotide_mode_skips_gene_and_segment_gates():
    """Nucleotide mode never has gene IDs (gene_count=0) and a perfect
    full-length alignment can produce a single segment.  Gene/segment gates
    must be skipped — only span and union_bp gates apply.
    """
    contig_len = 16_000_000
    rows = [
        (
            "ctg1", contig_len, "chrA", "chrA", "NA", "+", 1,
            0, 14_000_000, 14_000_000, 4_000_000,
            4_000_000, 4_000_000, "0.990000", 4_000_000.0,
            1, 0,  # n_segments=1, gene_count=0 — typical nucleotide mode
            0, 14_000_000,
        ),
        (
            "ctg1", contig_len, "chrB", "chrB", "NA", "+", 1,
            14_500_000, 15_990_000, 1_490_000, 600_000,
            600_000, 600_000, "0.990000", 600_000.0,
            1, 0,  # one segment, zero genes
            5_000_000, 6_490_000,  # inside chrB, so not a fusion
        ),
    ]
    calls = detect_rearrangements(
        macro_block_rows=rows,
        best_ref={"ctg1": "chrA"},
        ref_lengths={"chrA": 16_000_000, "chrB": 15_000_000},
        query_lengths={"ctg1": contig_len},
        synteny_mode="nucleotide",
    )
    chrB_calls = [c for c in calls if c.partner_ref_id == "chrB"]
    assert chrB_calls
    assert any(c.rearrangement_type == "whole_arm_translocation" for c in chrB_calls)


def test_nucleotide_mode_still_enforces_union_bp_gate():
    """In nucleotide mode the union_bp gate must still reject thin evidence."""
    contig_len = 10_000_000
    rows = [
        _macro_row(
            "ctg1", contig_len, "chrA",
            qstart=0, qend=8_000_000,
            union_bp=2_000_000, n_segments=10, gene_count=0,
        ),
        # 60 kb genomic span, only 2 kb aligned — too thin even in nt mode.
        _macro_row(
            "ctg1", contig_len, "chrB",
            qstart=4_000_000, qend=4_060_000,
            union_bp=2_000, n_segments=1, gene_count=0,
        ),
    ]
    calls = detect_rearrangements(
        macro_block_rows=rows,
        best_ref={"ctg1": "chrA"},
        ref_lengths={"chrA": 10_000_000, "chrB": 10_000_000},
        query_lengths={"ctg1": contig_len},
        synteny_mode="nucleotide",
    )
    assert all(c.partner_ref_id != "chrB" for c in calls)


def test_off_target_spanning_both_ends_not_terminal():
    """Off-target evidence touching both ends should not be 'terminal' (XOR)."""
    contig_len = 16_000_000
    rows = [
        _macro_row(
            "ctg1", contig_len, "chrA",
            qstart=2_000_000, qend=14_000_000,
            union_bp=4_000_000, n_segments=500, gene_count=400,
        ),
        _macro_row(
            "ctg1", contig_len, "chrB",
            qstart=10_000, qend=500_000,
            union_bp=200_000, n_segments=50, gene_count=30,
        ),
        _macro_row(
            "ctg1", contig_len, "chrB",
            qstart=15_500_000, qend=15_990_000, chain_id=2,
            union_bp=200_000, n_segments=50, gene_count=30,
        ),
    ]
    calls = detect_rearrangements(
        macro_block_rows=rows,
        best_ref={"ctg1": "chrA"},
        ref_lengths={"chrA": 16_000_000, "chrB": 15_000_000},
        query_lengths={"ctg1": contig_len},
    )
    chrB_calls = [c for c in calls if c.partner_ref_id == "chrB"]
    assert chrB_calls
    # Either a generic translocation or fusion, but never whole_arm.
    assert all(c.rearrangement_type != "whole_arm_translocation" for c in chrB_calls)


# ---------------------------------------------------------------------------
# Off-target runs along the query
# ---------------------------------------------------------------------------

_LONG = 200_000_000


def _reciprocal_partner_rows() -> list:
    """A contig assigned to chrB that carries a chrA segment (reciprocity)."""
    return [
        _macro_row("ctgB", 150_000_000, "chrB", qstart=0, qend=150_000_000,
                   union_bp=150_000_000, n_segments=1, gene_count=0),
        _macro_row("ctgB", 150_000_000, "chrA", qstart=70_000_000,
                   qend=72_000_000, chain_id=2,
                   union_bp=2_000_000, n_segments=1, gene_count=0),
    ]


def _on_target_outside(*segments: tuple) -> list:
    """ctgA blocks to its own reference chrA everywhere except ``segments``."""
    rows, pos = [], 0
    for i, (start, end) in enumerate(sorted(segments) + [(_LONG, _LONG)]):
        if start > pos:
            rows.append(_macro_row("ctgA", _LONG, "chrA", qstart=pos,
                                   qend=start, chain_id=100 + i,
                                   union_bp=start - pos, n_segments=1,
                                   gene_count=0))
        pos = end
    return rows


def _run(rows: list) -> list:
    return detect_rearrangements(
        macro_block_rows=rows,
        best_ref={"ctgA": "chrA", "ctgB": "chrB"},
        ref_lengths={"chrA": _LONG, "chrB": 150_000_000},
        query_lengths={"ctgA": _LONG, "ctgB": 150_000_000},
        synteny_mode="nucleotide",
    )


def _ctgA_chrB(calls: list) -> list:
    return [c for c in calls
            if c.contig == "ctgA" and c.partner_ref_id == "chrB"]


def test_scattered_short_off_target_hits_not_called():
    """Repeat-copy hits spread along a contig do not add up to a segment.

    Thirty 40 kb hits every 5 Mb total 1.2 Mb, which the union of all
    blocks scored as a high-confidence reciprocal translocation.
    """
    rows = [_macro_row("ctgA", _LONG, "chrA", qstart=0, qend=_LONG,
                       union_bp=_LONG, n_segments=1, gene_count=0)]
    for i in range(30):
        q = 10_000_000 + i * 5_000_000
        rows.append(_macro_row("ctgA", _LONG, "chrB", qstart=q,
                               qend=q + 40_000, chain_id=10 + i,
                               union_bp=40_000, n_segments=1, gene_count=0))
    rows += _reciprocal_partner_rows()
    assert _ctgA_chrB(_run(rows)) == []


def test_scattered_off_target_hits_called_one_by_one():
    """Hits above the span gate are separate calls sized on their own."""
    rows = [_macro_row("ctgA", _LONG, "chrA", qstart=0, qend=_LONG,
                       union_bp=_LONG, n_segments=1, gene_count=0)]
    for i in range(20):
        q = 10_000_000 + i * 5_000_000
        rows.append(_macro_row("ctgA", _LONG, "chrB", qstart=q,
                               qend=q + 60_000, chain_id=10 + i,
                               union_bp=60_000, n_segments=1, gene_count=0))
    calls = _ctgA_chrB(_run(rows))
    assert len(calls) == 20
    assert all(c.confidence == "low" for c in calls)
    assert all(c.span_bp == 60_000 for c in calls)
    assert all(c.query_end - c.query_start == 60_000 for c in calls)


def test_contiguous_off_target_segment_reciprocal_high():
    """One 2 Mb segment (four blocks, 100 kb apart) is one high call."""
    rows = _on_target_outside((50_000_000, 52_300_000))
    q = 50_000_000
    for i in range(4):
        rows.append(_macro_row("ctgA", _LONG, "chrB", qstart=q,
                               qend=q + 500_000, chain_id=10 + i,
                               union_bp=500_000, n_segments=1, gene_count=0,
                               ref_start=i * 600_000,
                               ref_end=i * 600_000 + 500_000))
        q += 600_000
    rows += _reciprocal_partner_rows()
    calls = _ctgA_chrB(_run(rows))
    assert len(calls) == 1
    call = calls[0]
    assert call.rearrangement_type == "reciprocal_translocation"
    assert call.confidence == "high"
    assert call.span_bp == 2_000_000
    assert (call.query_start, call.query_end) == (50_000_000, 52_300_000)
    assert (call.ref_start, call.ref_end) == (0, 2_300_000)


def test_two_off_target_runs_on_one_contig_called_separately():
    """Two separate segments to one reference give two calls."""
    rows = [
        _macro_row("ctgA", _LONG, "chrA", qstart=0, qend=_LONG,
                   union_bp=_LONG, n_segments=1, gene_count=0),
        _macro_row("ctgA", _LONG, "chrB", qstart=20_000_000,
                   qend=21_500_000, chain_id=2,
                   union_bp=1_500_000, n_segments=1, gene_count=0),
        _macro_row("ctgA", _LONG, "chrB", qstart=60_000_000,
                   qend=60_300_000, chain_id=3,
                   union_bp=300_000, n_segments=1, gene_count=0),
    ]
    rows += _reciprocal_partner_rows()
    calls = sorted(_ctgA_chrB(_run(rows)), key=lambda c: c.query_start)
    assert [(c.query_start, c.query_end) for c in calls] == [
        (20_000_000, 21_500_000), (60_000_000, 60_300_000),
    ]
    assert [c.span_bp for c in calls] == [1_500_000, 300_000]
    assert [c.confidence for c in calls] == ["high", "medium"]
    assert all(c.rearrangement_type == "reciprocal_translocation"
               for c in calls)


def test_segment_split_by_long_gap_stays_one_call():
    """A gap no longer than either side (e.g. a centromere) does not split
    a long segment, and short hits inside the gap are absorbed."""
    rows = _on_target_outside((30_000_000, 37_000_000)) + [
        _macro_row("ctgA", _LONG, "chrB", qstart=30_000_000,
                   qend=33_000_000, chain_id=2,
                   union_bp=3_000_000, n_segments=1, gene_count=0),
        _macro_row("ctgA", _LONG, "chrB", qstart=34_000_000,
                   qend=34_060_000, chain_id=3,
                   union_bp=60_000, n_segments=1, gene_count=0),
        _macro_row("ctgA", _LONG, "chrB", qstart=35_000_000,
                   qend=37_000_000, chain_id=4,
                   union_bp=2_000_000, n_segments=1, gene_count=0),
    ]
    calls = _ctgA_chrB(_run(rows))
    assert len(calls) == 1
    assert (calls[0].query_start, calls[0].query_end) == (30_000_000,
                                                          37_000_000)
    assert calls[0].span_bp == 5_060_000


def test_terminal_run_whole_arm_with_interior_run():
    """A run at one contig end is whole-arm; an interior run to the same
    reference is a separate translocation call."""
    rows = [
        _macro_row("ctgA", _LONG, "chrA", qstart=3_000_000, qend=_LONG,
                   union_bp=_LONG - 3_000_000, n_segments=1, gene_count=0),
        _macro_row("ctgA", _LONG, "chrB", qstart=0, qend=3_000_000,
                   chain_id=2, union_bp=3_000_000, n_segments=1,
                   gene_count=0),
        _macro_row("ctgA", _LONG, "chrB", qstart=100_000_000,
                   qend=100_200_000, chain_id=3, union_bp=200_000,
                   n_segments=1, gene_count=0),
    ]
    calls = sorted(_ctgA_chrB(_run(rows)), key=lambda c: c.query_start)
    assert [c.rearrangement_type for c in calls] == [
        "whole_arm_translocation", "translocation",
    ]
    assert calls[0].confidence == "high"
    assert (calls[0].query_start, calls[0].query_end) == (0, 3_000_000)


def test_scattered_inverted_hits_not_one_inversion():
    """Inverted hits far apart with no on-target block between them do not
    add up to one inversion."""
    rows = [
        _macro_row("ctgA", _LONG, "chrA", qstart=0, qend=10_000_000,
                   union_bp=10_000_000, n_segments=1, gene_count=0),
        _macro_row("ctgA", _LONG, "chrA", qstart=150_000_000, qend=_LONG,
                   chain_id=2, union_bp=50_000_000, n_segments=1,
                   gene_count=0),
    ]
    for i in range(20):
        q = 20_000_000 + i * 5_000_000
        rows.append(_macro_row("ctgA", _LONG, "chrA", qstart=q,
                               qend=q + 40_000, chain_id=10 + i, strand="-",
                               union_bp=40_000, n_segments=1, gene_count=0))
    calls = _run(rows)
    assert [c for c in calls if c.rearrangement_type == "inversion"] == []


def test_contiguous_inversion_still_called():
    """Adjacent inverted blocks form one inversion call."""
    rows = [
        _macro_row("ctgA", _LONG, "chrA", qstart=0, qend=50_000_000,
                   union_bp=50_000_000, n_segments=1, gene_count=0),
        _macro_row("ctgA", _LONG, "chrA", qstart=50_000_000,
                   qend=51_000_000, chain_id=2, strand="-",
                   union_bp=1_000_000, n_segments=1, gene_count=0),
        _macro_row("ctgA", _LONG, "chrA", qstart=51_200_000,
                   qend=52_200_000, chain_id=3, strand="-",
                   union_bp=1_000_000, n_segments=1, gene_count=0),
        _macro_row("ctgA", _LONG, "chrA", qstart=52_200_000, qend=_LONG,
                   chain_id=4, union_bp=_LONG - 52_200_000,
                   n_segments=1, gene_count=0),
    ]
    inv = [c for c in _run(rows) if c.rearrangement_type == "inversion"]
    assert len(inv) == 1
    assert (inv[0].query_start, inv[0].query_end) == (50_000_000, 52_200_000)
    assert inv[0].confidence == "high"


def test_dense_short_hits_do_not_chain_into_a_run():
    """Short hits every 400 kb stay separate runs (density floor), so no
    reciprocal call arises from them."""
    rows = [_macro_row("ctgA", _LONG, "chrA", qstart=0, qend=_LONG,
                       union_bp=_LONG, n_segments=1, gene_count=0)]
    for i in range(26):
        q = 10_000_000 + i * 400_000
        rows.append(_macro_row("ctgA", _LONG, "chrB", qstart=q,
                               qend=q + 40_000, chain_id=10 + i,
                               union_bp=40_000, n_segments=1, gene_count=0))
    rows += _reciprocal_partner_rows()
    assert _ctgA_chrB(_run(rows)) == []


def test_segments_separated_by_own_reference_are_separate_calls():
    """Two off-target segments with the contig's own reference between
    them are two calls, even when the gap is shorter than both."""
    rows = [
        _macro_row("ctgA", _LONG, "chrA", qstart=0, qend=10_000_000,
                   union_bp=10_000_000, n_segments=1, gene_count=0),
        _macro_row("ctgA", _LONG, "chrB", qstart=10_000_000,
                   qend=13_000_000, chain_id=2,
                   union_bp=3_000_000, n_segments=1, gene_count=0),
        _macro_row("ctgA", _LONG, "chrA", qstart=13_000_000,
                   qend=16_000_000, chain_id=3,
                   union_bp=3_000_000, n_segments=1, gene_count=0),
        _macro_row("ctgA", _LONG, "chrB", qstart=16_000_000,
                   qend=19_000_000, chain_id=4,
                   union_bp=3_000_000, n_segments=1, gene_count=0),
        _macro_row("ctgA", _LONG, "chrA", qstart=19_000_000, qend=_LONG,
                   chain_id=5, union_bp=_LONG - 19_000_000,
                   n_segments=1, gene_count=0),
    ]
    calls = sorted(_ctgA_chrB(_run(rows)), key=lambda c: c.query_start)
    assert [(c.query_start, c.query_end) for c in calls] == [
        (10_000_000, 13_000_000), (16_000_000, 19_000_000),
    ]
    assert all(c.span_bp == 3_000_000 for c in calls)


def test_segments_separated_by_unaligned_gap_are_one_call():
    """The same layout with nothing aligned in the gap is one segment."""
    rows = _on_target_outside((10_000_000, 19_000_000)) + [
        _macro_row("ctgA", _LONG, "chrB", qstart=10_000_000,
                   qend=13_000_000, chain_id=2,
                   union_bp=3_000_000, n_segments=1, gene_count=0),
        _macro_row("ctgA", _LONG, "chrB", qstart=16_000_000,
                   qend=19_000_000, chain_id=4,
                   union_bp=3_000_000, n_segments=1, gene_count=0),
    ]
    calls = _ctgA_chrB(_run(rows))
    assert [(c.query_start, c.query_end, c.span_bp) for c in calls] == [
        (10_000_000, 19_000_000, 6_000_000),
    ]


def test_protein_gene_gates_sum_over_runs_of_a_reference():
    """In protein mode, single-gene chains far apart (a gene-poor region)
    split into runs of one gene each; the gene and segment gates count
    all runs to the reference, so they are still called."""
    contig_len = 30_000_000
    rows = [_macro_row("ctg1", contig_len, "chrA", qstart=0,
                       qend=10_000_000, union_bp=2_000_000, n_segments=500,
                       gene_count=400)]
    for i in range(6):
        q = 12_000_000 + i * 600_000
        rows.append(_macro_row("ctg1", contig_len, "chrB", qstart=q,
                               qend=q + 60_000, chain_id=10 + i,
                               union_bp=20_000, n_segments=1, gene_count=1))

    def chrB_calls(rows):
        return [c for c in detect_rearrangements(
            macro_block_rows=rows,
            best_ref={"ctg1": "chrA"},
            ref_lengths={"chrA": 30_000_000, "chrB": 30_000_000},
            query_lengths={"ctg1": contig_len},
            synteny_mode="protein",
        ) if c.partner_ref_id == "chrB"]

    calls = chrB_calls(rows)
    assert len(calls) == 6
    assert all(c.span_bp == 60_000 for c in calls)
    # Two genes in total stay below the gene gate.
    assert chrB_calls(rows[:3]) == []


def test_small_hit_at_far_end_does_not_cancel_whole_arm():
    """A run that fails the gates (a short hit near the other end) does not
    count for the both-ends test."""
    rows = [
        _macro_row("ctgA", _LONG, "chrA", qstart=3_000_000,
                   qend=_LONG - 50_000, union_bp=_LONG - 3_050_000,
                   n_segments=1, gene_count=0),
        _macro_row("ctgA", _LONG, "chrB", qstart=0, qend=3_000_000,
                   chain_id=2, union_bp=3_000_000, n_segments=1,
                   gene_count=0),
        _macro_row("ctgA", _LONG, "chrB", qstart=_LONG - 10_000,
                   qend=_LONG - 5_000, chain_id=3, union_bp=5_000,
                   n_segments=1, gene_count=0),
    ]
    calls = _ctgA_chrB(_run(rows))
    assert len(calls) == 1
    assert calls[0].rearrangement_type == "whole_arm_translocation"
    assert calls[0].confidence == "high"
    assert "separate runs" not in calls[0].evidence


# ---------------------------------------------------------------------------
# Protein mode: homeolog partners
# ---------------------------------------------------------------------------

def _homeolog_rows(partner: str, genes: int, own: str = "chr5A") -> list:
    """ctg1 assigned to ``own`` with a 2 Mb run of ``genes`` genes to
    ``partner``, and ctg2 assigned to ``partner`` with a run back to ``own``
    (reciprocity)."""
    return [
        _macro_row("ctg1", 30_000_000, own, qstart=0, qend=10_000_000,
                   union_bp=3_000_000, n_segments=500, gene_count=500),
        _macro_row("ctg1", 30_000_000, partner, qstart=10_000_000,
                   qend=12_000_000, chain_id=2, union_bp=400_000,
                   n_segments=genes, gene_count=genes),
        _macro_row("ctg1", 30_000_000, own, qstart=12_000_000,
                   qend=30_000_000, chain_id=3, union_bp=5_000_000,
                   n_segments=900, gene_count=900),
        _macro_row("ctg2", 30_000_000, partner, qstart=0, qend=30_000_000,
                   union_bp=8_000_000, n_segments=1400, gene_count=1400),
        _macro_row("ctg2", 30_000_000, own, qstart=14_000_000,
                   qend=14_300_000, chain_id=2, union_bp=60_000,
                   n_segments=10, gene_count=10),
    ]


def _ctg1_calls(rows: list, partner: str, mode: str, own: str = "chr5A") -> list:
    calls = detect_rearrangements(
        macro_block_rows=rows,
        best_ref={"ctg1": own, "ctg2": partner},
        ref_lengths={own: 30_000_000, partner: 30_000_000},
        query_lengths={"ctg1": 30_000_000, "ctg2": 30_000_000},
        synteny_mode=mode,
    )
    return [c for c in calls
            if c.contig == "ctg1" and c.partner_ref_id == partner]


def test_protein_homeolog_run_is_low():
    """A 2 Mb run of 50 genes to the homeolog stays low in protein mode."""
    calls = _ctg1_calls(_homeolog_rows("chr5B", 50), "chr5B", "protein")
    assert len(calls) == 1
    assert calls[0].rearrangement_type == "reciprocal_translocation"
    assert calls[0].confidence == "low"
    assert "protein mode does not separate homeologs" in calls[0].evidence


def test_protein_non_homeolog_reciprocal_run_keeps_confidence():
    """A reciprocal run of 6 genes to another chromosome stays medium."""
    rows = _homeolog_rows("chr7A", 6)
    rows[1] = _macro_row("ctg1", 30_000_000, "chr7A", qstart=10_000_000,
                         qend=10_300_000, chain_id=2, union_bp=60_000,
                         n_segments=6, gene_count=6)
    rows[2] = _macro_row("ctg1", 30_000_000, "chr5A", qstart=10_300_000,
                         qend=30_000_000, chain_id=3, union_bp=5_000_000,
                         n_segments=900, gene_count=900)
    calls = _ctg1_calls(rows, "chr7A", "protein")
    assert len(calls) == 1
    assert calls[0].rearrangement_type == "reciprocal_translocation"
    assert calls[0].confidence == "medium"
    assert "homeolog" not in calls[0].evidence


def test_nucleotide_homeolog_run_not_capped():
    """Nucleotide mode separates homeologs, so the run keeps its tier."""
    calls = _ctg1_calls(_homeolog_rows("chr5B", 0), "chr5B", "nucleotide")
    assert len(calls) == 1
    assert calls[0].confidence == "high"
    assert "homeolog" not in calls[0].evidence


def test_protein_sex_chromosome_partner_is_not_a_homeolog():
    """chrX is nuclear but no homeolog of chr5A (or of chrY): a run to it
    keeps its tier in protein mode."""
    calls = _ctg1_calls(_homeolog_rows("chrX", 50), "chrX", "protein")
    assert len(calls) == 1
    assert calls[0].rearrangement_type == "reciprocal_translocation"
    assert calls[0].confidence != "low"
    assert "homeolog" not in calls[0].evidence


@pytest.mark.parametrize("mode", ["nucleotide", "protein"])
@pytest.mark.parametrize("own,partner", [("chrX", "chrY"), ("chrY", "chrX"),
                                         ("chrZ", "chrW")])
def test_sex_chromosome_partner_run_is_low(own, partner, mode):
    """A run between the two sex chromosomes (pseudoautosomal or other
    shared sequence) is reported but stays low in both modes."""
    calls = _ctg1_calls(_homeolog_rows(partner, 50, own=own), partner, mode,
                        own=own)
    assert len(calls) == 1
    assert calls[0].rearrangement_type == "reciprocal_translocation"
    assert calls[0].confidence == "low"
    assert "other sex chromosome" in calls[0].evidence


def test_sex_chromosome_to_autosome_run_not_capped():
    calls = _ctg1_calls(_homeolog_rows("chr5A", 0, own="chrX"), "chr5A",
                        "nucleotide", own="chrX")
    assert len(calls) == 1
    assert calls[0].confidence == "high"
    assert "sex chromosome" not in calls[0].evidence


def test_gametolog_pairs():
    assert _is_gametolog("chrX", "chrY")
    assert _is_gametolog("chrW", "chrZ")
    assert not _is_gametolog("chrX", "chrX")
    assert not _is_gametolog("chrX", "chr5A")
    assert not _is_gametolog("chr5A", "chr5B")


def test_x_and_y_are_not_homeologs():
    assert not _is_homeolog("chrX", "chrY")
    assert not _is_homeolog("chrZ", "chrW")
    assert _partner_key("chrX", "protein") == "chrX"
    assert _partner_key("chrY", "protein") == "chrY"


def _interleaved_homeolog_rows() -> list:
    """ctg1 (chr3A) carries a chr12A segment made of five 300 kb pieces with
    chr12P hits filling the 200 kb between them; ctg2 (chr12A) carries a
    chr3A run back (reciprocity)."""
    rows = [
        _macro_row("ctg1", 30_000_000, "chr3A", qstart=0, qend=10_000_000,
                   union_bp=3_000_000, n_segments=500, gene_count=500),
        _macro_row("ctg1", 30_000_000, "chr3A", qstart=12_300_000,
                   qend=30_000_000, chain_id=2, union_bp=5_000_000,
                   n_segments=900, gene_count=900),
        _macro_row("ctg2", 30_000_000, "chr12A", qstart=0, qend=30_000_000,
                   union_bp=8_000_000, n_segments=1400, gene_count=1400),
        _macro_row("ctg2", 30_000_000, "chr3A", qstart=14_000_000,
                   qend=14_300_000, chain_id=2, union_bp=60_000,
                   n_segments=10, gene_count=10),
    ]
    q = 10_000_000
    for i in range(5):
        rows.append(_macro_row("ctg1", 30_000_000, "chr12A", qstart=q,
                               qend=q + 300_000, chain_id=10 + i,
                               union_bp=60_000, n_segments=15,
                               gene_count=15))
        if i < 4:
            rows.append(_macro_row("ctg1", 30_000_000, "chr12P",
                                   qstart=q + 300_000, qend=q + 500_000,
                                   chain_id=20 + i, union_bp=40_000,
                                   n_segments=8, gene_count=8))
        q += 500_000
    return rows


def _chr12A_calls(mode: str) -> list:
    calls = detect_rearrangements(
        macro_block_rows=_interleaved_homeolog_rows(),
        best_ref={"ctg1": "chr3A", "ctg2": "chr12A"},
        ref_lengths={"chr3A": 30_000_000, "chr12A": 30_000_000,
                     "chr12P": 30_000_000},
        query_lengths={"ctg1": 30_000_000, "ctg2": 30_000_000},
        synteny_mode=mode,
    )
    return [c for c in calls
            if c.contig == "ctg1" and c.partner_ref_id == "chr12A"]


def test_protein_partner_homeolog_hits_do_not_split_run():
    """In protein mode, best hits alternating with the partner's homeolog
    inside a moved segment make one run, reported against the homeolog
    with the most aligned bp."""
    calls = _chr12A_calls("protein")
    assert len(calls) == 1
    assert (calls[0].query_start, calls[0].query_end) == (10_000_000,
                                                          12_300_000)
    assert calls[0].span_bp == 2_300_000
    assert calls[0].confidence == "high"
    assert "partner homeologs not separated: chr12A, chr12P" in calls[0].evidence


def test_nucleotide_partner_homeolog_sequence_splits_run():
    """In nucleotide mode the homeolog's sequence between the pieces is
    other sequence, so the pieces stay separate runs."""
    calls = _chr12A_calls("nucleotide")
    assert len(calls) == 5
    assert all(c.span_bp == 300_000 for c in calls)


def test_protein_alternating_homeologs_give_one_call():
    """A 3 Mb segment of alternating 250 kb chr12A / chr12P blocks on a
    chr17A contig is one call in protein mode, not one per homeolog."""
    contig_len = 30_000_000
    rows = [
        _macro_row("ctg1", contig_len, "chr17A", qstart=0, qend=10_000_000,
                   union_bp=3_000_000, n_segments=500, gene_count=500),
        _macro_row("ctg1", contig_len, "chr17A", qstart=13_000_000,
                   qend=contig_len, chain_id=2, union_bp=5_000_000,
                   n_segments=900, gene_count=900),
    ]
    for i in range(12):
        q = 10_000_000 + i * 250_000
        rows.append(_macro_row("ctg1", contig_len,
                               "chr12A" if i % 2 == 0 else "chr12P",
                               qstart=q, qend=q + 250_000, chain_id=10 + i,
                               union_bp=50_000 if i % 2 == 0 else 40_000,
                               n_segments=12, gene_count=12))
    for name, ref in (("ctgA", "chr12A"), ("ctgP", "chr12P")):
        rows += [
            _macro_row(name, contig_len, ref, qstart=0, qend=contig_len,
                       union_bp=8_000_000, n_segments=1400, gene_count=1400),
            _macro_row(name, contig_len, "chr17A", qstart=5_000_000,
                       qend=5_300_000, chain_id=2, union_bp=60_000,
                       n_segments=10, gene_count=10),
        ]
    calls = detect_rearrangements(
        macro_block_rows=rows,
        best_ref={"ctg1": "chr17A", "ctgA": "chr12A", "ctgP": "chr12P"},
        ref_lengths={"chr17A": contig_len, "chr12A": contig_len,
                     "chr12P": contig_len},
        query_lengths={"ctg1": contig_len, "ctgA": contig_len,
                       "ctgP": contig_len},
        synteny_mode="protein",
    )
    tr = [c for c in calls if c.contig == "ctg1"
          and c.rearrangement_type.endswith("translocation")]
    assert len(tr) == 1
    assert tr[0].partner_ref_id == "chr12A"
    assert tr[0].rearrangement_type == "reciprocal_translocation"
    assert (tr[0].query_start, tr[0].query_end) == (10_000_000, 13_000_000)
    assert tr[0].confidence == "high"


def test_dense_core_does_not_absorb_sparse_hits():
    """A 5 Mb segment followed by 40 kb hits every 440 kb stays a 5 Mb run:
    each join must keep the density floor across its own gap."""
    rows = [
        _macro_row("ctgA", _LONG, "chrA", qstart=0, qend=10_000_000,
                   union_bp=10_000_000, n_segments=1, gene_count=0),
        _macro_row("ctgA", _LONG, "chrB", qstart=10_000_000,
                   qend=15_000_000, chain_id=2, union_bp=5_000_000,
                   n_segments=1, gene_count=0),
    ]
    for i in range(83):
        q = 15_400_000 + i * 440_000
        rows.append(_macro_row("ctgA", _LONG, "chrB", qstart=q,
                               qend=q + 40_000, chain_id=10 + i,
                               union_bp=40_000, n_segments=1, gene_count=0))
    calls = _ctgA_chrB(_run(rows))
    assert [(c.query_start, c.query_end, c.span_bp) for c in calls] == [
        (10_000_000, 15_000_000, 5_000_000),
    ]


def test_sparse_hit_before_dense_core_is_split_off():
    """A single 40 kb hit 400 kb before a 5 Mb segment is split off the
    segment's run, so the segment does not reach the contig start."""
    rows = [
        _macro_row("ctgA", _LONG, "chrA", qstart=20_000_000, qend=_LONG,
                   union_bp=_LONG - 20_000_000, n_segments=1, gene_count=0),
        _macro_row("ctgA", _LONG, "chrB", qstart=10_000_000,
                   qend=10_040_000, chain_id=2, union_bp=40_000,
                   n_segments=1, gene_count=0),
        _macro_row("ctgA", _LONG, "chrB", qstart=10_440_000,
                   qend=15_440_000, chain_id=3, union_bp=5_000_000,
                   n_segments=1, gene_count=0),
    ]
    calls = _ctgA_chrB(_run(rows))
    assert [(c.query_start, c.query_end) for c in calls] == [
        (10_440_000, 15_440_000),
    ]


def test_small_two_piece_inversion_stays_whole():
    """Two 30 kb inverted pieces 100 kb apart are one 60 kb inversion;
    end trimming only splits small ends off a much larger run."""
    rows = [
        _macro_row("ctgA", _LONG, "chrA", qstart=0, qend=50_000_000,
                   union_bp=50_000_000, n_segments=1, gene_count=0),
        _macro_row("ctgA", _LONG, "chrA", qstart=50_000_000,
                   qend=50_030_000, chain_id=2, strand="-",
                   union_bp=30_000, n_segments=1, gene_count=0),
        _macro_row("ctgA", _LONG, "chrA", qstart=50_130_000,
                   qend=50_160_000, chain_id=3, strand="-",
                   union_bp=30_000, n_segments=1, gene_count=0),
        _macro_row("ctgA", _LONG, "chrA", qstart=50_160_000, qend=_LONG,
                   chain_id=4, union_bp=_LONG - 50_160_000,
                   n_segments=1, gene_count=0),
    ]
    inv = [c for c in _run(rows) if c.rearrangement_type == "inversion"]
    assert [(c.query_start, c.query_end, c.span_bp) for c in inv] == [
        (50_000_000, 50_160_000, 60_000),
    ]


# ---------------------------------------------------------------------------
# Fusions
# ---------------------------------------------------------------------------

_CHR_LEN = 40_000_000


def _side(contig: str, contig_len: int, ref_id: str, q0: int, q1: int,
          r0: int, r1: int, *, n_blocks: int = 5, chain_id: int = 1,
          genes_per_block: int = 0) -> list:
    """Blocks tiling contig [q0, q1) collinearly onto reference positions
    r0 -> r1 (r0 > r1 aligns on the minus strand)."""
    rows = []
    step_q = (q1 - q0) // n_blocks
    for i in range(n_blocks):
        qs, qe = q0 + i * step_q, q0 + (i + 1) * step_q
        a = r0 + (r1 - r0) * i // n_blocks
        b = r0 + (r1 - r0) * (i + 1) // n_blocks
        rows.append(_macro_row(
            contig, contig_len, ref_id, qstart=qs, qend=qe,
            union_bp=qe - qs, chain_id=chain_id + i,
            n_segments=max(1, genes_per_block), gene_count=genes_per_block,
            strand="+" if r1 >= r0 else "-",
            ref_start=min(a, b), ref_end=max(a, b),
        ))
    return rows


def _fusions(rows: list, assigned: str, contig_len: int, *,
             mode: str = "nucleotide", ref_lengths: dict | None = None) -> list:
    refs = {r[2] for r in rows}
    calls = detect_rearrangements(
        macro_block_rows=rows,
        best_ref={"ctg": assigned},
        ref_lengths=ref_lengths or {r: _CHR_LEN for r in refs},
        query_lengths={"ctg": contig_len},
        synteny_mode=mode,
    )
    return [c for c in calls if c.rearrangement_type == "fusion"]


def test_fusion_of_two_whole_chromosomes_is_high():
    """chr1 end to end with chr2, each covering its whole chromosome."""
    rows = (_side("ctg", 80_000_000, "chr1", 0, 40_000_000, 0, 40_000_000)
            + _side("ctg", 80_000_000, "chr2", 40_000_000, 80_000_000,
                    40_000_000, 0, chain_id=20))
    calls = _fusions(rows, "chr1", 80_000_000)
    assert len(calls) == 1
    c = calls[0]
    assert c.partner_ref_id == "chr2"
    assert c.confidence == "high"
    assert (c.query_start, c.query_end) == (0, 80_000_000)
    assert (c.ref_start, c.ref_end) == (0, 40_000_000)
    assert "chromosome-scale" in c.evidence


def test_fusion_joined_at_chromosome_ends_is_high():
    """Two partial chromosomes joined at their ends: chr1 runs up to its
    end, chr2 starts at its own."""
    rows = (_side("ctg", 6_000_000, "chr1", 0, 3_000_000,
                  36_950_000, 39_950_000)
            + _side("ctg", 6_000_000, "chr2", 3_000_000, 6_000_000,
                    50_000, 3_050_000, chain_id=20))
    calls = _fusions(rows, "chr1", 6_000_000)
    assert len(calls) == 1
    assert calls[0].confidence == "high"
    assert "joins at a chromosome end" in calls[0].evidence


def test_terminal_piece_joined_by_its_inner_end_is_not_a_fusion():
    """A chromosome-end piece whose inner end faces the junction: its
    telomere end is at the contig end, as in a terminal translocation."""
    rows = (_side("ctg", 6_000_000, "chr1", 0, 3_000_000,
                  36_950_000, 39_950_000)
            + _side("ctg", 6_000_000, "chr2", 3_000_000, 6_000_000,
                    1_550_000, 50_000, chain_id=20))
    assert _fusions(rows, "chr1", 6_000_000) == []


def test_segment_exchange_is_not_a_fusion():
    """Two partial chromosomes joined inside both of them (an exchange of
    segments) is left to the translocation calls."""
    rows = (_side("ctg", 30_000_000, "chr1", 0, 15_000_000, 0, 15_000_000)
            + _side("ctg", 30_000_000, "chr2", 15_000_000, 30_000_000,
                    20_000_000, 35_000_000, chain_id=20))
    calls = detect_rearrangements(
        macro_block_rows=rows, best_ref={"ctg": "chr1"},
        ref_lengths={"chr1": _CHR_LEN, "chr2": _CHR_LEN},
        query_lengths={"ctg": 30_000_000}, synteny_mode="nucleotide",
    )
    assert not [c for c in calls if c.rearrangement_type == "fusion"]
    assert [c for c in calls if c.partner_ref_id == "chr2"]


def test_scattered_partner_hits_are_not_a_fusion():
    """Hits to chr2 all along a chr1 contig cover > 30% of it, which the
    union rule called a fusion; the two references are not end to end."""
    rows = _side("ctg", 20_000_000, "chr1", 0, 20_000_000, 0, 20_000_000)
    for i in range(30):
        q = i * 650_000
        rows.append(_macro_row("ctg", 20_000_000, "chr2", qstart=q,
                               qend=q + 300_000, chain_id=100 + i,
                               union_bp=300_000, n_segments=1, gene_count=0,
                               ref_start=q, ref_end=q + 300_000))
    assert _fusions(rows, "chr1", 20_000_000) == []


def test_organelle_partner_is_not_a_fusion():
    """A NUMT-bearing contig: chloroplast sequence next to a nuclear one."""
    rows = (_side("ctg", 200_000, "chr8", 0, 80_000, 1_000_000, 1_080_000,
                  n_blocks=1)
            + _side("ctg", 200_000, "chrC", 80_000, 200_000, 0, 120_000,
                    n_blocks=1, chain_id=20))
    assert _fusions(rows, "chr8", 200_000,
                    ref_lengths={"chr8": _CHR_LEN, "chrC": 155_000}) == []


def test_tandem_array_side_is_not_a_fusion():
    """A chromosome end followed by an array aligning 4 Mb of contig to
    10 kb at the start of another chromosome (an rDNA array)."""
    rows = _side("ctg", 10_000_000, "chr1", 0, 6_000_000,
                 34_000_000, 39_990_000)
    for i in range(40):
        q = 6_000_000 + i * 100_000
        rows.append(_macro_row("ctg", 10_000_000, "chr2", qstart=q,
                               qend=q + 100_000, chain_id=100 + i,
                               union_bp=100_000, n_segments=1, gene_count=0,
                               ref_start=10_000, ref_end=20_000))
    assert _fusions(rows, "chr1", 10_000_000) == []


def test_one_fusion_call_per_contig():
    """Three chromosomes in a row: one call, for the junction next to the
    assigned chromosome (pairs of references were all called before)."""
    L = 100_000_000
    rows = (_side("ctg", L, "chr1", 0, 36_000_000, 4_000_000, 40_000_000)
            + _side("ctg", L, "chr2", 36_000_000, 69_000_000,
                    0, 33_000_000, chain_id=20)
            + _side("ctg", L, "chr3", 69_000_000, L,
                    0, 31_000_000, chain_id=40))
    calls = _fusions(rows, "chr1", L)
    assert len(calls) == 1
    assert calls[0].partner_ref_id == "chr2"


def test_segment_inserted_near_contig_end_is_not_a_fusion():
    """chr1, then a chr2 segment, then chr1 again: the short chr1 piece
    beyond the chr2 segment is on the far side of the junction."""
    rows = (_side("ctg", 30_000_000, "chr1", 0, 2_000_000, 0, 2_000_000,
                  n_blocks=2)
            + _side("ctg", 30_000_000, "chr2", 2_000_000, 6_000_000,
                    36_000_000, 39_990_000, chain_id=10)
            + _side("ctg", 30_000_000, "chr1", 6_000_000, 30_000_000,
                    2_000_000, 26_000_000, chain_id=20))
    assert _fusions(rows, "chr1", 30_000_000) == []


def test_side_reaching_over_a_third_chromosome_is_not_a_fusion():
    """chr2 hits on both sides of a chr3 segment do not make one chr2 side."""
    rows = (_side("ctg", 20_000_000, "chr1", 0, 12_000_000, 0, 24_000_000)
            + _side("ctg", 20_000_000, "chr2", 12_000_000, 14_000_000,
                    100_000, 2_100_000, n_blocks=2, chain_id=20)
            + _side("ctg", 20_000_000, "chr3", 14_000_000, 17_000_000,
                    10_000_000, 13_000_000, n_blocks=3, chain_id=30)
            + _side("ctg", 20_000_000, "chr2", 17_000_000, 20_000_000,
                    2_100_000, 5_100_000, n_blocks=3, chain_id=40))
    assert _fusions(rows, "chr1", 20_000_000) == []


def test_small_partner_at_chromosome_end_is_low():
    """A sub-Mb piece of another chromosome's end: low."""
    rows = (_side("ctg", 20_300_000, "chr1", 0, 20_000_000, 0, 20_000_000)
            + _side("ctg", 20_300_000, "chr2", 20_000_000, 20_300_000,
                    20_000, 320_000, n_blocks=2, chain_id=20))
    calls = _fusions(rows, "chr1", 20_300_000)
    assert len(calls) == 1
    assert calls[0].confidence == "low"


def _homeolog_fusion_rows(genes: int) -> list:
    return (_side("ctg", 40_000_000, "chr5A", 0, 20_000_000,
                  0, 20_000_000, genes_per_block=genes)
            + _side("ctg", 40_000_000, "chr5B", 20_000_000, 40_000_000,
                    40_000_000, 20_000_000, chain_id=20,
                    genes_per_block=genes))


def test_protein_homeolog_fusion_is_low():
    calls = _fusions(_homeolog_fusion_rows(100), "chr5A", 40_000_000,
                     mode="protein")
    assert len(calls) == 1
    assert calls[0].confidence == "low"
    assert "protein mode does not separate homeologs" in calls[0].evidence


def test_nucleotide_homeolog_fusion_keeps_confidence():
    calls = _fusions(_homeolog_fusion_rows(0), "chr5A", 40_000_000)
    assert len(calls) == 1
    assert calls[0].confidence == "high"
    assert "homeolog" not in calls[0].evidence


def test_protein_fusion_side_needs_genes():
    """In protein mode each side needs >= 3 genes."""
    rows = (_side("ctg", 40_000_000, "chr1", 0, 20_000_000, 0, 20_000_000,
                  genes_per_block=100)
            + _side("ctg", 40_000_000, "chr2", 20_000_000, 40_000_000,
                    40_000_000, 20_000_000, n_blocks=2, chain_id=20))
    assert _fusions(rows, "chr1", 40_000_000, mode="protein") == []


def test_fusion_replaces_partner_translocation_call():
    """Whole chr1 then whole chr2: one fusion call, no whole-arm call for
    the chr2 side on top of it."""
    rows = (_side("ctg", 35_000_000, "chr1", 0, 20_000_000, 0, 20_000_000)
            + _side("ctg", 35_000_000, "chr2", 20_000_000, 35_000_000,
                    0, 15_000_000, chain_id=20))
    calls = detect_rearrangements(
        macro_block_rows=rows, best_ref={"ctg": "chr1"},
        ref_lengths={"chr1": 20_000_000, "chr2": 15_000_000},
        query_lengths={"ctg": 35_000_000}, synteny_mode="nucleotide",
    )
    assert [(c.rearrangement_type, c.confidence) for c in calls
            if c.partner_ref_id == "chr2"] == [("fusion", "high")]


def test_low_fusion_keeps_more_confident_translocation_call():
    """A sub-Mb partner piece: the low fusion does not hide the medium
    whole-arm call for the same piece."""
    rows = (_side("ctg", 20_300_000, "chr1", 0, 20_000_000, 0, 20_000_000)
            + _side("ctg", 20_300_000, "chr2", 20_000_000, 20_300_000,
                    20_000, 320_000, n_blocks=2, chain_id=20))
    calls = detect_rearrangements(
        macro_block_rows=rows, best_ref={"ctg": "chr1"},
        ref_lengths={"chr1": _CHR_LEN, "chr2": _CHR_LEN},
        query_lengths={"ctg": 20_300_000}, synteny_mode="nucleotide",
    )
    chr2 = {c.rearrangement_type: c for c in calls if c.partner_ref_id == "chr2"}
    assert chr2["fusion"].confidence == "low"
    assert chr2["whole_arm_translocation"].confidence == "medium"
    assert "partner side of a low-confidence fusion" in \
        chr2["whole_arm_translocation"].evidence


def test_scattered_short_side_is_not_chromosome_scale():
    """A 60 kb partner side whose blocks lie at both ends of its
    chromosome is not a collinear segment."""
    rows = _side("ctg", 20_060_000, "chr1", 0, 20_000_000, 0, 20_000_000)
    for i, (r0, r1) in enumerate([(100_000, 120_000), (20_000_000, 20_020_000),
                                  (39_900_000, 39_920_000)]):
        q = 20_000_000 + i * 20_000
        rows.append(_macro_row("ctg", 20_060_000, "chr2", qstart=q,
                               qend=q + 20_000, chain_id=100 + i,
                               union_bp=20_000, n_segments=1, gene_count=0,
                               ref_start=r0, ref_end=r1))
    assert _fusions(rows, "chr1", 20_060_000) == []


def test_side_stretched_by_a_larger_reference_is_kept():
    """A reference chromosome three times the size of the assembly's: the
    partner side spans 30 Mb of reference over 10 Mb of contig."""
    rows = (_side("ctg", 20_000_000, "chr1", 0, 10_000_000, 0, 30_000_000)
            + _side("ctg", 20_000_000, "chr2", 10_000_000, 20_000_000,
                    30_000_000, 0, chain_id=20))
    calls = _fusions(rows, "chr1", 20_000_000)
    assert len(calls) == 1
    assert calls[0].confidence == "high"


def test_sex_chromosome_partner_is_a_fusion():
    """chrX is a nuclear chromosome and a fusion partner."""
    rows = (_side("ctg", 40_000_000, "chrX", 0, 20_000_000, 0, 20_000_000)
            + _side("ctg", 40_000_000, "chr2", 20_000_000, 40_000_000,
                    _CHR_LEN, 20_000_000, chain_id=20))
    calls = _fusions(rows, "chr2", 40_000_000)
    assert [(c.partner_ref_id, c.confidence) for c in calls] == [("chrX", "high")]


def test_linkage_group_names_are_fusion_chromosomes():
    """A reference with no nuclear-pattern names (LG1, LG2)."""
    rows = (_side("ctg", 40_000_000, "LG1", 0, 20_000_000, 0, 20_000_000)
            + _side("ctg", 40_000_000, "LG2", 20_000_000, 40_000_000,
                    _CHR_LEN, 20_000_000, chain_id=20))
    calls = _fusions(rows, "LG1", 40_000_000)
    assert [c.partner_ref_id for c in calls] == ["LG2"]


@pytest.mark.parametrize("partner, length", [
    ("chrUn_scaffold_7", 4_000_000),   # unplaced by name
    ("scaffold_12", 4_000_000),
    ("000123F", 4_000_000),            # short beside nuclear-pattern chromosomes
])
def test_unplaced_partner_is_not_a_fusion(partner, length):
    rows = (_side("ctg", 24_000_000, "chr1", 0, 20_000_000, 0, 20_000_000)
            + _side("ctg", 24_000_000, partner, 20_000_000, 24_000_000,
                    length, 0, chain_id=20))
    assert _fusions(rows, "chr1", 24_000_000,
                    ref_lengths={"chr1": _CHR_LEN, partner: length}) == []


def test_reciprocal_exchange_is_not_a_fusion():
    """Two contigs that exchanged chromosome segments, each side
    chromosome-scale: A = chr1 0-24 Mb + chr2 16-40 Mb, B = chr2 0-16 Mb +
    chr1 24-40 Mb.  B carries the rest of both chromosomes, so both report
    a reciprocal translocation and neither a fusion."""
    rows = (_side("A", 48_000_000, "chr1", 0, 24_000_000, 0, 24_000_000)
            + _side("A", 48_000_000, "chr2", 24_000_000, 48_000_000,
                    16_000_000, 40_000_000, chain_id=20)
            + _side("B", 32_000_000, "chr2", 0, 16_000_000, 0, 16_000_000,
                    chain_id=40)
            + _side("B", 32_000_000, "chr1", 16_000_000, 32_000_000,
                    24_000_000, 40_000_000, chain_id=60))
    calls = detect_rearrangements(
        macro_block_rows=rows, best_ref={"A": "chr1", "B": "chr2"},
        ref_lengths={"chr1": _CHR_LEN, "chr2": _CHR_LEN},
        query_lengths={"A": 48_000_000, "B": 32_000_000},
        synteny_mode="nucleotide",
    )
    assert sorted((c.contig, c.rearrangement_type) for c in calls) == [
        ("A", "reciprocal_translocation"), ("B", "reciprocal_translocation"),
    ]


def test_partner_run_inside_the_fused_side_keeps_the_fusion():
    """A contig assigned to the partner carries a 200 kb chr1 run that lies
    inside the fused contig's own chr1 side (a shared or duplicated
    segment), not in the rest of chr1: the fusion stands."""
    rows = (_side("A", 48_000_000, "chr1", 0, 24_000_000, 0, 24_000_000)
            + _side("A", 48_000_000, "chr2", 24_000_000, 48_000_000,
                    16_000_000, 40_000_000, chain_id=20)
            + _side("B", 16_200_000, "chr2", 0, 16_000_000, 0, 16_000_000,
                    chain_id=40)
            + _side("B", 16_200_000, "chr1", 16_000_000, 16_200_000,
                    5_000_000, 5_200_000, n_blocks=1, chain_id=60))
    calls = detect_rearrangements(
        macro_block_rows=rows, best_ref={"A": "chr1", "B": "chr2"},
        ref_lengths={"chr1": _CHR_LEN, "chr2": _CHR_LEN},
        query_lengths={"A": 48_000_000, "B": 16_200_000},
        synteny_mode="nucleotide",
    )
    assert [(c.contig, c.partner_ref_id) for c in calls
            if c.rearrangement_type == "fusion"] == [("A", "chr2")]


def test_overlap_of_a_sparse_side_does_not_count_past_the_junction():
    """The partner side overlaps the assigned side by 1.9 Mb (allowed) and
    is sparse (40% aligned) beyond it.  The overlap is not a run past the
    junction."""
    L = 40_000_000
    rows = _side("ctg", L, "chr1", 0, 21_500_000, 0, 21_500_000)
    rows.append(_macro_row("ctg", L, "chr2", qstart=19_600_000,
                           qend=21_500_000, chain_id=100, union_bp=1_900_000,
                           n_segments=1, gene_count=0, strand="-",
                           ref_start=L - 21_500_000, ref_end=L - 19_600_000))
    for i in range(22):
        q = 22_000_000 + i * 800_000
        rows.append(_macro_row("ctg", L, "chr2", qstart=q, qend=q + 330_000,
                               chain_id=101 + i, union_bp=330_000,
                               n_segments=1, gene_count=0, strand="-",
                               ref_start=L - q - 330_000, ref_end=L - q))
    calls = _fusions(rows, "chr1", L,
                     ref_lengths={"chr1": L, "chr2": 30_000_000})
    assert [c.partner_ref_id for c in calls] == ["chr2"]


def test_chromosome_in_two_contigs_is_not_a_call():
    """A chromosome assembled in two pieces is the `split` contiguity state,
    not a rearrangement."""
    rows = (_side("A", 20_000_000, "chr1", 0, 20_000_000, 0, 20_000_000)
            + _side("B", 20_000_000, "chr1", 0, 20_000_000,
                    20_000_000, 40_000_000, chain_id=10))
    assert detect_rearrangements(
        macro_block_rows=rows, best_ref={"A": "chr1", "B": "chr1"},
        ref_lengths={"chr1": _CHR_LEN},
        query_lengths={"A": 20_000_000, "B": 20_000_000},
        synteny_mode="nucleotide",
    ) == []


# ---------------------------------------------------------------------------
# Fission copies: one reference chromosome held by two complete chromosomes
# ---------------------------------------------------------------------------

def _chrom_clf(name: str, length: int, ref_id: str = "chr1", *,
               t5: bool = True, t3: bool = True, identity: float = 0.99):
    from dnadis.models import ContigClassification
    from dnadis.classification.classifier import classify_chromosome_scale
    c = ContigClassification(
        original_name=name, new_name="", classification="chrom_assigned",
        reversed=False, cobiont_taxid=None, cobiont_sci=None,
        assigned_ref_id=ref_id, ref_gene_proportion=None, contig_len=length,
    )
    c.has_5p_telomere, c.has_3p_telomere = t5, t3
    c.is_chromosome_scale, c.chromosome_scale_basis = classify_chromosome_scale(
        0.0, t5, t3, length_ratio=length / _CHR_LEN)
    c.seq_identity_vs_ref = identity
    return c


def _place(clfs, rows, telomere_results=None):
    """Copies, fission pieces and demotion, as classify_all_contigs runs them."""
    from dnadis.classification.classifier import (
        _build_ref_footprints, assign_ref_copies, demote_split_copies,
    )
    from dnadis.detection.rearrangements import mark_fission_pieces
    fps = _build_ref_footprints(rows)
    assign_ref_copies(clfs, fps)
    found = mark_fission_pieces(clfs, rows, {"chr1": _CHR_LEN}, telomere_results)
    demote_split_copies(clfs, fps)
    return found


def _fission_rows(split: int = 16_000_000):
    """Contig A carries chr1 [0, split), contig B chr1 [split, end)."""
    return (_side("A", split, "chr1", 0, split, 0, split)
            + _side("B", _CHR_LEN - split, "chr1", 0, _CHR_LEN - split,
                    split, _CHR_LEN, chain_id=10))


def _fission_calls(clfs, rows):
    return [c for c in detect_rearrangements(
        macro_block_rows=rows, best_ref={c.original_name: "chr1" for c in clfs},
        ref_lengths={"chr1": _CHR_LEN},
        query_lengths={c.original_name: c.contig_len for c in clfs},
        classifications=clfs, synteny_mode="nucleotide",
    ) if c.rearrangement_type == "fission"]


def test_fission_pieces_with_telomeres_are_called():
    """Two contigs with telomeres at both ends that tile one reference
    chromosome are one copy, both stay chromosome-scale, and each gets a
    high-confidence fission row."""
    a, b = _chrom_clf("A", 16_000_000), _chrom_clf("B", 24_000_000)
    rows = _fission_rows()
    found = _place([a, b], rows)
    assert a.ref_copy == b.ref_copy == 1
    assert [[c.original_name for c in f] for f in found] == [["A", "B"]]
    assert (a.ref_piece, b.ref_piece) == (1, 2)
    assert a.is_chromosome_scale and b.is_chromosome_scale
    calls = _fission_calls([a, b], rows)
    assert sorted((c.contig, c.ref_start, c.ref_end, c.confidence) for c in calls) == [
        ("A", 0, 16_000_000, "high"), ("B", 16_000_000, _CHR_LEN, "high"),
    ]
    assert all(c.partner_ref_id is None for c in calls)


def test_overlapping_full_length_copies_are_not_a_fission():
    """Two complete copies of one chromosome (homeologs, haplotypes) overlap
    on the reference: separate copies, no pieces, no call."""
    a, b = _chrom_clf("A", _CHR_LEN), _chrom_clf("B", _CHR_LEN)
    rows = (_side("A", _CHR_LEN, "chr1", 0, _CHR_LEN, 0, _CHR_LEN)
            + _side("B", _CHR_LEN, "chr1", 0, _CHR_LEN, 0, _CHR_LEN, chain_id=10))
    assert _place([a, b], rows) == []
    assert {a.ref_copy, b.ref_copy} == {1, 2}
    assert a.ref_piece is None and b.ref_piece is None
    assert _fission_calls([a, b], rows) == []


def test_split_copy_with_a_telomere_less_piece_is_not_a_fission():
    """A chromosome assembled in two pieces, one ending without a telomere at
    the break, is a split copy: the two-telomere-less piece is demoted."""
    a = _chrom_clf("A", 16_000_000, t3=False)
    b = _chrom_clf("B", 24_000_000)
    rows = _fission_rows()
    assert _place([a, b], rows) == []
    assert a.ref_copy == b.ref_copy
    assert a.ref_piece is None and b.ref_piece is None
    assert _fission_calls([a, b], rows) == []


def test_fission_pieces_must_be_complementary():
    """Pieces sharing more than _FISSION_MAX_OVERLAP of the shorter footprint
    are not a fission, even with telomeres at every end."""
    from dnadis.detection.rearrangements import _FISSION_MAX_OVERLAP
    share = int(16_000_000 * (_FISSION_MAX_OVERLAP + 0.1))
    a, b = _chrom_clf("A", 16_000_000), _chrom_clf("B", 24_000_000 + share)
    rows = (_side("A", 16_000_000, "chr1", 0, 16_000_000, 0, 16_000_000)
            + _side("B", 24_000_000 + share, "chr1", 0, 24_000_000 + share,
                    16_000_000 - share, _CHR_LEN, chain_id=10))
    # Shared bp below half the shorter footprint: still one copy.
    assert _place([a, b], rows) == []
    assert a.ref_copy == b.ref_copy and a.ref_piece is None


def test_two_telomere_contig_with_a_degenerate_footprint_is_not_a_piece():
    """A contig whose end blocks align near one reference position has no
    stretch of the reference to complement another piece; the remaining
    contig alone is not a fission."""
    a = _chrom_clf("A", _CHR_LEN)
    b = _chrom_clf("B", 2_000_000)
    rows = (_side("A", _CHR_LEN, "chr1", 0, 30_000_000, 0, 30_000_000)
            + _side("B", 2_000_000, "chr1", 0, 2_000_000,
                    35_000_000, 36_000_000, chain_id=10))
    assert _place([a, b], rows) == []


def test_interstitial_telomeric_repeat_break_is_not_a_fission():
    """An assembly break inside an interstitial telomeric array in
    head-to-tail orientation leaves the right piece starting with the motif
    itself, which points into the contig: no 5' telomere (wrong_strand), and
    the fission rule requires arrays pointing outward."""
    from dnadis.detection.telomere import detect_telomeres_single
    import random
    rng = random.Random(1)
    unique = lambda n: "".join(rng.choice("ACGT") for _ in range(n))
    itr = "TTTAGGG" * 300
    left_piece = "CCCTAAA" * 300 + unique(30_000) + itr[:1050]
    right_piece = itr[1050:] + unique(30_000) + "TTTAGGG" * 300
    ta, tb = detect_telomeres_single(left_piece), detect_telomeres_single(right_piece)
    assert ta.has_5p_telomere and ta.has_3p_telomere
    assert ta.telomere_5p_outward and ta.telomere_3p_outward
    assert not tb.has_5p_telomere and tb.has_3p_telomere
    assert tb.telomere_5p_status == "wrong_strand"
    assert not tb.telomere_5p_outward and tb.telomere_3p_outward

    a, b = _chrom_clf("A", 16_000_000), _chrom_clf("B", 24_000_000)
    rows = _fission_rows()
    assert _place([a, b], rows, telomere_results={"A": ta, "B": tb}) == []
    assert a.ref_piece is None and b.ref_piece is None
    # Same pieces with outward arrays at the break: called.
    assert len(_place([a, b], rows, telomere_results={"A": ta, "B": ta})) == 1


def test_fission_piece_names():
    """Pieces are named _p1/_p2 in reference order, never _f or _c alone;
    beside another copy the fission copy takes a _c number."""
    from dnadis.classification.classifier import generate_contig_names
    a, b = _chrom_clf("A", 16_000_000), _chrom_clf("B", 24_000_000)
    rows = _fission_rows()
    _place([a, b], rows)
    names = generate_contig_names([a, b], {"A": a.contig_len, "B": b.contig_len}, None)
    assert names == {"A": "chr1_p1", "B": "chr1_p2"}

    a, b = _chrom_clf("A", 16_000_000, identity=0.95), _chrom_clf("B", 24_000_000, identity=0.95)
    h = _chrom_clf("H", _CHR_LEN, identity=0.99)
    rows = rows + _side("H", _CHR_LEN, "chr1", 0, _CHR_LEN, 0, _CHR_LEN, chain_id=20)
    _place([a, b, h], rows)
    assert (a.ref_piece, b.ref_piece, h.ref_piece) == (1, 2, None)
    names = generate_contig_names(
        [a, b, h], {c.original_name: c.contig_len for c in (a, b, h)}, None)
    assert names == {"H": "chr1_c1", "A": "chr1_c2_p1", "B": "chr1_c2_p2"}


def test_piece_names_resolve_to_their_chromosome():
    from dnadis.utils.reference_utils import split_chrom_subgenome
    for name in ("chr1A_p1", "chr1A_c2_p2", "chr1A_s2_c1_p1", "chr1A_s1_f3", "chr1A_c2"):
        assert split_chrom_subgenome(name, dnadis_name=True) == ("chr1", "A"), name


def test_reference_ids_keep_a_piece_like_suffix():
    """A reference sequence named like a piece is its own sequence, not a
    piece of the chromosome; only dnadis contig names drop _p<n>."""
    from dnadis.utils.reference_utils import split_chrom_subgenome
    assert split_chrom_subgenome("chr3_p1") != ("chr3", "NA")
    assert split_chrom_subgenome("chr3_p1", dnadis_name=True) == ("chr3", "NA")


def test_fission_pieces_with_a_c_rich_motif_are_outward():
    """Arrays point outward whichever strand of the repeat --telomere-motif
    gives: C-rich runs at the 5' end, G-rich runs at the 3' end."""
    from dnadis.detection.telomere import detect_telomeres_single
    import random
    rng = random.Random(2)
    piece = ("CCCTAAA" * 300 + "".join(rng.choice("ACGT") for _ in range(30_000))
             + "TTTAGGG" * 300)
    for motif in ("TTTAGGG", "CCCTAAA"):
        t = detect_telomeres_single(piece, motif=motif)
        assert t.has_5p_telomere and t.has_3p_telomere, motif
        assert t.telomere_5p_outward and t.telomere_3p_outward, motif
    vert = "CCCTAA" * 300 + "ACGT" * 5_000 + "TTAGGG" * 300
    for motif in ("TTAGGG", "CCCTAA"):
        t = detect_telomeres_single(vert, motif=motif)
        assert t.telomere_5p_outward and t.telomere_3p_outward, motif
    # Inward arrays stay inward with either motif strand.
    inward = "TTTAGGG" * 300 + "ACGT" * 5_000 + "CCCTAAA" * 300
    for motif in ("TTTAGGG", "CCCTAAA"):
        t = detect_telomeres_single(inward, motif=motif)
        assert not t.telomere_5p_outward and not t.telomere_3p_outward, motif


def test_fission_coverage_threshold_follows_the_option():
    """mark_fission_pieces takes the coverage floor from the caller
    (--chr-scale-ref-coverage in classify_all_contigs)."""
    a, b = _chrom_clf("A", 12_000_000), _chrom_clf("B", 12_000_000)
    rows = (_side("A", 12_000_000, "chr1", 0, 12_000_000, 0, 12_000_000)
            + _side("B", 12_000_000, "chr1", 0, 12_000_000,
                    12_000_000, 24_000_000, chain_id=10))   # 60% of chr1
    from dnadis.classification.classifier import _build_ref_footprints, assign_ref_copies
    from dnadis.detection.rearrangements import mark_fission_pieces
    assign_ref_copies([a, b], _build_ref_footprints(rows))
    assert mark_fission_pieces([a, b], rows, {"chr1": _CHR_LEN}) == []
    assert len(mark_fission_pieces([a, b], rows, {"chr1": _CHR_LEN}, min_cover=0.5)) == 1


def test_fission_copy_counts_once_as_a_subgenome_copy():
    from dnadis.classification.classifier import _subgenome_copies
    a, b = _chrom_clf("A", 16_000_000), _chrom_clf("B", 24_000_000)
    h = _chrom_clf("H", _CHR_LEN)
    rows = _fission_rows() + _side("H", _CHR_LEN, "chr1", 0, _CHR_LEN, 0, _CHR_LEN, chain_id=20)
    _place([a, b, h], rows)
    copies = _subgenome_copies([a, b, h])
    assert sorted(c.original_name for c in copies) in (["A", "H"], ["B", "H"])


# ---------------------------------------------------------------------------
# Reference-span gate: copies of a short reference repeat
# ---------------------------------------------------------------------------

def _repeat_copy_rows(strand: str = "+", ref_span: int = 12_000,
                      ref_id: str = "chrB") -> list:
    """ctgA (assigned to chrA) holding six blocks of 40 kb, 50 kb apart,
    each aligned over the same ``ref_span`` bp of ``ref_id``: copies of a
    satellite or retrotransposon the reference holds a few kb of, chained
    in pairs.  With ``ref_span`` >= 300 kb the same blocks tile the
    reference instead: a real segment."""
    rows = _on_target_outside((50_000_000, 50_290_000))
    step = ref_span // 6 if ref_span >= 300_000 else 0
    for i in range(6):
        q = 50_000_000 + i * 50_000
        r0 = 1_000_000 + i * step
        r1 = r0 + (step if step else ref_span)
        rows.append(_macro_row("ctgA", _LONG, ref_id, qstart=q, qend=q + 40_000,
                               chain_id=10 + i, strand=strand, union_bp=11_000,
                               n_segments=2, gene_count=0,
                               ref_start=r0, ref_end=r1))
    return rows


def _repeat_partner_rows(ref_span: int) -> list:
    """ctgB (assigned to chrB) with a 2 Mb run to chrA over ``ref_span`` bp."""
    rows = [_macro_row("ctgB", 150_000_000, "chrB", qstart=0, qend=150_000_000,
                       union_bp=150_000_000, n_segments=1, gene_count=0,
                       ref_start=0, ref_end=150_000_000)]
    for i in range(4):
        q = 70_000_000 + i * 500_000
        r0 = 5_000_000 + (i * ref_span // 4)
        rows.append(_macro_row("ctgB", 150_000_000, "chrA", qstart=q,
                               qend=q + 500_000, chain_id=2 + i,
                               union_bp=500_000, n_segments=1, gene_count=0,
                               ref_start=r0, ref_end=r0 + max(ref_span // 4, 1)))
    return rows


def test_repeat_copies_over_short_reference_span_not_called():
    """A run 290 kb long on the query over 12 kb of reference is not a
    translocation, reciprocal partner or not."""
    rows = _repeat_copy_rows() + _repeat_partner_rows(2_000_000)
    assert _ctgA_chrB(_run(rows)) == []


def test_real_segment_with_the_same_query_layout_is_called():
    rows = _repeat_copy_rows(ref_span=300_000) + _repeat_partner_rows(2_000_000)
    calls = _ctgA_chrB(_run(rows))
    assert len(calls) == 1
    assert calls[0].rearrangement_type == "reciprocal_translocation"
    assert (calls[0].ref_start, calls[0].ref_end) == (1_000_000, 1_300_000)


def test_single_block_of_chained_copies_is_not_called():
    """Chaining joins two copies 120 kb apart, aligned to the same 10.7 kb
    of reference, into one block: 133 kb of query, 22 kb aligned."""
    rows = _on_target_outside((13_214_733, 13_348_237))
    rows.append(_macro_row("ctgA", _LONG, "chrB", qstart=13_214_733,
                           qend=13_348_237, chain_id=10, strand="-",
                           union_bp=21_931, n_segments=2, gene_count=0,
                           ref_start=16_509_814, ref_end=16_520_495))
    rows += _repeat_partner_rows(2_000_000)
    assert _ctgA_chrB(_run(rows)) == []


def test_repeat_run_on_partner_is_not_reciprocal_evidence():
    """A real chrB segment on ctgA stays a plain translocation when ctgB's
    only run to chrA is repeat copies over 12 kb of reference."""
    rows = _repeat_copy_rows(ref_span=300_000) + _repeat_partner_rows(12_000)
    calls = _ctgA_chrB(_run(rows))
    assert [c.rearrangement_type for c in calls] == ["translocation"]
    assert not [c for c in _run(rows) if c.contig == "ctgB"
                and c.partner_ref_id == "chrA"]


@pytest.mark.parametrize("ref_span, called", [(12_000, False), (300_000, True)])
def test_inverted_repeat_copies_need_reference_span(ref_span, called):
    """Inverted copies of a short repeat on the contig's own reference are
    not an inversion; inverted blocks tiling 300 kb of it are."""
    rows = [r for r in _repeat_copy_rows(strand="-", ref_span=ref_span,
                                         ref_id="chrA")]
    on_target = [r for r in rows if r[5] == "+"]
    # Give the on-target blocks reference coordinates (collinear with the
    # query), so only the inverted run is in question.
    rows = [r[:17] + (r[7], r[8]) if r in on_target else r for r in rows]
    inv = [c for c in _run(rows) if c.rearrangement_type == "inversion"]
    assert bool(inv) is called


def test_small_inversion_shorter_on_a_divergent_reference_is_called():
    """A 51.5 kb inversion that spans 47.4 kb of a divergent reference
    (indels) is called: the reference gate is a ratio, not 50 kb."""
    rows = [
        _macro_row("ctgA", _LONG, "chrA", qstart=0, qend=23_000_000,
                   union_bp=23_000_000, n_segments=1, gene_count=0,
                   ref_start=0, ref_end=23_000_000),
        _macro_row("ctgA", _LONG, "chrA", qstart=23_028_358, qend=23_079_888,
                   chain_id=2, strand="-", union_bp=51_530, n_segments=1,
                   gene_count=0, ref_start=23_020_000, ref_end=23_067_431),
        _macro_row("ctgA", _LONG, "chrA", qstart=23_100_000, qend=_LONG,
                   chain_id=3, union_bp=_LONG - 23_100_000, n_segments=1,
                   gene_count=0, ref_start=23_090_000, ref_end=_LONG),
    ]
    inv = [c for c in _run(rows) if c.rearrangement_type == "inversion"]
    assert len(inv) == 1
    assert inv[0].confidence == "medium"


def test_megabase_run_over_a_short_reference_repeat_is_not_called():
    """A 5.4 Mb run of satellite copies over 12 kb of reference."""
    rows = _on_target_outside((50_000_000, 55_400_000))
    for i in range(54):
        q = 50_000_000 + i * 100_000
        rows.append(_macro_row("ctgA", _LONG, "chrB", qstart=q,
                               qend=q + 100_000, chain_id=10 + i,
                               union_bp=40_000, n_segments=3, gene_count=0,
                               ref_start=3_614_916, ref_end=3_626_546))
    rows += _repeat_partner_rows(2_000_000)
    assert _ctgA_chrB(_run(rows)) == []


# ---------------------------------------------------------------------------
# Reference-span gate on alignment blocks rather than chain ranges
# ---------------------------------------------------------------------------

def _copies_chain_row(ref_hits: list, *, contig: str = "ctgA",
                      ref_id: str = "chrB", qstart: int = 50_000_000,
                      copy_bp: int = 20_000, gap: int = 30_000) -> tuple:
    """One chain of copies, ``copy_bp`` each, ``gap`` apart on the query,
    the i-th aligned at reference position ``ref_hits[i]``."""
    query_ivs = [(qstart + i * (copy_bp + gap), qstart + i * (copy_bp + gap) + copy_bp)
                 for i in range(len(ref_hits))]
    ref_ivs = sorted({(r, r + copy_bp) for r in ref_hits})
    return _macro_row(contig, _LONG, ref_id, qstart=query_ivs[0][0],
                      qend=query_ivs[-1][1], chain_id=10,
                      union_bp=copy_bp * len(ref_hits),
                      n_segments=len(ref_hits), gene_count=0,
                      ref_start=min(ref_hits), ref_end=max(ref_hits) + copy_bp,
                      ref_ivs=ref_ivs, query_ivs=query_ivs)


def test_chain_of_copies_with_one_distant_hit_is_not_called():
    """Five copies aligned to the same 20 kb of chrB and one aligned 3 Mb
    away, chained into one block: the chain's reference range is 3 Mb,
    the reference it aligns to is 40 kb against 120 kb of query."""
    row = _copies_chain_row([1_000_000] * 5 + [4_000_000])
    rows = _on_target_outside((row[7], row[8])) + [row]
    rows += _repeat_partner_rows(2_000_000)
    assert _ctgA_chrB(_run(rows)) == []


def test_sparse_copies_over_a_short_reference_stretch_are_not_called():
    """Two 20 kb copies 60 kb apart on the query, landing on different
    parts of a 34 kb reference stretch: their blocks align about as much
    reference as query, but the run spans 100 kb of query over 34 kb of
    reference."""
    row = _copies_chain_row([3_970_000, 3_984_000], copy_bp=20_000,
                            gap=60_000)
    rows = _on_target_outside((row[7], row[8])) + [row]
    rows += _repeat_partner_rows(2_000_000)
    assert _ctgA_chrB(_run(rows)) == []


def test_sparsely_aligned_single_copy_segment_is_called():
    """A divergent segment aligned over a third of its query span: its
    blocks align as much reference as query, whatever the gaps."""
    row = _copies_chain_row([1_000_000 + i * 50_000 for i in range(6)])
    rows = _on_target_outside((row[7], row[8])) + [row]
    rows += _repeat_partner_rows(2_000_000)
    calls = _ctgA_chrB(_run(rows))
    assert [c.rearrangement_type for c in calls] == ["reciprocal_translocation"]


def test_segment_duplicated_after_the_move_is_called():
    """Two tandem copies of a 60 kb segment, each over the same reference:
    the gate sits at 0.5, which a duplication reaches."""
    hits = [1_000_000 + i * 20_000 for i in range(3)] * 2
    row = _copies_chain_row(hits, gap=0)
    rows = _on_target_outside((row[7], row[8])) + [row]
    rows += _repeat_partner_rows(2_000_000)
    assert len(_ctgA_chrB(_run(rows))) == 1


def test_homeolog_double_alignment_does_not_double_the_reference_span():
    """Protein mode: a stretch whose genes align to both chr7A and chr7B,
    each over 40 kb of reference against 120 kb of query, is one run
    (homeologs share a key) and is not called: the reference counted is
    the run partner's, not both homeologs'."""
    rows = [
        _macro_row("ctg1", 30_000_000, "chr5A", qstart=0, qend=30_000_000,
                   union_bp=8_000_000, n_segments=1400, gene_count=1400),
    ]
    for ref_id in ("chr7A", "chr7B"):
        row = _copies_chain_row([1_000_000] * 5 + [4_000_000], contig="ctg1",
                                ref_id=ref_id, qstart=10_000_000)
        row = row[:1] + (30_000_000,) + row[2:15] + (6, 6) + row[17:]
        rows.append(row)
    calls = detect_rearrangements(
        macro_block_rows=rows,
        best_ref={"ctg1": "chr5A"},
        ref_lengths={"chr5A": 30_000_000, "chr7A": 30_000_000,
                     "chr7B": 30_000_000},
        query_lengths={"ctg1": 30_000_000},
        synteny_mode="protein",
    )
    assert [c for c in calls if c.contig == "ctg1"] == []


def test_sparse_partner_run_is_not_reciprocal_evidence():
    """ctgB's run to chrA spans 60 kb but aligns 6 kb, under the aligned
    content gate: it is not called, so it does not make ctgA's
    translocation reciprocal."""
    rows = _repeat_copy_rows(ref_span=300_000)
    rows += [
        _macro_row("ctgB", 150_000_000, "chrB", qstart=0, qend=150_000_000,
                   union_bp=150_000_000, n_segments=1, gene_count=0,
                   ref_start=0, ref_end=150_000_000),
        _macro_row("ctgB", 150_000_000, "chrA", qstart=70_000_000,
                   qend=70_060_000, chain_id=2, union_bp=6_000,
                   n_segments=3, gene_count=0,
                   ref_start=5_000_000, ref_end=5_060_000),
    ]
    calls = _ctgA_chrB(_run(rows))
    assert [c.rearrangement_type for c in calls] == ["translocation"]
