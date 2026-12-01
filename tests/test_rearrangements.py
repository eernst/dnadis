"""Tests for dnadis.detection.rearrangements.

Focus on the off-target gates and the terminal/whole-arm test that decide
whether marginal protein-mode evidence should produce a translocation call.
"""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from dnadis.detection.rearrangements import detect_rearrangements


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
) -> tuple:
    """Build a 19-field macro_block tuple matching chain_parsing's output."""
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
    )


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
            0, 1_490_000,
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

def _homeolog_rows(partner: str, genes: int) -> list:
    """ctg1 assigned to chr5A with a 2 Mb run of ``genes`` genes to
    ``partner``, and ctg2 assigned to ``partner`` with a run back to chr5A
    (reciprocity)."""
    return [
        _macro_row("ctg1", 30_000_000, "chr5A", qstart=0, qend=10_000_000,
                   union_bp=3_000_000, n_segments=500, gene_count=500),
        _macro_row("ctg1", 30_000_000, partner, qstart=10_000_000,
                   qend=12_000_000, chain_id=2, union_bp=400_000,
                   n_segments=genes, gene_count=genes),
        _macro_row("ctg1", 30_000_000, "chr5A", qstart=12_000_000,
                   qend=30_000_000, chain_id=3, union_bp=5_000_000,
                   n_segments=900, gene_count=900),
        _macro_row("ctg2", 30_000_000, partner, qstart=0, qend=30_000_000,
                   union_bp=8_000_000, n_segments=1400, gene_count=1400),
        _macro_row("ctg2", 30_000_000, "chr5A", qstart=14_000_000,
                   qend=14_300_000, chain_id=2, union_bp=60_000,
                   n_segments=10, gene_count=10),
    ]


def _ctg1_calls(rows: list, partner: str, mode: str) -> list:
    calls = detect_rearrangements(
        macro_block_rows=rows,
        best_ref={"ctg1": "chr5A", "ctg2": partner},
        ref_lengths={"chr5A": 30_000_000, partner: 30_000_000},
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
