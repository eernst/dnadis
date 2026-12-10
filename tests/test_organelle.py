"""Organelle (chrC/chrM) calls from BLAST evidence.

Each case is a small synthetic BLAST table: one row per HSP with query and
reference (subject) coordinates.
"""
from __future__ import annotations

import logging
from pathlib import Path

import pytest

from dnadis.detection.organelle import (
    OrganelleThresholds,
    call_organelles,
    end_join,
    one_to_one_ref_intervals,
    parse_organelle_blast,
)
from dnadis.utils.sequence_utils import is_hifiasm_circular

CHRC = 140_000
CHRM = 470_000
REF = {"chrC": CHRC, "chrM": CHRM}


def _hsp(contig, organelle, qs, qe, ss, se, pident=99.9):
    """One BLAST outfmt-6 row (1-based inclusive coordinates)."""
    length = qe - qs + 1
    return "\t".join(map(str, [
        contig, organelle, pident, length, 0, 0, qs, qe, ss, se, 0.0, 1000, 0,
    ]))


def _call(tmp_path: Path, rows, lengths, circular=None, genome_groups=None, **kw):
    blast = tmp_path / "organelle_blast.txt"
    blast.write_text("\n".join(rows) + "\n")
    return call_organelles(
        parse_organelle_blast(blast), lengths, REF,
        OrganelleThresholds(**kw), circular_contigs=circular, genome_groups=genome_groups,
    )


def _tiled(contig, organelle, contig_len, ref_start, ref_end, pident=99.9):
    """HSPs that align the whole contig to ref[ref_start:ref_end], repeating
    the reference window as often as needed (a concatemer when the contig is
    longer than the window)."""
    rows, q, unit = [], 1, ref_end - ref_start
    while q <= contig_len:
        n = min(unit, contig_len - q + 1)
        rows.append(_hsp(contig, organelle, q, q + n - 1,
                         ref_start + 1, ref_start + n, pident))
        q += n
    return rows


class TestCompleteCalls:
    def test_oversized_mitogenome_is_complete(self, tmp_path):
        """A 1.85x contig covering all of chrM (repeat-graph walk) is complete."""
        L = int(1.85 * CHRM)
        calls = _call(tmp_path, _tiled("ptg1l", "chrM", L, 0, CHRM), {"ptg1l": L})
        assert calls.chrM_contig == "ptg1l"
        hit = calls.hits["ptg1l"]
        assert hit.status == "complete" and hit.ref_coverage == pytest.approx(1.0)
        assert hit.length_ratio == pytest.approx(1.85, abs=1e-3)

    def test_mitogenome_above_cap_is_not_complete(self, tmp_path):
        L = int(3.2 * CHRM)
        calls = _call(tmp_path, _tiled("ptg1l", "chrM", L, 0, CHRM), {"ptg1l": L})
        assert calls.chrM_contig is None
        # Still the only contig covering chrM: a one-contig partial set
        assert calls.partial["chrM"] == ["ptg1l"]

    def test_collapsed_mito_repeats_shorter_than_reference(self, tmp_path):
        """0.66x of the reference length but covering all of it (the reference
        carries repeat copies the assembly collapses) is complete."""
        L = int(0.66 * CHRM)
        rows = [_hsp("ptg2c", "chrM", 1, L, 1, L),
                _hsp("ptg2c", "chrM", 1, CHRM - L, L + 1, CHRM)]
        calls = _call(tmp_path, rows, {"ptg2c": L})
        assert calls.chrM_contig == "ptg2c"

    def test_query_coverage_alone_is_not_enough(self, tmp_path):
        """Contig fully aligned, about reference length, but covering 68% of
        chrM: not complete (the old query-coverage test passed it)."""
        L = CHRM
        cov = int(0.68 * CHRM)
        rows = [_hsp("ptg3l", "chrM", 1, cov, 1, cov),
                _hsp("ptg3l", "chrM", cov + 1, L, 1, L - cov)]
        calls = _call(tmp_path, rows, {"ptg3l": L})
        assert calls.chrM_contig is None
        assert calls.hits["ptg3l"].ref_coverage == pytest.approx(0.68, abs=1e-3)
        assert "ptg3l" in calls.debris

    def test_chrC_in_length_window_but_partial_reference(self, tmp_path):
        """chrC-length contig covering 77.5% of chrC is not complete."""
        L = int(0.98 * CHRC)
        cov = int(0.775 * CHRC)
        rows = [_hsp("ptg4l", "chrC", 1, cov, 1, cov),
                _hsp("ptg4l", "chrC", cov + 1, L, 1, L - cov)]
        calls = _call(tmp_path, rows, {"ptg4l": L})
        assert calls.chrC_contig is None

    def test_chrC_missing_inverted_repeat_is_below_length_floor(self, tmp_path):
        """A contig lacking one inverted-repeat copy, 0.85x long: its IR
        aligns to both reference copies, but counted once it covers 0.85."""
        L = int(0.85 * CHRC)
        rows = [_hsp("ptg5l", "chrC", 1, L, 1, L),
                _hsp("ptg5l", "chrC", L - (CHRC - L) + 1, L, L + 1, CHRC)]
        calls = _call(tmp_path, rows, {"ptg5l": L})
        assert calls.hits["ptg5l"].ref_coverage == pytest.approx(0.85, abs=1e-3)
        assert calls.chrC_contig is None


# Plastome layout of the synthetic chrC reference (0-based, half-open):
# LSC, IRb, SSC, IRa, with IRa the reverse complement of IRb.
LSC_END, IRB_END, SSC_END = 82_000, 104_000, 118_000


def _ira_of_irb(start, end):
    """1-based subject start/end (minus strand) of IRa matching IRb[start:end]."""
    return CHRC - (start - LSC_END), CHRC - (end - LSC_END) + 1


class TestInvertedRepeats:
    """chrC reference coverage counts each contig position once."""

    def test_complete_plastome_with_ir_cross_matches(self, tmp_path):
        rows = [
            _hsp("cp1l", "chrC", 1, CHRC, 1, CHRC),
            # Each IR copy of the contig also matches the other reference copy
            _hsp("cp1l", "chrC", LSC_END + 1, IRB_END, CHRC, SSC_END + 1),
            _hsp("cp1l", "chrC", SSC_END + 1, CHRC, IRB_END, LSC_END + 1),
        ]
        calls = _call(tmp_path, rows, {"cp1l": CHRC})
        assert calls.chrC_contig == "cp1l"
        assert calls.hits["cp1l"].ref_coverage == pytest.approx(1.0)

    def test_cross_matches_taken_first_still_cover_both_copies(self, tmp_path):
        """Collinear HSPs broken at the IR boundaries: the IR cross-matches
        are as long and score higher, so they are taken first.  Each contig
        IR copy still covers one reference copy."""
        rows = [
            _hsp("cp2l", "chrC", 1, LSC_END, 1, LSC_END),
            _hsp("cp2l", "chrC", LSC_END + 1, IRB_END, LSC_END + 1, IRB_END),
            _hsp("cp2l", "chrC", IRB_END + 1, SSC_END, IRB_END + 1, SSC_END),
            _hsp("cp2l", "chrC", SSC_END + 1, CHRC, SSC_END + 1, CHRC),
            _hsp("cp2l", "chrC", LSC_END + 1, IRB_END, CHRC, SSC_END + 1, pident=99.95),
            _hsp("cp2l", "chrC", SSC_END + 1, CHRC, IRB_END, LSC_END + 1, pident=99.95),
        ]
        calls = _call(tmp_path, rows, {"cp2l": CHRC})
        assert calls.chrC_contig == "cp2l"
        assert calls.hits["cp2l"].ref_coverage == pytest.approx(1.0)

    def test_linear_contig_with_ir_copy_partly_missing(self, tmp_path):
        """Contig = the last 8.5 kb of IRa, then LSC + IRb + SSC + 1.7 kb of
        IRa: 0.92x the reference, inside the length window.  The union of
        HSPs covers the whole reference (IRb matches IRa); counted once,
        12.3 kb of IRa is missing and the contig is not complete.  At 0.92
        coverage it is a one-contig partial set."""
        tail = 8_500           # contig 1-8500 = ref IRa 131501-140000
        head = SSC_END + 1_700  # contig 8501-.. = ref 1-119700
        L = tail + head
        rows = [
            _hsp("ptg37l", "chrC", tail + 1, L, 1, head),
            _hsp("ptg37l", "chrC", 1, tail, CHRC - tail + 1, CHRC),
            # Cross-matches of each IR stretch to the other reference copy
            _hsp("ptg37l", "chrC", 1, tail, LSC_END + tail, LSC_END + 1),
            _hsp("ptg37l", "chrC", tail + LSC_END + 1, tail + IRB_END,
                 *_ira_of_irb(LSC_END + 1, IRB_END)),
            _hsp("ptg37l", "chrC", tail + SSC_END + 1, L, IRB_END, IRB_END - 1_700 + 1),
        ]
        calls = _call(tmp_path, rows, {"ptg37l": L})
        hit = calls.hits["ptg37l"]
        assert 0.90 <= hit.length_ratio <= 1.50
        assert hit.ref_coverage == pytest.approx(L / CHRC, abs=1e-3)
        assert calls.chrC_contig is None
        assert calls.partial["chrC"] == ["ptg37l"]

    def test_full_length_candidate_wins_over_contig_missing_ir(self, tmp_path):
        tail, head = 8_500, SSC_END + 1_700
        short = tail + head
        rows = [
            _hsp("short1l", "chrC", tail + 1, short, 1, head),
            _hsp("short1l", "chrC", 1, tail, CHRC - tail + 1, CHRC),
            _hsp("short1l", "chrC", tail + LSC_END + 1, tail + IRB_END,
                 *_ira_of_irb(LSC_END + 1, IRB_END)),
        ]
        # Linear plastome with 13 kb of end overlap (1.09x)
        full = CHRC + 13_000
        rows += [_hsp("full2l", "chrC", 1, CHRC, 1, CHRC),
                 _hsp("full2l", "chrC", CHRC + 1, full, 1, 13_000)]
        calls = _call(tmp_path, rows, {"short1l": short, "full2l": full})
        assert calls.chrC_contig == "full2l"
        unit = calls.hits["full2l"].unit
        assert (unit.start, unit.end, unit.reverse) == (0, CHRC, False)

    def test_partial_set_counts_ir_once(self, tmp_path):
        """LSC+IRb and SSC contigs: the union covers IRa through the IRb
        cross-match, but counted once they cover 0.84 (< 0.90): no set."""
        rows = [
            _hsp("a1l", "chrC", 1, IRB_END, 1, IRB_END),
            _hsp("a1l", "chrC", LSC_END + 1, IRB_END, *_ira_of_irb(LSC_END + 1, IRB_END)),
            _hsp("b2l", "chrC", 1, SSC_END - IRB_END, IRB_END + 1, SSC_END),
        ]
        calls = _call(tmp_path, rows, {"a1l": IRB_END, "b2l": SSC_END - IRB_END})
        assert "chrC" not in calls.partial

    def test_chrM_keeps_union_coverage(self, tmp_path):
        """Mitochondrial repeat copies collapsed in the assembly cover the
        reference only through cross-matches: chrM is not counted once."""
        L = int(0.66 * CHRM)
        rows = [_hsp("m1c", "chrM", 1, L, 1, L),
                _hsp("m1c", "chrM", 1, CHRM - L, L + 1, CHRM)]
        calls = _call(tmp_path, rows, {"m1c": L})
        assert calls.hits["m1c"].ref_coverage == pytest.approx(1.0)


class TestContigEnds:
    """A linear chrC contig is complete only when its ends meet on the
    reference; overlapping ends are trimmed to one copy."""

    def test_unclosed_contig_is_not_complete(self, tmp_path):
        """Contig = ref 5001-140000: 0.964x long and covering 0.964 of the
        reference, but its ends are 5 kb apart."""
        L = CHRC - 5_000
        rows = [_hsp("open1l", "chrC", 1, L, 5_001, CHRC)]
        calls = _call(tmp_path, rows, {"open1l": L})
        assert calls.hits["open1l"].ref_coverage == pytest.approx(0.964, abs=1e-3)
        assert calls.chrC_contig is None
        assert calls.partial["chrC"] == ["open1l"]
        # Marked circular by the assembler, its ends are still tested; a 5 kb
        # gap is within a larger --chrC-max-end-gap
        assert _call(tmp_path, rows, {"open1l": L}, circular={"open1l"}).chrC_contig is None
        assert _call(tmp_path, rows, {"open1l": L}, max_end_gap=5_000).chrC_contig == "open1l"

    def test_unclosed_minus_strand_contig(self, tmp_path):
        """sc566-like: the contig reads the reference backwards from 82 kb
        through the IRa, the SSC and part of the IRb, missing ref 82-88 kb."""
        L = CHRC - 6_000
        rows = [_hsp("rev1l", "chrC", 1, LSC_END, LSC_END, 1),
                _hsp("rev1l", "chrC", LSC_END + 1, L, CHRC, LSC_END + 6_001)]
        calls = _call(tmp_path, rows, {"rev1l": L})
        assert end_join(_hsps(rows), L, CHRC)[0] == 6_000
        assert calls.chrC_contig is None

    def test_small_gap_is_closed(self, tmp_path):
        L = CHRC - 600
        rows = [_hsp("near1l", "chrC", 1, L, 601, CHRC)]
        assert _call(tmp_path, rows, {"near1l": L}).chrC_contig == "near1l"

    def test_unaligned_end_sequence_fills_the_gap(self, tmp_path):
        """1.5 kb of divergent sequence at the contig start, where the
        reference has 1.5 kb the contig does not align to: 1 kb of it fills
        the gap, leaving 500 bp."""
        rows = [_hsp("div1l", "chrC", 1_501, CHRC, 1_501, CHRC)]
        assert end_join(_hsps(rows), CHRC, CHRC)[0] == 500
        assert _call(tmp_path, rows, {"div1l": CHRC}).chrC_contig == "div1l"

    def test_chimeric_end_does_not_fill_the_gap(self, tmp_path):
        """12 kb of reference missing between the ends, and 12 kb of
        unaligned (nuclear) sequence at one end: still open."""
        L = CHRC - 12_000 + 12_000
        rows = [_hsp("chi1l", "chrC", 1, CHRC - 12_000, 12_001, CHRC)]
        assert end_join(_hsps(rows), L, CHRC)[0] == 11_000
        assert _call(tmp_path, rows, {"chi1l": L}).chrC_contig is None

    def test_short_end_hsp_does_not_close_an_open_contig(self, tmp_path):
        """A 300 bp repeat at the contig end aligning next to where the
        contig starts does not close a contig missing 6 kb."""
        L = CHRC - 6_000 + 300
        rows = [_hsp("rep1l", "chrC", 1, CHRC - 6_000, 1, CHRC - 6_000),
                _hsp("rep1l", "chrC", CHRC - 6_000 + 1, L, CHRC - 300 + 1, CHRC)]
        assert end_join(_hsps(rows), L, CHRC)[0] == 6_000 - 300
        assert _call(tmp_path, rows, {"rep1l": L}).chrC_contig is None

    def test_overlapping_ends_trimmed_on_minus_strand(self, tmp_path):
        L = CHRC + 12_000
        rows = [_hsp("ovl1l", "chrC", 1, CHRC, CHRC, 1),
                _hsp("ovl1l", "chrC", CHRC + 1, L, CHRC, CHRC - 12_000 + 1)]
        assert end_join(_hsps(rows), L, CHRC) == (-12_000, (0, CHRC))
        calls = _call(tmp_path, rows, {"ovl1l": L})
        assert calls.chrC_contig == "ovl1l"
        unit = calls.hits["ovl1l"].unit
        assert (unit.start, unit.end, unit.reverse) == (0, CHRC, True)
        assert unit.ref_coverage == pytest.approx(1.0)
        assert calls.set_ref_coverage["chrC"] == pytest.approx(1.0)

    def test_copy_starts_after_unaligned_sequence(self, tmp_path):
        """1.5 kb of unaligned sequence before the first HSP: the copy
        starts at the first aligned base, not at the contig start."""
        L = 1_500 + CHRC + 12_000
        rows = [_hsp("pad1l", "chrC", 1_501, 1_500 + CHRC, 1, CHRC),
                _hsp("pad1l", "chrC", 1_501 + CHRC, L, 1, 12_000)]
        assert end_join(_hsps(rows), L, CHRC) == (-12_000, (1_500, 1_500 + CHRC))
        calls = _call(tmp_path, rows, {"pad1l": L})
        assert calls.chrC_contig == "pad1l"
        assert calls.hits["pad1l"].unit.ref_coverage == pytest.approx(1.0)

    def test_end_piece_aligning_elsewhere_is_not_an_overlap(self, tmp_path):
        """la0077-like: an unclosed contig (ref 7001-140000) whose first 2 kb
        align 50 kb away.  The ends look 48 kb overlapped, but no one-copy
        unit fits."""
        L = 2_000 + CHRC - 7_000
        rows = [_hsp("chim1l", "chrC", 1, 2_000, 50_001, 52_000, pident=94.0),
                _hsp("chim1l", "chrC", 2_001, L, 7_001, CHRC)]
        calls = _call(tmp_path, rows, {"chim1l": L})
        assert calls.chrC_contig is None

    def test_ends_on_opposite_strands_are_not_closed(self, tmp_path):
        L = CHRC
        rows = [_hsp("inv1l", "chrC", 1, 70_000, 1, 70_000),
                _hsp("inv1l", "chrC", 70_001, L, CHRC, 70_001)]
        assert end_join(_hsps(rows), L, CHRC) is None
        assert _call(tmp_path, rows, {"inv1l": L}).chrC_contig is None

    def test_least_overlap_wins_among_trimmed_copies(self, tmp_path):
        """Both trim to one copy; the contig with the smaller overlap wins
        even though its trimmed length is a few bp further from the
        reference."""
        rows, lengths = [], {}
        for c, extra, unit in (("big1l", 60_000, CHRC), ("small2l", 1_800, CHRC + 40)):
            L = unit + extra
            lengths[c] = L
            rows += [_hsp(c, "chrC", 1, unit, 1, CHRC),
                     _hsp(c, "chrC", unit + 1, L, 1, extra)]
        calls = _call(tmp_path, rows, lengths)
        assert calls.chrC_contig == "small2l"
        assert calls.hits["small2l"].unit.end == CHRC + 40

    def test_whole_circle_outranks_closer_length_with_missing_junction(self, tmp_path):
        """A contig missing 300 bp of reference where its ends meet, and one
        whose gap is filled by 600 bp of unaligned end sequence, both closer
        to the reference length, rank after a trimmed whole circle."""
        from dnadis.detection.organelle import junction_missing_bp

        unit = CHRC + 4_000  # the sample's plastome is longer than the reference
        lengths = {"gap1l": CHRC - 300, "fill1l": CHRC, "ovl1l": unit + 8_000}
        rows = [_hsp("gap1l", "chrC", 1, CHRC - 300, 301, CHRC),
                _hsp("fill1l", "chrC", 601, CHRC, 601, CHRC),
                # 4 kb inserted relative to the reference, then the overlap
                _hsp("ovl1l", "chrC", 1, 70_000, 1, 70_000),
                _hsp("ovl1l", "chrC", 74_001, unit, 70_001, CHRC),
                _hsp("ovl1l", "chrC", unit + 1, unit + 8_000, 1, 8_000)]
        # The filled gap closes, but 600 bp of reference are missing
        assert end_join(_hsps(rows[1:2]), CHRC, CHRC)[0] == 0
        calls = _call(tmp_path, rows, lengths)
        assert junction_missing_bp(_hsps(rows[1:2]), CHRC, CHRC) == 600
        assert junction_missing_bp(_hsps(rows[:1]), CHRC - 300, CHRC) == 300
        assert calls.chrC_contig == "ovl1l"
        assert calls.hits["ovl1l"].unit.end - calls.hits["ovl1l"].unit.start == unit
        assert {"gap1l", "fill1l"} <= calls.debris

    def test_chrM_ends_are_not_tested(self, tmp_path):
        L = int(0.8 * CHRM)
        rows = [_hsp("m2l", "chrM", 1, L, 1, L), _hsp("m2l", "chrM", 1, CHRM - L, L + 1, CHRM)]
        calls = _call(tmp_path, rows, {"m2l": L})
        assert calls.chrM_contig == "m2l" and calls.hits["m2l"].unit is None


def _hsps(rows):
    """Parsed HSP tuples of the rows of one contig."""
    import tempfile
    with tempfile.TemporaryDirectory() as d:
        p = Path(d) / "b.txt"
        p.write_text("\n".join(rows) + "\n")
        (ev,) = parse_organelle_blast(p).values()
    return ev.hsps


def test_one_to_one_ref_intervals_trims_overlaps():
    hsps = [
        (0, 100, 0.999, 100, 1000, 1100, False),
        # Overlaps the first on the query: only query 100-150 is new, which
        # is reference 2000-2050 on the minus strand
        (50, 150, 0.999, 100, 2000, 2100, True),
        # Reference already covered by the first HSP
        (300, 400, 0.999, 100, 1000, 1100, False),
    ]
    assert one_to_one_ref_intervals(hsps) == [(1000, 1100), (2000, 2050)]


class TestConcatemers:
    def test_chrC_concatemer_above_cap_and_one_unit_preferred(self, tmp_path):
        lengths = {"cat7l": int(7.5 * CHRC), "cat14l": int(1.4 * CHRC), "unit1l": CHRC + 300}
        rows = []
        for c, L in lengths.items():
            rows += _tiled(c, "chrC", L, 0, CHRC)
        calls = _call(tmp_path, rows, lengths)
        assert calls.chrC_contig == "unit1l"
        # Candidates that lose the ranking stay organelle debris
        assert {"cat7l", "cat14l"} <= calls.debris
        assert calls.hits["cat14l"].status == "debris"

    def test_only_concatemer_is_cut_to_one_unit(self, tmp_path):
        L = int(7.5 * CHRC)
        calls = _call(tmp_path, _tiled("cat7l", "chrC", L, 0, CHRC), {"cat7l": L})
        assert calls.chrC_contig == "cat7l"
        unit = calls.hits["cat7l"].unit
        assert (unit.start, unit.end, unit.reverse) == (0, CHRC, False)
        assert unit.ref_coverage == pytest.approx(1.0)
        assert calls.set_ref_coverage["chrC"] == pytest.approx(1.0)

    def test_concatemer_offset_from_reference_start(self, tmp_path):
        """The unit starts where the contig reaches the reference start."""
        L, off = int(3.3 * CHRC), 50_000
        rows = [_hsp("cat", "chrC", 1, off, CHRC - off + 1, CHRC)]
        rows += [_hsp("cat", "chrC", q, min(q + CHRC - 1, L), 1, min(CHRC, L - q + 1))
                 for q in range(off + 1, L + 1, CHRC)]
        calls = _call(tmp_path, rows, {"cat": L})
        unit = calls.hits["cat"].unit
        assert (unit.start, unit.end) == (off, off + CHRC)

    def test_short_concatemer_with_reference_start_late_in_a_copy(self, tmp_path):
        """1.7 copies whose reference start is 80% into the first copy: no
        window starting at the reference start fits, one at another anchor
        position does."""
        L, off = int(1.7 * CHRC), int(0.8 * CHRC)
        rows = [_hsp("cat", "chrC", 1, off, CHRC - off + 1, CHRC),
                _hsp("cat", "chrC", off + 1, L, 1, L - off)]
        calls = _call(tmp_path, rows, {"cat": L})
        assert calls.chrC_contig == "cat"
        unit = calls.hits["cat"].unit
        assert unit.end - unit.start == CHRC and unit.ref_coverage == pytest.approx(1.0)

    def test_reverse_strand_concatemer(self, tmp_path):
        L = 3 * CHRC
        rows = [_hsp("rev", "chrC", q, q + CHRC - 1, CHRC, 1) for q in range(1, L, CHRC)]
        calls = _call(tmp_path, rows, {"rev": L})
        unit = calls.hits["rev"].unit
        assert unit.reverse and unit.end - unit.start == CHRC
        assert unit.ref_coverage == pytest.approx(1.0)

    def test_head_to_head_concatemer_is_not_cut(self, tmp_path):
        """Units alternate strand: every one-period window is half inverted."""
        L = 4 * CHRC
        rows = []
        for i, q in enumerate(range(1, L, CHRC)):
            ss, se = (1, CHRC) if i % 2 == 0 else (CHRC, 1)
            rows.append(_hsp("pal", "chrC", q, q + CHRC - 1, ss, se))
        calls = _call(tmp_path, rows, {"pal": L})
        assert calls.chrC_contig is None
        assert calls.partial["chrC"] == ["pal"]

    def test_mitochondrial_contigs_are_not_cut(self, tmp_path):
        L = int(3.5 * CHRM)
        calls = _call(tmp_path, _tiled("mwalk", "chrM", L, 0, CHRM), {"mwalk": L})
        assert calls.chrM_contig is None
        assert calls.hits["mwalk"].unit is None

    def test_circular_mark_does_not_outrank_closure(self, tmp_path):
        """A contig marked circular whose ends overlap by 0.3 copies is
        trimmed like a linear one, and the contig whose ends meet exactly
        wins."""
        lengths = {"ptg10l": CHRC, "ptg11c": int(1.3 * CHRC)}
        rows = []
        for c, L in lengths.items():
            rows += _tiled(c, "chrC", L, 0, CHRC)
        calls = _call(tmp_path, rows, lengths)
        assert calls.chrC_contig == "ptg10l"
        assert calls.debris == {"ptg11c"}
        assert calls.hits["ptg11c"].unit.end - calls.hits["ptg11c"].unit.start == CHRC

    def test_chrM_prefers_circular(self, tmp_path):
        """chrM ends are not tested, so the assembler's mark ranks first."""
        lengths = {"ptg20l": CHRM, "ptg21c": int(1.3 * CHRM)}
        rows = []
        for c, L in lengths.items():
            rows += _tiled(c, "chrM", L, 0, CHRM)
        calls = _call(tmp_path, rows, lengths)
        assert calls.chrM_contig == "ptg21c"


class TestPartialSets:
    def test_split_mitogenome_forms_partial_set(self, tmp_path):
        """Three subgenomic contigs (55%, 50%, 30% of chrM, overlapping) and one
        redundant piece: the fewest that reach 90% form the set."""
        spans = {
            "ptg20c": (0, int(0.55 * CHRM)),
            "ptg21l": (int(0.45 * CHRM), int(0.95 * CHRM)),
            "ptg22l": (int(0.70 * CHRM), CHRM),
            "ptg23l": (int(0.10 * CHRM), int(0.30 * CHRM)),  # inside ptg20c
        }
        rows, lengths = [], {}
        for c, (s, e) in spans.items():
            lengths[c] = e - s
            rows.append(_hsp(c, "chrM", 1, e - s, s + 1, e))
        calls = _call(tmp_path, rows, lengths, circular={"ptg20c"})
        assert calls.chrM_contig is None
        assert calls.partial["chrM"] == ["ptg20c", "ptg21l"]
        assert calls.set_ref_coverage["chrM"] == pytest.approx(0.95, abs=1e-3)
        assert {"ptg22l", "ptg23l"} <= calls.debris
        assert calls.hits["ptg21l"].status == "partial"
        # Members are oriented, not rotated, circular or not
        assert not calls.hits["ptg20c"].layout.circle

    def test_set_below_threshold_is_debris(self, tmp_path):
        rows = [_hsp("a", "chrM", 1, 200_000, 1, 200_000),
                _hsp("b", "chrM", 1, 150_000, 200_001, 350_000)]
        calls = _call(tmp_path, rows, {"a": 200_000, "b": 150_000})
        assert "chrM" not in calls.partial
        assert calls.debris == {"a", "b"}
        assert calls.organelle_contigs() == {"a", "b"}

    def test_mostly_nuclear_contig_cannot_join_set(self, tmp_path):
        """A contig with only 60% organelle sequence (e.g. a nuclear insertion
        with flanks) adds reference coverage but is not a set member."""
        rows = [_hsp("m1", "chrM", 1, 300_000, 1, 300_000),
                _hsp("numt", "chrM", 50_001, 170_000, 300_001, 420_000)]
        lengths = {"m1": 300_000, "numt": 200_000}
        calls = _call(tmp_path, rows, lengths)
        assert "chrM" not in calls.partial
        assert calls.hits["numt"].coverage == pytest.approx(0.6)
        assert "numt" in calls.debris

    def test_member_with_overlapping_ends_is_written_whole(self, tmp_path):
        """A linear contig whose ends overlap by one copy, but whose copy
        misses 10 kb of the reference (0.93 ref cov), is a partial set
        member: written whole, oriented but not rotated to its copy."""
        L = 142_000
        rows = [_hsp("gap1l", "chrC", 1, 30_000, 30_001, 60_000),
                _hsp("gap1l", "chrC", 30_001, 100_000, 70_001, CHRC),
                _hsp("gap1l", "chrC", 100_001, 130_000, 1, 30_000),
                _hsp("gap1l", "chrC", 130_001, L, 30_001, 42_000)]
        calls = _call(tmp_path, rows, {"gap1l": L})
        hit = calls.hits["gap1l"]
        assert calls.partial["chrC"] == ["gap1l"] and hit.unit is not None
        assert (hit.layout.reverse, hit.layout.origin, hit.layout.circle) == (False, 0, False)

    def test_set_threshold_flag(self, tmp_path):
        # Together 400 kb of 470 kb (0.85): below the 0.90 default
        rows = [_hsp("a", "chrM", 1, 250_000, 1, 250_000),
                _hsp("b", "chrM", 1, 150_000, 250_001, 400_000)]
        lengths = {"a": 250_000, "b": 150_000}
        assert "chrM" not in _call(tmp_path, rows, lengths).partial
        loose = _call(tmp_path, rows, lengths, set_min_ref_cov=0.85)
        assert loose.partial["chrM"] == ["a", "b"]


class TestOrganelleAssignment:
    def test_plastid_fragment_with_mtpt_hit_is_chrC(self, tmp_path):
        """A chloroplast fragment also matches plastid-derived stretches of the
        mitogenome (85% at 97.7%); it is chrC debris, not chrM."""
        L = 20_000
        rows = [_hsp("frag", "chrC", 1, L, 30_001, 30_000 + L, 99.7),
                _hsp("frag", "chrM", 1, int(0.85 * L), 100_001, 100_000 + int(0.85 * L), 97.7)]
        calls = _call(tmp_path, rows, {"frag": L})
        assert calls.hits["frag"].organelle_type == "chrC"
        assert calls.debris == {"frag"}

    def test_low_query_coverage_is_not_called(self, tmp_path):
        rows = [_hsp("nuc", "chrM", 1, 30_000, 1, 30_000)]
        calls = _call(tmp_path, rows, {"nuc": 100_000})
        assert calls.organelle_contigs() == set()
        assert calls.hits == {}

    def test_blast_coordinates_are_inclusive(self, tmp_path):
        rows = [_hsp("x", "chrC", 1, CHRC, 1, CHRC)]
        calls = _call(tmp_path, rows, {"x": CHRC})
        assert calls.hits["x"].coverage == 1.0
        assert calls.hits["x"].ref_coverage == 1.0


@pytest.mark.parametrize("name, circular", [
    ("ptg000010c", True), ("ptg000010l", False),
    ("h1tg000049c", True), ("h2tg000019c", True), ("h1tg000049l", False),
    ("utg000003c", True), ("ptg000010c_RagTag", True), ("ptg000010ctg", False),
    ("LPlike_H1_h2tg000039c", False),
])
def test_hifiasm_circular_names(name, circular):
    assert is_hifiasm_circular(name) is circular


def test_legacy_length_tolerance_config_warns(tmp_path, caplog):
    from dnadis.utils.config import load_config

    cfg = tmp_path / "c.toml"
    cfg.write_text("[thresholds_organelle]\nchrM_len_tolerance = 0.2\norganelle_min_ref_cov = 0.9\n")
    with caplog.at_level(logging.WARNING):
        flat = load_config(cfg)
    assert flat == {"organelle_min_ref_cov": 0.9}
    assert "chrM_len_tolerance" in caplog.text


def test_classifier_names_partial_set_and_routes_fasta(tmp_path):
    """Partial members keep chrM_1/chrM_2 names and go to organelles FASTA."""
    from dnadis.classification.classifier import assign_contig_names, classify_all_contigs
    from dnadis.models import ChainEvidenceResult, OrganelleHit
    from dnadis.output.fasta_output import _CATEGORY_BY_CLASS

    fa = tmp_path / "q.fa"
    seqs = {"m1": "ACGT" * 50, "m2": "ACGT" * 40, "c1": "ACGT" * 30, "d1": "ACGT" * 10}
    fa.write_text("".join(f">{k}\n{v}\n" for k, v in seqs.items()))
    lengths = {k: len(v) for k, v in seqs.items()}
    hits = {
        "m1": OrganelleHit("chrM", 1.0, 0.999, 0.6, 0.55, "partial"),
        "m2": OrganelleHit("chrM", 1.0, 0.999, 0.5, 0.45, "partial"),
        "c1": OrganelleHit("chrC", 1.0, 0.999, 1.0, 0.97, "complete"),
        "d1": OrganelleHit("chrC", 0.55, 0.99, 0.1, 0.05, "debris"),
    }
    ev = ChainEvidenceResult(
        qlens_from_paf={}, qr_union_bp={}, qr_matches={}, qr_alnlen={},
        qr_gene_count={}, contig_total={}, contig_refs={}, qr_score_topk={},
        qr_weight_all={}, qr_nchains_kept={}, best_ref={}, best_score={},
        best_bp={}, second_ref={}, second_score={}, second_bp={},
        chain_segments_rows=[], macro_block_rows=[], chain_summary_rows=[],
        qr_ref_span_bp={}, qr_best_chain_ident={},
    )
    clfs = classify_all_contigs(
        query_fasta=fa, query_lengths=lengths, best_ref={}, chr_like_minlen=10**9,
        ev=ev, ref_gene_counts={}, chrC_contig="c1", chrM_contig=None,
        organelle_debris={"d1"}, rdna_contigs=set(), cobionts={},
        chromosome_debris=set(), other_debris=set(), add_subgenome_suffix=None,
        organelle_partial={"chrM": ["m1", "m2"]}, organelle_hits=hits,
    )
    by = {c.original_name: c for c in clfs}
    assert (by["m1"].classification, by["m1"].new_name) == ("organelle_partial", "chrM_1")
    assert (by["m2"].new_name, by["m2"].assigned_ref_id) == ("chrM_2", "chrM")
    assert by["m1"].organelle_ref_cov == 0.55
    assert (by["c1"].classification, by["c1"].new_name) == ("organelle_complete", "chrC")
    assert by["c1"].classification_confidence == "medium"  # ref cov < 0.98
    assert by["d1"].classification == "organelle_fragment"
    assert by["d1"].classification_confidence == "low"
    assign_contig_names(clfs, lengths, None, overwrite=True)
    assert {c.new_name for c in clfs if c.original_name in ("m1", "m2", "c1")} == {"chrM_1", "chrM_2", "chrC"}
    assert _CATEGORY_BY_CLASS["organelle_partial"] == "organelles"


class TestForeignGenome:
    """A second plastome in the sample (another species) passing the complete
    tests must not be picked over the assembly's own plastome."""

    def _rows(self):
        lengths = {"own_a": 173_000, "own_b": 217_000, "frag": 60_000, "foreign": 140_200}
        rows = []
        for c in ("own_a", "own_b"):
            rows += _tiled(c, "chrC", lengths[c], 0, CHRC, 99.3)
        rows += _tiled("foreign", "chrC", lengths["foreign"], 0, CHRC, 94.5)
        rows.append(_hsp("frag", "chrC", 1, 60_000, 1, 60_000, 99.3))
        return rows, lengths

    def test_main_genome_wins_over_closer_length(self, tmp_path):
        rows, lengths = self._rows()

        def grouper(organelle, candidates, assigned):
            group_of = {c: (1 if c == "foreign" else 0) for c in candidates}
            bp = {0: sum(lengths[c] for c in assigned if c != "foreign"), 1: lengths["foreign"]}
            return group_of, bp

        calls = _call(tmp_path, rows, lengths, genome_groups=grouper)
        assert calls.chrC_contig == "own_a"
        assert calls.other_genomes == {"chrC": ["foreign"]}
        assert "foreign" in calls.debris
        # Without grouping, the foreign plastome is closest to reference length
        assert _call(tmp_path, rows, lengths).chrC_contig == "foreign"

    def test_single_genome_is_unchanged(self, tmp_path):
        rows, lengths = self._rows()
        calls = _call(tmp_path, rows, lengths,
                      genome_groups=lambda o, cands, a: ({c: 0 for c in cands}, {0: 1}))
        assert calls.chrC_contig == "foreign" and calls.other_genomes == {}


def test_group_by_identity_links_copies_and_weights_fragments(tmp_path):
    from dnadis.detection.organelle import group_by_identity

    lengths = {"a": 1000, "b": 1500, "x": 1000, "f1": 400, "f2": 300}
    rows = [
        _hsp("a", "b", 1, 1000, 1, 1000, 99.9), _hsp("b", "a", 1, 1000, 1, 1000, 99.9),
        _hsp("x", "a", 1, 1000, 1, 1000, 94.5), _hsp("a", "x", 1, 1000, 1, 1000, 94.5),
        _hsp("f1", "b", 1, 400, 1, 400, 99.8),
        _hsp("f2", "x", 1, 300, 1, 300, 99.9),
    ]
    blast = tmp_path / "g.txt"
    blast.write_text("\n".join(rows) + "\n")
    group_of, bp = group_by_identity(
        parse_organelle_blast(blast), ["a", "b", "x"], ["a", "b", "x", "f1", "f2"], lengths)
    assert group_of["a"] == group_of["b"] != group_of["x"]
    assert bp[group_of["a"]] == 1000 + 1500 + 400
    assert bp[group_of["x"]] == 1000 + 300


def test_blast_genome_grouper_end_to_end(tmp_path):
    """Real megablast on random sequences: two near-identical copies and a 6%
    divergent genome form two groups."""
    import random
    from dnadis.detection.organelle import blast_genome_grouper
    from dnadis.utils.io_utils import have_exe

    if not (have_exe("blastn") and have_exe("makeblastdb")):
        pytest.skip("BLAST+ not installed")
    rng = random.Random(1)

    def mutate(seq, rate):
        return "".join(rng.choice("ACGT".replace(b, "")) if rng.random() < rate else b for b in seq)

    base = "".join(rng.choice("ACGT") for _ in range(20_000))
    seqs = {"a": base, "b": mutate(base, 0.001), "x": mutate(base, 0.06), "f": base[:5_000]}
    fa = tmp_path / "q.fa"
    fa.write_text("".join(f">{k}\n{v}\n" for k, v in seqs.items()))
    lengths = {k: len(v) for k, v in seqs.items()}
    group_of, bp = blast_genome_grouper(fa, lengths, tmp_path / "w", 1)("chrC", ["a", "b", "x"], ["f"])
    assert group_of["a"] == group_of["b"] != group_of["x"]
    assert bp[group_of["a"]] == 45_000


def test_repeat_cross_hits_do_not_split_one_genome(tmp_path):
    """Two copies of a mitogenome: long collinear HSPs at 99.97% plus many
    cross-matches between repeat copies at ~85%. Pooled identity drops below
    99%; identity over non-overlapping best HSPs keeps them one genome."""
    from dnadis.detection.organelle import group_by_identity

    lengths = {"m1": 174_000, "m2": 174_000}
    rows = []
    for q, s in (("m1", "m2"), ("m2", "m1")):
        rows += [_hsp(q, s, 1, 80_000, 1, 80_000, 99.97),
                 _hsp(q, s, 80_001, 174_000, 80_001, 174_000, 99.99)]
        rows += [_hsp(q, s, 1000 * i + 1, 1000 * i + 6000, 100_001, 106_000, 85.0)
                 for i in range(0, 160, 2)]
    blast = tmp_path / "g.txt"
    blast.write_text("\n".join(rows) + "\n")
    pairs = parse_organelle_blast(blast)
    pooled = pairs[("m1", "m2")].matches / pairs[("m1", "m2")].aln_len
    assert pooled < 0.99
    group_of, _ = group_by_identity(pairs, ["m1", "m2"], [], lengths)
    assert group_of["m1"] == group_of["m2"]


class TestTwoMitogenomes:
    """One contig each from two mitogenomes (the sample's own and another
    species'): sequence amounts are similar, so read depth decides."""

    lengths = {"own_c": 250_000, "other_l": 300_000}

    def _rows(self):
        rows = []
        for c, L in self.lengths.items():  # each covers all of chrM
            rows += [_hsp(c, "chrM", 1, L, 1, L), _hsp(c, "chrM", 1, CHRM - L, L + 1, CHRM)]
        return rows

    @staticmethod
    def _grouper(organelle, candidates, assigned):
        group_of = {c: (0 if c == "own_c" else 1) for c in candidates}
        return group_of, {0: 250_000, 1: 300_000}

    def test_similar_amounts_keep_all_candidates(self, tmp_path):
        calls = _call(tmp_path, self._rows(), self.lengths,
                      circular={"own_c"}, genome_groups=self._grouper)
        assert calls.other_genomes == {}
        assert calls.chrM_contig == "own_c"  # circular first
        assert calls.complete_candidates["chrM"] == ["own_c", "other_l"]

    def test_read_depth_repicks(self, tmp_path):
        from dnadis.detection.organelle import repick_by_read_depth

        calls = _call(tmp_path, self._rows(), self.lengths, genome_groups=self._grouper)
        assert calls.chrM_contig == "other_l"  # no circularity: closest length
        swaps = repick_by_read_depth(calls, {"own_c": 608.0, "other_l": 16.0}, self.lengths)
        assert swaps == {"chrM": ("other_l", "own_c")}
        assert calls.chrM_contig == "own_c"
        assert calls.hits["own_c"].status == "complete"
        assert calls.hits["other_l"].status == "debris" and "other_l" in calls.debris
        assert calls.other_genomes == {"chrM": ["other_l"]}
        # Already the high-depth genome: no change
        assert repick_by_read_depth(calls, {"own_c": 608.0, "other_l": 16.0}, self.lengths) == {}

    def test_no_depth_no_change(self, tmp_path):
        from dnadis.detection.organelle import repick_by_read_depth

        calls = _call(tmp_path, self._rows(), self.lengths, genome_groups=self._grouper)
        assert repick_by_read_depth(calls, {}, self.lengths) == {}
        assert calls.chrM_contig == "other_l"


def test_classifier_describes_cut_unit(tmp_path):
    from dnadis.classification.classifier import classify_all_contigs
    from dnadis.detection.organelle import OrganelleUnit
    from dnadis.models import ChainEvidenceResult, OrganelleHit

    fa = tmp_path / "q.fa"
    fa.write_text(">cat\n" + "ACGT" * 1000 + "\n")
    hit = OrganelleHit("chrC", 1.0, 0.997, 4000 / 1000, 1.0, "complete",
                       unit=OrganelleUnit(100, 1100, True, 0.99, 0.98, 0.996))
    ev = ChainEvidenceResult(
        qlens_from_paf={}, qr_union_bp={}, qr_matches={}, qr_alnlen={},
        qr_gene_count={}, contig_total={}, contig_refs={}, qr_score_topk={},
        qr_weight_all={}, qr_nchains_kept={}, best_ref={}, best_score={},
        best_bp={}, second_ref={}, second_score={}, second_bp={},
        chain_segments_rows=[], macro_block_rows=[], chain_summary_rows=[],
        qr_ref_span_bp={}, qr_best_chain_ident={},
    )
    clfs = classify_all_contigs(
        query_fasta=fa, query_lengths={"cat": 4000}, best_ref={}, chr_like_minlen=10**9,
        ev=ev, ref_gene_counts={}, chrC_contig="cat", chrM_contig=None,
        organelle_debris=set(), rdna_contigs=set(), cobionts={},
        chromosome_debris=set(), other_debris=set(), add_subgenome_suffix=None,
        organelle_hits={"cat": hit},
    )
    c = clfs[0]
    assert c.organelle_unit == (100, 1100, True)
    assert (c.organelle_ref_cov, c.organelle_len_ratio) == (0.99, 1.0)
    assert c.classification_confidence == "high"


def test_low_query_coverage_candidate_survives_for_depth_repick(tmp_path):
    """With --organelle-min-cov below the 0.5 debris floor, a candidate that
    is not chosen stays in hits so the read-depth re-pick can use it."""
    from dnadis.detection.organelle import repick_by_read_depth

    lengths = {"a": CHRC, "b": int(CHRC / 0.45)}
    rows = [_hsp("a", "chrC", 1, CHRC, 1, CHRC)]
    rows.append(_hsp("b", "chrC", 1, CHRC, 1, CHRC))  # 45% of b aligned
    grouper = lambda o, cands, assigned: ({"a": 0, "b": 1}, {0: 200_000, 1: lengths["b"]})
    calls = _call(tmp_path, rows, lengths, genome_groups=grouper, min_query_cov=0.4,
                  len_ratio=(("chrC", 0.9, 3.0), ("chrM", 0.5, 3.0)))
    assert calls.chrC_contig == "a" and "b" in calls.hits
    assert repick_by_read_depth(calls, {"a": 5.0, "b": 500.0}, lengths) == {"chrC": ("a", "b")}


def test_foreign_concatemer_is_not_cut(tmp_path):
    """A concatemer whose genome holds under half of the chrC sequence
    (the sample's own plastome is in fragments) is not cut."""
    L = int(2.2 * CHRC)
    rows = _tiled("cat", "chrC", L, 0, CHRC)
    lengths = {"cat": L}
    for i in range(12):
        name = f"frag{i}"
        lengths[name] = 60_000
        s = (i * 10_000) % (CHRC - 60_000)
        rows.append(_hsp(name, "chrC", 1, 60_000, s + 1, s + 60_000))
    own_bp = sum(v for k, v in lengths.items() if k != "cat")
    calls = _call(tmp_path, rows, lengths,
                  genome_groups=lambda o, cands, assigned: ({"cat": 0}, {0: L}))
    assert own_bp > L and calls.chrC_contig is None
    # Without the genome check the concatemer is cut
    assert _call(tmp_path, rows, lengths).chrC_contig == "cat"


def test_new_bp_matches_merge():
    import random
    from dnadis.detection.organelle import _new_bp
    from dnadis.utils.io_utils import merge_intervals

    rng = random.Random(3)
    for _ in range(200):
        def ivs(n):
            out = []
            for _ in range(n):
                s = rng.randrange(0, 1000)
                out.append((s, s + rng.randrange(1, 120)))
            return merge_intervals(out)[0]
        a, c = ivs(rng.randrange(0, 8)), ivs(rng.randrange(0, 8))
        expected = merge_intervals(a + c)[1] - merge_intervals(c)[1] if a else 0
        assert _new_bp(a, c) == expected


def test_apply_organelle_swaps():
    from dnadis.classification.classifier import apply_organelle_swaps
    from dnadis.models import ContigClassification, OrganelleHit

    def clf(name, cls, new):
        return ContigClassification(original_name=name, new_name=new, classification=cls,
                                    reversed=False, cobiont_taxid=None, cobiont_sci=None,
                                    assigned_ref_id="chrM", ref_gene_proportion=None, contig_len=1)
    clfs = [clf("old", "organelle_complete", "chrM"), clf("new", "organelle_fragment", "contig_3")]
    hits = {"new": OrganelleHit("chrM", 1.0, 0.999, 0.7, 0.97, "complete")}
    apply_organelle_swaps(clfs, {"chrM": ("old", "new")}, hits)
    assert (clfs[0].classification, clfs[0].new_name) == ("organelle_fragment", "")
    assert (clfs[1].classification, clfs[1].new_name) == ("organelle_complete", "chrM")
    assert clfs[1].classification_confidence == "medium"
    assert clfs[1].organelle_ref_cov == 0.97


def test_apply_organelle_swaps_carries_trimmed_unit():
    """A candidate with overlapping ends chosen by read depth is written as
    its one-copy unit."""
    from dnadis.classification.classifier import apply_organelle_swaps
    from dnadis.models import ContigClassification, OrganelleHit, OrganelleUnit

    def clf(name, cls, new, length):
        return ContigClassification(original_name=name, new_name=new, classification=cls,
                                    reversed=False, cobiont_taxid=None, cobiont_sci=None,
                                    assigned_ref_id="chrC", ref_gene_proportion=None,
                                    contig_len=length, organelle_ref_cov=0.99)
    clfs = [clf("old", "organelle_complete", "chrC", CHRC),
            clf("new", "organelle_fragment", "", CHRC + 10_000)]
    hits = {"old": OrganelleHit("chrC", 1.0, 0.999, 1.0, 0.99, "debris"),
            "new": OrganelleHit("chrC", 1.0, 0.999, (CHRC + 10_000) / CHRC, 1.0, "complete",
                                unit=OrganelleUnit(0, CHRC, False, 1.0, 1.0, 0.999))}
    apply_organelle_swaps(clfs, {"chrC": ("old", "new")}, hits)
    assert clfs[1].organelle_unit == (0, CHRC, False)
    assert clfs[1].organelle_len_ratio == pytest.approx(1.0)
    assert clfs[0].organelle_unit is None


def test_removed_tolerance_flag_warns():
    import subprocess
    import sys
    from pathlib import Path

    script = Path(__file__).resolve().parent.parent / "dnadis.py"
    res = subprocess.run([sys.executable, str(script), "--chrM-len-tolerance", "0.2"],
                         capture_output=True, text=True)
    assert "--chrM-len-tolerance is no longer used" in res.stderr
    assert "unrecognized arguments" not in res.stderr


# ---------------------------------------------------------------------------
# Writing organelles: RefSeq plastome layout, reference layout, SSC isomer
# ---------------------------------------------------------------------------

_CODON = {"A": "GCT", "R": "CGT", "N": "AAT", "D": "GAT", "C": "TGT", "Q": "CAA", "E": "GAA",
          "G": "GGT", "H": "CAT", "I": "ATT", "L": "CTT", "K": "AAA", "M": "ATG", "F": "TTT",
          "P": "CCT", "S": "TCT", "T": "ACT", "W": "TGG", "Y": "TAT", "V": "GTT"}


def _psbA_cds():
    """A psbA coding sequence: the bundled Arabidopsis D1 protein back-translated."""
    from dnadis.detection.organelle import PSBA_PROTEINS
    from dnadis.utils.sequence_utils import read_fasta_sequences

    prot = next(v for k, v in read_fasta_sequences(PSBA_PROTEINS).items() if "ARATH" in k)
    return "".join(_CODON[a] for a in prot) + "TAA"


def _plastome(rng, lsc=20_000, ir=4_000, ssc=3_000, psbA_at=300):
    """RefSeq-layout plastome of random sequence (LSC-IRb-SSC-IRa), with
    psbA on the minus strand *psbA_at* bp into the LSC; and its parts."""
    from dnadis.utils.sequence_utils import reverse_complement

    def rand(n):
        return "".join(rng.choice("ACGT") for _ in range(n))
    gene = reverse_complement(_psbA_cds())
    # Single-copy ends that cannot pair across the IR copies (A with A), so
    # that the IRs do not extend into them by chance
    parts = {"lsc": "A" + rand(psbA_at - 1) + gene + rand(lsc - psbA_at - len(gene) - 1) + "A",
             "ir": rand(ir), "ssc": "A" + rand(ssc - 2) + "A"}
    seq = parts["lsc"] + parts["ir"] + parts["ssc"] + reverse_complement(parts["ir"])
    return seq, parts


def _need(*exes):
    from dnadis.utils.io_utils import have_exe
    if not all(have_exe(e) for e in exes):
        pytest.skip("needs " + ", ".join(exes))


def test_organelle_layout_rotates_to_reference_start():
    from dnadis.detection.organelle import organelle_layout

    L, r = 100_000, 30_000
    # contig = ref[r:] + ref[:r], read on the plus strand
    rows = [_hsp("c", "chrC", 1, L - r, r + 1, L), _hsp("c", "chrC", L - r + 1, L, 1, r)]
    lay = organelle_layout(_hsps(rows), L, L, circle=True)
    assert (lay.reverse, lay.origin, lay.circle) == (False, L - r, True)
    # The same contig reverse-complemented: minus-strand HSPs
    rows = [_hsp("c", "chrC", r + 1, L, L, r + 1), _hsp("c", "chrC", 1, r, r, 1)]
    lay = organelle_layout(_hsps(rows), L, L, circle=True)
    assert (lay.reverse, lay.origin) == (True, L - r)
    # A linear contig is only oriented
    lay = organelle_layout(_hsps(rows), L, L, circle=False)
    assert (lay.reverse, lay.origin, lay.circle) == (True, 0, False)


def test_organelle_layout_extrapolates_over_unaligned_reference_start():
    from dnadis.detection.organelle import organelle_layout

    L, r = 100_000, 30_000
    # The first 500 bp of the reference do not align (divergent)
    rows = [_hsp("c", "chrC", 1, L - r, r + 1, L), _hsp("c", "chrC", L - r + 501, L, 501, r)]
    assert organelle_layout(_hsps(rows), L, L, circle=True).origin == L - r


def test_organelle_layout_of_a_unit_is_in_unit_coordinates():
    from dnadis.detection.organelle import organelle_layout
    from dnadis.models import OrganelleUnit

    L = 100_000
    # Two copies, the unit is the second one, shifted by 10 kb
    rows = [_hsp("c", "chrC", 1, L, 1, L), _hsp("c", "chrC", L + 1, 2 * L, 1, L)]
    unit = OrganelleUnit(L - 10_000, 2 * L - 10_000, False, 1.0, 1.0, 1.0)
    assert organelle_layout(_hsps(rows), 2 * L, L, circle=True, unit=unit).origin == 10_000


def test_strand_vote_ignores_repeat_cross_matches():
    """A contig collinear on the plus strand over 60 kb and holding a repeat
    whose copies match the reference's minus strand many times."""
    from dnadis.detection.organelle import organelle_layout

    rows = [_hsp("c", "chrM", 1, 60_000, 1, 60_000)]
    rows += [_hsp("c", "chrM", 20_001 + i * 10_000, 30_000 + i * 10_000,
                  200_000 + j * 10_000, 190_001 + j * 10_000)
             for i in range(4) for j in range(3)]
    assert organelle_layout(_hsps(rows), 60_000, CHRM, circle=False).reverse is False


def test_inverted_repeat_pair_and_plastome_regions():
    import random
    from dnadis.detection.organelle import inverted_repeat_pair, plastome_regions

    seq, p = _plastome(random.Random(3))
    assert inverted_repeat_pair(seq) == (20_000, 24_000, 27_000, 31_000)
    assert plastome_regions(seq) == ((0, 20_000), (24_000, 27_000), 4_000)
    assert inverted_repeat_pair(p["lsc"]) is None and plastome_regions(p["lsc"]) is None
    # Starting inside the SSC: the SSC runs across the sequence end
    rot = seq[25_000:] + seq[:25_000]
    assert plastome_regions(rot) == ((6_000, 26_000), (30_000, 33_000), 4_000)
    # Starting inside an IR copy
    rot = seq[22_000:] + seq[:22_000]
    assert plastome_regions(rot) == ((9_000, 29_000), (2_000, 5_000), 4_000)


def test_organelle_sequence_applies_unit_strand_and_rotation():
    from dnadis.detection.organelle import organelle_sequence
    from dnadis.models import OrganelleLayout
    from dnadis.utils.sequence_utils import reverse_complement as rc

    seq = "TTACGTACGGA"
    assert organelle_sequence(seq, None, OrganelleLayout(False, 2, circle=True)) == seq[2:] + seq[:2]
    assert organelle_sequence(seq, (2, 8, True), None) == rc(seq[2:8])
    w = rc(seq[2:8])
    assert organelle_sequence(seq, (2, 8, True), OrganelleLayout(True, 1, circle=True)) == w[1:] + w[:1]


@pytest.mark.parametrize("flip,shift", [(False, 0), (True, 13_000), (False, 25_000), (True, 30_500)])
def test_refseq_plastome_layout(tmp_path, flip, shift):
    """Any rotation and strand of a RefSeq-layout plastome, in either isomer,
    is put back to its start; the SSC is left as assembled."""
    import random
    from dnadis.detection.organelle import find_psbA, organelle_sequence, refseq_plastome_layout
    from dnadis.utils.sequence_utils import reverse_complement as rc

    _need("miniprot")
    ref, p = _plastome(random.Random(5))
    other = p["lsc"] + p["ir"] + rc(p["ssc"]) + rc(p["ir"])
    for isomer in (ref, other):
        contig = isomer[shift:] + isomer[:shift]
        contig = rc(contig) if flip else contig
        psbA = find_psbA({"c": contig}, tmp_path).get("c")
        layout, note = refseq_plastome_layout(contig, psbA)
        assert note == "" and layout.basis == "refseq"
        assert organelle_sequence(contig, None, layout) == isomer


def test_refseq_layout_needs_psbA_and_irs():
    import random
    from dnadis.detection.organelle import refseq_plastome_layout

    seq, p = _plastome(random.Random(5))
    assert refseq_plastome_layout(seq, None) == (None, "psbA not found")
    assert refseq_plastome_layout(p["lsc"], (300, 1362, True)) == (None, "no inverted repeat pair")
    assert refseq_plastome_layout(seq, (21_000, 22_062, True)) == (
        None, "psbA is outside the large single-copy region")


def test_normalize_plastome_reference(tmp_path):
    import random
    from dnadis.detection.organelle import normalize_plastome
    from dnadis.utils.sequence_utils import reverse_complement as rc

    _need("miniprot")
    ref, _ = _plastome(random.Random(9))
    assert normalize_plastome(ref, tmp_path / "a") == (ref, "already in the RefSeq layout")
    seq, done = normalize_plastome(rc(ref[27_000:] + ref[:27_000]), tmp_path / "b")
    assert seq == ref and "reverse strand" in done


def _detect(tmp_path, ref, contig, name="ptg000001c", **kw):
    from dnadis.detection.organelle import OrganelleThresholds, detect_organelles

    tmp_path.mkdir(parents=True, exist_ok=True)
    (tmp_path / "chrC.fa").write_text(f">chrC\n{ref}\n")
    (tmp_path / "q.fa").write_text(f">{name}\n{contig}\n")
    calls = detect_organelles(
        tmp_path / "q.fa", {name: len(contig)}, tmp_path / "chrC.fa", None,
        tmp_path / "w", 1, circular_contigs={name}, thresholds=OrganelleThresholds(**kw))
    return calls.hits[name]


def test_detect_organelles_refseq_layout_keeps_the_assembled_isomer(tmp_path):
    """Real megablast + miniprot: a contig in the other isomer, reverse
    complemented and rotated, is written from the RefSeq start with its SSC
    as assembled, and reported as the opposite isomer."""
    import random
    from dnadis.detection.organelle import organelle_sequence
    from dnadis.utils.sequence_utils import reverse_complement as rc

    _need("blastn", "makeblastdb", "miniprot")
    ref, p = _plastome(random.Random(7))
    other = p["lsc"] + p["ir"] + rc(p["ssc"]) + rc(p["ir"])
    contig = rc(other[13_000:] + other[:13_000])
    hit = _detect(tmp_path, ref, contig)
    assert (hit.layout.basis, hit.layout.ssc_status) == ("refseq", "opposite_to_reference")
    assert organelle_sequence(contig, None, hit.layout) == other


def test_detect_organelles_reference_and_assembled_layouts(tmp_path):
    """The reference layout follows a reference that starts at an IR
    boundary; the assembled layout writes the contig as it is."""
    import random
    from dnadis.detection.organelle import organelle_sequence
    from dnadis.utils.sequence_utils import reverse_complement as rc

    _need("blastn", "makeblastdb", "miniprot")
    seq, _ = _plastome(random.Random(11))
    ref = seq[27_000:] + seq[:27_000]
    contig = rc(seq[9_000:] + seq[:9_000])
    hit = _detect(tmp_path / "r", ref, contig, layout="reference")
    assert (hit.layout.basis, hit.layout.ssc_status) == ("reference", "as_reference")
    assert organelle_sequence(contig, None, hit.layout) == ref
    hit = _detect(tmp_path / "a", ref, contig, layout="assembled")
    assert hit.layout.basis == "assembled"
    assert organelle_sequence(contig, None, hit.layout) == contig
    # The whole contig reads on the reference's minus strand; the isomer
    # is the reference's
    assert hit.layout.ssc_status == "as_reference"
    hit = _detect(tmp_path / "s", ref, contig)
    assert organelle_sequence(contig, None, hit.layout) == seq
