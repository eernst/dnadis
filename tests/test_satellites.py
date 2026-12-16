"""Satellite arrays for the GC check of confidence (detection/satellites.py)."""
import random

import pytest

from dnadis.detection import satellites
from dnadis.detection.satellites import (
    combine_gc_mask_spans,
    satellite_spans,
    satellite_spans_in_sequence,
)


def _random_seq(n, rng):
    return "".join(rng.choice("ACGT") for _ in range(n))


def _mutate(seq, rate, rng):
    return "".join(rng.choice("ACGT") if rng.random() < rate else b for b in seq)


def _array(unit, copies, rate, rng):
    return "".join(_mutate(unit, rate, rng) for _ in range(copies))


def test_random_sequence_has_no_satellites():
    rng = random.Random(1)
    assert satellite_spans_in_sequence(_random_seq(100_000, rng).encode()) == []


def test_diverged_tandem_array_is_found():
    """A 180 bp unit array with 5% divergence between copies, window-aligned
    in random sequence, is found as one span."""
    rng = random.Random(2)
    unit = _random_seq(180, rng)
    seq = _random_seq(40_000, rng) + _array(unit, 334, 0.05, rng)[:60_000] + _random_seq(40_000, rng)
    assert satellite_spans_in_sequence(seq.encode()) == [(40_000, 100_000)]


def test_ltr_pair_is_not_a_satellite():
    """Two identical 1.5 kb copies in a window (an LTR pair) leave most of its
    k-mers distinct."""
    rng = random.Random(3)
    ltr = _random_seq(1_500, rng)
    window = ltr + _random_seq(7_000, rng) + ltr
    assert satellite_spans_in_sequence(window.encode()) == []


def test_gap_windows_are_not_masked():
    rng = random.Random(4)
    seq = _random_seq(10_000, rng) + "N" * 20_000 + _random_seq(10_000, rng)
    assert satellite_spans_in_sequence(seq.encode()) == []


def test_short_last_window_is_judged():
    rng = random.Random(5)
    unit = _random_seq(156, rng)
    seq = _random_seq(20_000, rng) + _array(unit, 50, 0.02, rng)  # 7.8 kb array at the end
    assert satellite_spans_in_sequence(seq.encode()) == [(20_000, len(seq))]


def test_combine_caps_masked_fraction():
    lengths = {"a": 100, "b": 100}
    rdna = {"a": [(0, 20)], "b": [(0, 30)]}
    sat = {"a": [(10, 40)], "b": [(40, 70)]}
    spans = combine_gc_mask_spans(rdna, sat, lengths=lengths, max_masked_frac=0.5)
    # a: 40 bp merged (kept); b: 60 bp > half (whole-contig GC)
    assert spans == {"a": [(0, 40)]}


def test_satellite_spans_cache(tmp_path, monkeypatch):
    rng = random.Random(6)
    unit = _random_seq(180, rng)
    seq = _random_seq(20_000, rng) + _array(unit, 112, 0.03, rng)[:20_000] + _random_seq(20_000, rng)
    fa = tmp_path / "asm.fa"
    fa.write_text(">c1\n" + seq + "\n>c2\n" + _random_seq(30_000, rng) + "\n")
    bed = tmp_path / "asm.satellites.bed"

    first = satellite_spans(fa, {"c1", "c2"}, bed)
    assert first == {"c1": [(20_000, 40_000)]}
    assert bed.exists() and (tmp_path / "asm.satellites.bed.json").exists()

    def _fail(*a, **k):
        raise AssertionError("cache not used")

    monkeypatch.setattr(satellites, "satellite_spans_in_sequence", _fail)
    assert satellite_spans(fa, {"c1"}, bed) == first  # subset of the scanned set
    with pytest.raises(AssertionError):  # other parameters: recomputed
        satellite_spans(fa, {"c1"}, bed, max_distinct_frac=0.4)


def test_gc_mask_unions_rdna_and_satellites(tmp_path):
    """_gc_without_rdna_arrays() leaves both kinds of array out, and caps the
    masked share on their union."""
    from dnadis.cli import _gc_without_rdna_arrays

    rng = random.Random(7)
    gc_rich = "GGGCCCGCGA" * 2_000  # 20 kb, 0.9 GC: an rDNA stand-in
    sat = _array("AATTTTAAAATATTTATAAAATTTA" + _random_seq(155, rng), 112, 0.02, rng)[:20_000]
    c1 = _random_seq(40_000, rng) + gc_rich + sat + _random_seq(20_000, rng)
    c2 = _random_seq(20_000, rng) + sat + _random_seq(20_000, rng) + gc_rich  # union 40 of 80 kb
    c3 = gc_rich + sat + _random_seq(30_000, rng)  # union 40 of 70 kb: whole-contig GC
    fa = tmp_path / "asm.fa"
    fa.write_text("".join(f">{n}\n{s}\n" for n, s in (("c1", c1), ("c2", c2), ("c3", c3))))
    lengths = {"c1": len(c1), "c2": len(c2), "c3": len(c3)}
    hits = {"c1": [(40_001, 60_000)], "c2": [(60_001, 80_000)], "c3": [(1, 20_000)]}

    def gc(s):
        return sum(b in "GC" for b in s) / len(s)

    gc_ex, _, _ = _gc_without_rdna_arrays(
        fa, {n: 0.5 for n in lengths}, lengths, hits, set(lengths), set(lengths),
        max_gap=25_000, fallback_mean=None, fallback_std=None,
        satellite_cache=tmp_path / "asm.satellites.bed")
    assert gc_ex["c1"] == pytest.approx(gc(c1[:40_000] + c1[80_000:]), abs=1e-6)
    assert gc_ex["c2"] == pytest.approx(gc(c2[:20_000] + c2[40_000:60_000]), abs=1e-6)
    assert "c3" not in gc_ex

    gc_rdna_only, _, _ = _gc_without_rdna_arrays(
        fa, {n: 0.5 for n in lengths}, lengths, hits, set(lengths), set(lengths),
        max_gap=25_000, fallback_mean=None, fallback_std=None)
    assert gc_rdna_only["c1"] == pytest.approx(gc(c1[:40_000] + c1[60_000:]), abs=1e-6)
    assert "c3" in gc_rdna_only  # 20 of 70 kb rDNA alone
