"""Satellite arrays for the GC check of confidence (detection/satellites.py)."""
import json
import os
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


def test_chunked_scan_matches_one_chunk(monkeypatch):
    """Windows hashed in chunks give the same spans as in one, with arrays
    across chunk edges and a short last window."""
    rng = random.Random(8)
    unit = _random_seq(171, rng)
    seq = (_random_seq(25_000, rng) + _array(unit, 200, 0.03, rng)[:31_000]
           + _random_seq(20_000, rng) + _array(unit, 60, 0.03, rng)[:9_500]).encode()
    whole = satellite_spans_in_sequence(seq)
    # Windows only half array (20-30, 50-60, 70-80 kb) stay in
    assert whole == [(30_000, 50_000), (80_000, len(seq))]
    for chunk in (1, 2, 3):
        monkeypatch.setattr(satellites, "_CHUNK_WINDOWS", chunk)
        assert satellite_spans_in_sequence(seq) == whole


def test_threaded_scan_matches_serial(tmp_path):
    rng = random.Random(9)
    unit = _random_seq(180, rng)
    seqs = {f"c{i}": _random_seq(10_000 * i, rng) + _array(unit, 120, 0.03, rng)[:20_000]
            for i in range(1, 6)}
    fa = tmp_path / "asm.fa"
    fa.write_text("".join(f">{n}\n{s}\n" for n, s in seqs.items()))
    serial = satellite_spans(fa, set(seqs))
    assert satellite_spans(fa, set(seqs), threads=3) == serial
    assert serial == {f"c{i}": [(10_000 * i, 10_000 * i + 20_000)] for i in range(1, 6)}


def test_damaged_cache_bed_is_recomputed(tmp_path):
    rng = random.Random(12)
    unit = _random_seq(180, rng)
    fa = tmp_path / "asm.fa"
    fa.write_text(">c1\n" + _random_seq(20_000, rng) + _array(unit, 112, 0.03, rng)[:20_000] + "\n")
    bed = tmp_path / "asm.satellites.bed"
    first = satellite_spans(fa, {"c1"}, bed)
    bed.write_text("c1\t20000\n")  # truncated line
    assert satellite_spans(fa, {"c1"}, bed) == first
    assert bed.read_text() == "c1\t20000\t40000\n"


def test_cache_record_is_removed_before_the_bed_is_replaced(tmp_path, monkeypatch):
    """A failure between replacing the BED and its record leaves no record, so
    the BED is never read with another scan's record."""
    rng = random.Random(13)
    fa = tmp_path / "asm.fa"
    fa.write_text(">c1\n" + _random_seq(20_000, rng) + "\n>c2\n" + _random_seq(20_000, rng) + "\n")
    bed = tmp_path / "asm.satellites.bed"
    meta = tmp_path / "asm.satellites.bed.json"
    satellite_spans(fa, {"c1", "c2"}, bed)
    assert meta.exists()
    real_replace = type(bed).replace

    def _replace(self, target):
        if str(target) == str(meta):
            raise OSError("killed")
        return real_replace(self, target)

    monkeypatch.setattr(type(bed), "replace", _replace)
    st = fa.stat()  # a changed FASTA (mtime set: touch() can land in the same second)
    os.utime(fa, (st.st_atime, st.st_mtime + 10))
    satellite_spans(fa, {"c1"}, bed)
    assert not meta.exists()


def test_satellite_only_chromosome_over_cap(tmp_path, monkeypatch):
    """A chromosome more than half satellite, without rDNA, keeps whole GC: in
    the baseline with satellites kept, not in the one without."""
    from dnadis.cli import _gc_without_rdna_arrays

    _no_sd_floor(monkeypatch)
    rng = random.Random(14)
    unit = _random_seq(180, rng)
    seqs = {
        "c1": _random_seq(20_000, rng) + _array(unit, 200, 0.02, rng)[:30_000],  # 60% array
        "c2": _random_seq(30_000, rng) + _array(unit, 60, 0.02, rng)[:10_000],
        "c3": "AT" * 2_000 + _random_seq(36_000, rng),
    }
    fa = tmp_path / "asm.fa"
    fa.write_text("".join(f">{n}\n{s}\n" for n, s in seqs.items()))
    lengths = {n: len(s) for n, s in seqs.items()}
    qry_gc = {n: _gc(s) for n, s in seqs.items()}
    res = _gc_without_rdna_arrays(
        fa, qry_gc, lengths, {}, set(lengths), set(lengths), max_gap=25_000,
        fallback_mean=None, fallback_std=None, satellite_cache=tmp_path / "asm.satellites.bed")
    assert "c1" not in res.gc_ex
    assert res.sat_masked == {"c2", "c3"}
    assert res.mean == pytest.approx((_gc(seqs["c2"][:30_000]) + qry_gc["c3"]) / 2, abs=1e-6)
    assert res.whole_mean == pytest.approx(sum(qry_gc.values()) / 3)

    # One chromosome left without satellites: the baseline with them for all
    two = {n: seqs[n] for n in ("c1", "c2")}
    res = _gc_without_rdna_arrays(
        fa, qry_gc, lengths, {}, set(two), set(two), max_gap=25_000,
        fallback_mean=None, fallback_std=None, satellite_cache=tmp_path / "asm2.satellites.bed")
    assert res.sat_masked == {"c2"}
    assert (res.mean, res.std) == (res.whole_mean, res.whole_std)
    assert res.whole_mean == pytest.approx((qry_gc["c1"] + qry_gc["c2"]) / 2)


def test_masked_gc_baseline_problem():
    from dnadis.cli import _masked_gc_baseline_problem

    whole = {"a": 0.44, "b": 0.45, "c": 0.46}
    assert not _masked_gc_baseline_problem({"a": 0.44, "b": 0.45}, 0.007, whole, 0.01, "x")
    assert _masked_gc_baseline_problem({"a": 0.44}, 0.0, whole, 0.01, "x")  # n < 2
    assert _masked_gc_baseline_problem({}, 0.0, {"a": 0.44}, 0.0, "x")  # nothing to judge by
    # SD under the floor, the baseline with satellites above it
    assert _masked_gc_baseline_problem({"a": 0.4500, "b": 0.4505}, 0.0004, whole, 0.01, "x")
    # Both under the floor: neither is judged by, keep the masked one
    assert not _masked_gc_baseline_problem({"a": 0.4500, "b": 0.4505}, 0.0004, whole, 0.0005, "x")


def test_no_chromosomes_falls_back_to_both_reference_baselines(tmp_path):
    from dnadis.cli import _gc_without_rdna_arrays

    fa = tmp_path / "asm.fa"
    fa.write_text(">u1\n" + _random_seq(20_000, random.Random(15)) + "\n")
    res = _gc_without_rdna_arrays(
        fa, {"u1": 0.5}, {"u1": 20_000}, {}, {"u1"}, set(), max_gap=25_000,
        fallback_mean=0.46, fallback_std=0.002, satellite_cache=tmp_path / "asm.satellites.bed",
        fallback_whole_mean=0.45, fallback_whole_std=0.005)
    assert (res.mean, res.std, res.whole_mean, res.whole_std) == (0.46, 0.002, 0.45, 0.005)


def test_cache_write_failure_is_not_fatal(tmp_path):
    rng = random.Random(10)
    fa = tmp_path / "asm.fa"
    fa.write_text(">c1\n" + _random_seq(30_000, rng) + "\n")
    bed = tmp_path / "missing_dir" / "asm.satellites.bed"
    assert satellite_spans(fa, {"c1"}, bed) == {}
    assert not bed.parent.exists()


def _two_kinds_fasta(tmp_path):
    rng = random.Random(7)
    gc_rich = "GGGCCCGCGA" * 2_000  # 20 kb, 0.9 GC: an rDNA stand-in
    sat = _array("AATTTTAAAATATTTATAAAATTTA" + _random_seq(155, rng), 112, 0.02, rng)[:20_000]
    seqs = {
        "c1": _random_seq(40_000, rng) + gc_rich + sat + _random_seq(20_000, rng),
        "c2": _random_seq(20_000, rng) + sat + _random_seq(20_000, rng) + gc_rich,  # 40 of 80 kb
        "c3": gc_rich + sat + _random_seq(30_000, rng),  # 40 of 70 kb, rDNA alone 20
        "c4": sat + sat + gc_rich + _random_seq(10_000, rng),  # 60 of 70 kb, rDNA alone 20
    }
    fa = tmp_path / "asm.fa"
    fa.write_text("".join(f">{n}\n{s}\n" for n, s in seqs.items()))
    hits = {"c1": [(40_001, 60_000)], "c2": [(60_001, 80_000)], "c3": [(1, 20_000)],
            "c4": [(40_001, 60_000)]}
    return fa, seqs, hits


def _gc(s):
    return sum(b in "GC" for b in s) / len(s)


def _no_sd_floor(monkeypatch):
    """Random test sequences all have GC ~0.5, an SD under MIN_GC_STD."""
    from dnadis.classification import classifier
    monkeypatch.setattr(classifier, "MIN_GC_STD", 0.0)


def test_gc_mask_unions_rdna_and_satellites(tmp_path, monkeypatch):
    """_gc_without_rdna_arrays() leaves both kinds of array out; a contig
    over the cap together keeps its rDNA mask alone, and is compared with the
    baseline that keeps satellites."""
    from dnadis.cli import _gc_without_rdna_arrays

    _no_sd_floor(monkeypatch)
    fa, seqs, hits = _two_kinds_fasta(tmp_path)
    c1, c2, c3, c4 = (seqs[n] for n in ("c1", "c2", "c3", "c4"))
    lengths = {n: len(s) for n, s in seqs.items()}
    qry_gc = {n: _gc(s) for n, s in seqs.items()}

    res = _gc_without_rdna_arrays(
        fa, qry_gc, lengths, hits, set(lengths), {"c1", "c2", "c3"},
        max_gap=25_000, fallback_mean=None, fallback_std=None,
        satellite_cache=tmp_path / "asm.satellites.bed")
    assert res.gc_ex["c1"] == pytest.approx(_gc(c1[:40_000] + c1[80_000:]), abs=1e-6)
    assert res.gc_ex["c2"] == pytest.approx(_gc(c2[:20_000] + c2[40_000:60_000]), abs=1e-6)
    # Over the cap together: rDNA alone left out (20 of 70 kb)
    assert res.gc_ex["c3"] == pytest.approx(_gc(c3[20_000:]), abs=1e-6)
    # c4: rDNA alone is 20 of 70 kb too, so it keeps its rDNA mask
    assert res.gc_ex["c4"] == pytest.approx(_gc(c4[:40_000] + c4[60_000:]), abs=1e-6)
    assert res.sat_masked == {"c1", "c2"}
    # c3, over the cap, keeps its satellites: not in the masked baseline
    masked = [res.gc_ex["c1"], res.gc_ex["c2"]]
    assert res.mean == pytest.approx(sum(masked) / 2)
    # Baseline with satellites kept: rDNA-only GC of each chromosome
    kept = [_gc(c1[:40_000] + c1[60_000:]), _gc(c2[:60_000]), _gc(c3[20_000:])]
    assert res.whole_mean == pytest.approx(sum(kept) / 3)

    off = _gc_without_rdna_arrays(
        fa, qry_gc, lengths, hits, set(lengths), {"c1", "c2", "c3"},
        max_gap=25_000, fallback_mean=None, fallback_std=None)
    assert off.sat_masked is None
    assert off.gc_ex["c1"] == pytest.approx(_gc(c1[:40_000] + c1[60_000:]), abs=1e-6)
    assert (off.whole_mean, off.whole_std) == (off.mean, off.std)


def test_reference_gc_without_satellites(tmp_path, monkeypatch):
    from dnadis.cli import _ref_gc_without_satellites

    rng = random.Random(11)
    unit = _random_seq(180, rng)
    seqs = {
        "chr1": _random_seq(30_000, rng) + _array(unit, 120, 0.02, rng)[:20_000],
        "chr2": _random_seq(40_000, rng),
        "chr3": _random_seq(10_000, rng) + _array(unit, 170, 0.02, rng)[:30_000],  # 75%
    }
    ref = tmp_path / "ref.fa"
    ref.write_text("".join(f">{n}\n{s}\n" for n, s in seqs.items()))
    whole = {n: _gc(s) for n, s in seqs.items()}
    prefix = tmp_path / "reference"
    out = _ref_gc_without_satellites(ref, whole, prefix)
    assert out["chr1"] == pytest.approx(_gc(seqs["chr1"][:30_000]), abs=1e-6)
    assert out["chr2"] == whole["chr2"]
    assert "chr3" not in out  # over half arrays: left out of this baseline
    gc_json = tmp_path / "reference.ref_gc_ex_satellites.json"
    assert gc_json.exists()

    def _fail(*a, **k):
        raise AssertionError("cache not used")

    with monkeypatch.context() as m:
        m.setattr(satellites, "satellite_spans", _fail)
        assert _ref_gc_without_satellites(ref, whole, prefix) == pytest.approx(out)

    # A damaged cache is recomputed, not fatal
    gc_json.write_text('{"record": {}, "gc": {"chr1": null}')
    assert _ref_gc_without_satellites(ref, whole, prefix) == pytest.approx(out)
    cached = json.loads(gc_json.read_text())
    cached["gc"]["chr1"] = None
    gc_json.write_text(json.dumps(cached))
    assert _ref_gc_without_satellites(ref, whole, prefix) == pytest.approx(out)


def test_reference_gc_baselines(tmp_path, monkeypatch):
    """prepare_reference()'s baselines: satellites left out for confidence,
    kept for the second pair; with every chromosome over the cap, both keep
    them."""
    from dnadis.cli import _ref_gc_baselines
    from dnadis.utils.sequence_utils import calculate_gc_stats

    _no_sd_floor(monkeypatch)
    rng = random.Random(16)
    unit = "AATTTTAAAATATTTATAAAATTTA" + _random_seq(155, rng)  # AT-rich
    seqs = {
        "chr1": _random_seq(30_000, rng) + _array(unit, 120, 0.02, rng)[:20_000],
        "chr2": _random_seq(40_000, rng),
        "chr3": _random_seq(10_000, rng) + _array(unit, 170, 0.02, rng)[:30_000],  # 75%
    }
    ref = tmp_path / "ref.fa"
    ref.write_text("".join(f">{n}\n{s}\n" for n, s in seqs.items()))
    whole = {n: _gc(s) for n, s in seqs.items()}
    lengths = {n: len(s) for n, s in seqs.items()}

    mean, std, mean_w, std_w = _ref_gc_baselines(ref, whole, tmp_path / "r", lengths, True)
    assert (mean_w, std_w) == pytest.approx(calculate_gc_stats(whole))
    masked = {"chr1": _gc(seqs["chr1"][:30_000]), "chr2": whole["chr2"]}  # chr3 over the cap
    assert (mean, std) == pytest.approx(calculate_gc_stats(masked), abs=1e-6)

    mean, std, mean_w, std_w = _ref_gc_baselines(ref, whole, tmp_path / "r", lengths, False)
    assert (mean, std) == pytest.approx(calculate_gc_stats(whole))
    assert (mean_w, std_w) == (None, None)
    only_capped = {"chr3": whole["chr3"]}
    mean, std, mean_w, std_w = _ref_gc_baselines(ref, only_capped, tmp_path / "c", lengths, True)
    assert (mean, std) == (mean_w, std_w) == calculate_gc_stats(only_capped)
    assert _ref_gc_baselines(ref, {}, tmp_path / "e", lengths, True) == (None, None, None, None)
