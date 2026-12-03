"""Tests for the synthetic rearrangement helper library plus an
end-to-end integration test that runs the dnadis pipeline against
permuted Arabidopsis genomes and reports detection sensitivity.

The unit tests use small in-memory genomes and verify each operation
mechanically.  The integration test (gated on ``DNADIS_TAIR10_FASTA``)
generates N permuted assemblies, runs dnadis on each, parses the
rearrangements.tsv, matches detected calls against ground truth, and
prints a sensitivity report.  Per the testing policy this last test
never hard-fails on a sensitivity miss — it logs and warns.
"""
from __future__ import annotations

import csv
import os
import random
import subprocess
import sys
import time
import warnings
from pathlib import Path
from typing import List, Tuple

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from tests.synthetic_rearrangements import (  # noqa: E402
    Rearrangement,
    apply_fission,
    apply_fusion,
    apply_inversion,
    apply_reciprocal_translocation,
    apply_whole_arm_translocation,
    generate_random_assembly,
    load_genome,
    revcomp,
    telomere_array,
    write_genome,
)


# ---------------------------------------------------------------------------
# Unit tests — operations on tiny synthetic genomes
# ---------------------------------------------------------------------------
def _toy_genome():
    return {
        "chr1": "AAAA" "CCCC" "GGGG" "TTTT",   # 16 bp
        "chr2": "ACGT" "ACGT" "ACGT" "ACGT",   # 16 bp
        "chr3": "AAAA" "TTTT" "AAAA" "TTTT",   # 16 bp
    }


def test_revcomp_basic():
    assert revcomp("ACGT") == "ACGT"
    assert revcomp("AAACCC") == "GGGTTT"
    # Case is preserved per-base but the sequence is reversed.
    assert revcomp("NnNn") == "nNnN"


def test_load_write_genome_roundtrip(tmp_path):
    g = _toy_genome()
    path = tmp_path / "toy.fa"
    write_genome(g, path)
    loaded = load_genome(path)
    assert loaded == g


def test_apply_inversion_reverses_region():
    g = _toy_genome()
    r = apply_inversion(g, "chr1", 4, 12)  # invert "CCCCGGGG"
    assert g["chr1"] == "AAAA" + revcomp("CCCCGGGG") + "TTTT"
    assert g["chr1"] == "AAAA" + "CCCCGGGG" + "TTTT"  # palindromic test region
    assert r.rearrangement_type == "inversion"
    assert r.primary_ref == "chr1"
    assert r.partner_ref is None
    assert r.ref_breakpoint == 4
    assert r.span_bp == 8


def test_apply_inversion_non_palindromic():
    g = {"chr1": "A" * 4 + "ACGT" + "T" * 4}
    apply_inversion(g, "chr1", 4, 8)
    assert g["chr1"][4:8] == revcomp("ACGT") == "ACGT"  # palindrome of ACGT
    # Use a clearly non-palindromic stretch
    g = {"chr1": "A" * 4 + "AAAC" + "T" * 4}
    apply_inversion(g, "chr1", 4, 8)
    assert g["chr1"][4:8] == revcomp("AAAC") == "GTTT"


def test_apply_inversion_out_of_range_raises():
    g = _toy_genome()
    with pytest.raises(ValueError):
        apply_inversion(g, "chr1", -1, 5)
    with pytest.raises(ValueError):
        apply_inversion(g, "chr1", 5, 100)
    with pytest.raises(ValueError):
        apply_inversion(g, "chr1", 5, 5)


def test_apply_reciprocal_translocation_swaps_arms():
    g = {
        "chr1": "A" * 10 + "X" * 10,   # 20 bp
        "chr2": "B" * 10 + "Y" * 10,   # 20 bp
    }
    rs = apply_reciprocal_translocation(g, "chr1", 10, "chr2", 10)
    # chr1 = left arm of chr1 + right arm of chr2 (the swap)
    assert g["chr1"] == "A" * 10 + "Y" * 10
    assert g["chr2"] == "B" * 10 + "X" * 10
    assert len(rs) == 1
    r = rs[0]
    assert r.rearrangement_type == "reciprocal_translocation"
    assert {r.primary_ref, r.partner_ref} == {"chr1", "chr2"}
    assert r.ref_breakpoint == 10
    assert r.partner_breakpoint == 10


def test_apply_whole_arm_translocation_moves_arm():
    g = {"chr1": "A" * 5 + "X" * 5, "chr2": "B" * 5}  # chr1=10, chr2=5
    r = apply_whole_arm_translocation(g, "chr1", 5, "chr2")
    assert g["chr1"] == "A" * 5
    assert g["chr2"] == "B" * 5 + "X" * 5  # acceptor gains donor's arm
    assert r.rearrangement_type == "whole_arm_translocation"
    assert r.primary_ref == "chr1"
    assert r.partner_ref == "chr2"
    assert r.ref_breakpoint == 5
    assert r.partner_breakpoint == 5  # length of chr2 BEFORE append
    assert r.span_bp == 5


def test_apply_fusion_concatenates_and_drops_originals():
    g = {"chr1": "A" * 5, "chr2": "B" * 5, "chr3": "C" * 5}
    r = apply_fusion(g, "chr1", "chr2")
    assert "chr1" not in g
    assert "chr2" not in g
    fused = "fus_chr1_chr2"
    assert g[fused] == "A" * 5 + "B" * 5
    assert g["chr3"] == "C" * 5
    assert r.rearrangement_type == "fusion"
    assert r.primary_ref == "chr1"
    assert r.partner_ref == "chr2"
    assert r.ref_breakpoint == 5  # junction within fused contig
    assert fused in r.query_contigs


def test_apply_fusion_preserves_chromosome_order():
    g = {"chr1": "A", "chr2": "B", "chr3": "C", "chr4": "D"}
    apply_fusion(g, "chr2", "chr3")
    # chr1 first, then the fused product where chr2 was, then chr4
    assert list(g.keys()) == ["chr1", "fus_chr2_chr3", "chr4"]


def test_apply_fission_splits_chromosome_with_telomeres():
    g = {"chr1": "AAAAACCCCC", "chr2": "BBBBB"}
    r = apply_fission(g, "chr1", 5, telomere_bp=21)
    left, right = telomere_array(False, 21), telomere_array(True, 21)
    assert left.startswith("CCCTAAA") and right.startswith("TTTAGGG")
    assert "chr1" not in g
    assert g["fis_chr1_a"] == left + "AAAAA" + right
    assert g["fis_chr1_b"] == left + "CCCCC" + right
    assert g["chr2"] == "BBBBB"
    assert r.rearrangement_type == "fission"
    assert r.ref_breakpoint == 5
    assert r.span_bp == 10
    assert r.query_contigs == ["fis_chr1_a", "fis_chr1_b"]


def test_apply_fission_keeps_existing_telomeres():
    """An original end that already ends in a telomere array is not capped
    again; the new ends always are."""
    seq = telomere_array(False, 700) + "A" * 50 + "C" * 50 + telomere_array(True, 700)
    g = {"chr1": seq}
    apply_fission(g, "chr1", 750, telomere_bp=700)
    assert g["fis_chr1_a"] == seq[:750] + telomere_array(True, 700)
    assert g["fis_chr1_b"] == telomere_array(False, 700) + seq[750:]


def test_apply_fission_pieces_are_called_complete():
    """Each piece reads as telomere-capped at both ends, pointing outward,
    to dnadis's telomere detection."""
    from dnadis.detection.telomere import detect_telomeres_single
    rng = random.Random(3)
    g = {"chr1": "".join(rng.choice("ACGT") for _ in range(40_000))}
    apply_fission(g, "chr1", 20_000)
    for name in ("fis_chr1_a", "fis_chr1_b"):
        t = detect_telomeres_single(g[name])
        assert t.has_5p_telomere and t.has_3p_telomere
        assert t.telomere_5p_outward and t.telomere_3p_outward


def test_generate_random_assembly_writes_valid_fasta(tmp_path):
    # Build a tiny reference; bypass min_chrom_length / min_segment_length
    # by passing small values.
    ref = tmp_path / "ref.fa"
    write_genome({
        "chr1": "A" * 20_000,
        "chr2": "C" * 20_000,
        "chr3": "G" * 20_000,
        "chrM": "T" * 5_000,   # organelle, should be excluded
    }, ref)
    out = tmp_path / "asm.fa"
    truth = generate_random_assembly(
        ref, out,
        seed=42,
        n_rearrangements=3,
        min_chrom_length=10_000,
        min_segment_length=2_000,
    )
    # Reproducibility: same seed → same operation sequence
    out2 = tmp_path / "asm2.fa"
    truth2 = generate_random_assembly(
        ref, out2, seed=42, n_rearrangements=3,
        min_chrom_length=10_000, min_segment_length=2_000,
    )
    assert load_genome(out) == load_genome(out2)
    assert len(truth) == len(truth2)
    for a, b in zip(truth, truth2):
        assert a.rearrangement_type == b.rearrangement_type
        assert a.primary_ref == b.primary_ref
        assert a.ref_breakpoint == b.ref_breakpoint

    # Different seed → different output
    out3 = tmp_path / "asm3.fa"
    truth3 = generate_random_assembly(
        ref, out3, seed=123, n_rearrangements=3,
        min_chrom_length=10_000, min_segment_length=2_000,
    )
    # Either operation sequence or contig contents should differ.
    assert (load_genome(out) != load_genome(out3)
            or [(r.rearrangement_type, r.primary_ref) for r in truth]
               != [(r.rearrangement_type, r.primary_ref) for r in truth3])


def test_generate_random_assembly_skips_organelles(tmp_path):
    ref = tmp_path / "ref.fa"
    write_genome({
        "chr1": "A" * 20_000,
        "chr2": "C" * 20_000,
        "chrM": "T" * 30_000,  # long enough to pass min_chrom_length…
        "chrC": "G" * 30_000,  # …but flagged as organelle
    }, ref)
    out = tmp_path / "asm.fa"
    truth = generate_random_assembly(
        ref, out, seed=7, n_rearrangements=5,
        min_chrom_length=10_000, min_segment_length=2_000,
    )
    for r in truth:
        assert r.primary_ref not in ("chrM", "chrC")
        assert r.partner_ref not in ("chrM", "chrC")


# ---------------------------------------------------------------------------
# Integration test — synthetic assemblies → dnadis → validation
# ---------------------------------------------------------------------------
TAIR10_FASTA = (
    Path(os.environ["DNADIS_TAIR10_FASTA"])
    if os.environ.get("DNADIS_TAIR10_FASTA") else None
)
LYRATA_FASTA = (
    Path(os.environ["DNADIS_LYRATA_FASTA"])
    if os.environ.get("DNADIS_LYRATA_FASTA") else None
)
DNADIS_PY = Path(__file__).resolve().parents[1] / "dnadis.py"


def _parse_rearrangements_tsv(path: Path) -> List[dict]:
    if not path.exists():
        return []
    with path.open() as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        return list(reader)


def _norm_ref(name: str) -> str:
    """Mirror dnadis's normalize_ref_id: lowercase 'chr' prefix.  Used
    so capitalized reference IDs (e.g. TAIR10's Chr1) compare equal to
    the lowercase form (chr1) that dnadis writes to rearrangements.tsv.
    """
    from dnadis.utils.reference_utils import normalize_ref_id
    return normalize_ref_id(name) if name else ""


# dnadis emits multiple labels for the same inter-chromosomal event
# (a whole-arm translocation that moves an entire arm to the end of
# another chromosome can be described as a fusion, a whole_arm
# translocation, or both).  The test reports two parallel sensitivity
# metrics:
#   * STRICT — exact rearrangement_type match; tracks how often dnadis
#     applies the same label the ground truth uses.  Improvements to
#     the detector's labelling show up here.
#   * BROAD  — any inter-chromosomal label satisfies any inter-chromosomal
#     truth; tracks whether the underlying event was detected at all.
#     Inversion and fission stay strict in BROAD too — their signatures
#     are distinct and a label swap would indicate a real miss.
INTER_CHROM_TYPES = frozenset({
    "fusion", "translocation",
    "reciprocal_translocation", "whole_arm_translocation",
})


def _chrom_and_interval_ok(detected: dict, truth: Rearrangement,
                           bp_tolerance: int) -> bool:
    """Shared check used by both strict and broad matchers.

    Accepts a chromosome match by either route:

    1. Reference-ID intersection.  When the query genome shares the
       reference's namespace (e.g. TAIR10 query permuted from TAIR10),
       the truth's primary/partner ref names appear directly in the
       detection's assigned_ref_id / partner_ref_id.  In that case we
       additionally require the detected ref interval to overlap the
       truth's [ref_breakpoint, ref_breakpoint + span_bp] within
       tolerance (skipped for fusion).
    2. Query-contig name match.  When the query is permuted from a
       different organism (e.g. lyrata query, Col-0 reference), the
       ref namespaces do not line up; but the QUERY contig names that
       carry the rearranged material are still recorded by the
       generator in truth.query_contigs, and dnadis preserves the
       input contig name in `original_name`.  Matching on
       original_name ∈ truth.query_contigs sidesteps cross-species
       coordinate translation.  Interval checks are skipped on this
       path — the source-genome breakpoints aren't directly
       comparable to dnadis's reference-space ref_start/ref_end.
    """
    det_refs = {
        _norm_ref(detected.get("assigned_ref_id", "")),
        _norm_ref(detected.get("partner_ref_id", "") or ""),
    } - {""}
    truth_refs = {_norm_ref(truth.primary_ref)}
    if truth.partner_ref:
        truth_refs.add(_norm_ref(truth.partner_ref))
    ref_match = bool(det_refs & truth_refs)
    det_orig = detected.get("original_name", "")
    query_contig_match = bool(det_orig and det_orig in truth.query_contigs)
    if not (ref_match or query_contig_match):
        return False
    try:
        det_start = int(detected.get("ref_start", 0) or 0)
        det_end = int(detected.get("ref_end", 0) or 0)
    except ValueError:
        return False
    # Skip the ref-interval overlap check for fusion (no meaningful
    # single ref breakpoint), for degenerate ref=[0, 0], and for
    # matches that came only via the query-contig path (cross-species
    # ref coords don't align directly with source-genome coords).
    if (truth.rearrangement_type == "fusion"
            or detected.get("rearrangement_type") == "fusion"
            or (det_start == 0 and det_end == 0)
            or not ref_match):
        return True
    if truth.rearrangement_type == "fission":
        # Each piece's call covers its own side of the split point.
        truth_lo, truth_hi = 0, truth.span_bp
    else:
        truth_lo = truth.ref_breakpoint
        truth_hi = truth.ref_breakpoint + truth.span_bp
    overlap_lo = max(det_start, truth_lo) - bp_tolerance
    overlap_hi = min(det_end, truth_hi) + bp_tolerance
    return overlap_hi > overlap_lo


def _matches_truth_strict(detected: dict, truth: Rearrangement,
                          bp_tolerance: int = 500_000) -> bool:
    """Detection's rearrangement_type matches the truth's exactly, plus
    chromosomes overlap and (for non-fusion) reference intervals overlap.
    """
    if detected.get("rearrangement_type") != truth.rearrangement_type:
        return False
    return _chrom_and_interval_ok(detected, truth, bp_tolerance)


def _matches_truth_broad(detected: dict, truth: Rearrangement,
                         bp_tolerance: int = 500_000) -> bool:
    """As _matches_truth_strict, but treat all inter-chromosomal labels
    as a single equivalence class.  Inversion and fission stay strict.
    """
    dt = detected.get("rearrangement_type", "")
    tt = truth.rearrangement_type
    if not (dt == tt or (tt in INTER_CHROM_TYPES and dt in INTER_CHROM_TYPES)):
        return False
    return _chrom_and_interval_ok(detected, truth, bp_tolerance)


# Back-compat shim for any external caller.
_matches_truth = _matches_truth_broad


def _breakpoint_error(detected: dict, truth: Rearrangement):
    """Smallest distance (bp) from any boundary in the detected ref
    interval to any boundary in the truth.  Returns None when the
    metric is not applicable (fusion-class events, degenerate
    ref=[0, 0] intervals, or unparseable coordinates).

    Boundary sets:
      inversion / reciprocal_translocation / whole_arm_translocation:
        truth = {ref_breakpoint, ref_breakpoint + span_bp}
        det   = {ref_start, ref_end}
      fission:
        truth = {ref_breakpoint}  (the split point)
        det   = {ref_start, ref_end}
    """
    tt = truth.rearrangement_type
    dt = detected.get("rearrangement_type", "")
    if tt == "fusion" or dt == "fusion":
        return None
    try:
        det_start = int(detected.get("ref_start", 0) or 0)
        det_end = int(detected.get("ref_end", 0) or 0)
    except ValueError:
        return None
    if det_start == 0 and det_end == 0:
        return None
    det_bounds = [det_start, det_end]
    if tt == "fission":
        truth_bounds = [truth.ref_breakpoint]
    else:
        truth_bounds = [truth.ref_breakpoint,
                        truth.ref_breakpoint + truth.span_bp]
    return min(abs(d - t) for d in det_bounds for t in truth_bounds)


def _run_synthetic_rearr_case(
    tmp_path: Path,
    *,
    reference: Path,
    query_source: Path,
    ref_label: str,
    query_label: str,
) -> None:
    """Drive the synthetic-rearrangement evaluation for one (ref, query)
    pair.  Reads DNADIS_SYNTHETIC_N / DNADIS_SYNTHETIC_SEED /
    DNADIS_SYNTHETIC_THREADS from the environment.  Logs ref/query
    identity in the header so logs from different cases stay
    distinguishable.
    """
    n_asms = int(os.environ.get("DNADIS_SYNTHETIC_N", "10"))
    seed = int(os.environ.get("DNADIS_SYNTHETIC_SEED", str(int(time.time()))))
    threads = int(os.environ.get("DNADIS_SYNTHETIC_THREADS",
                                  str(min(8, os.cpu_count() or 4))))
    case_tag = f"{query_label}_vs_{ref_label}"
    print(f"\n[synthetic-rearr][{case_tag}]")
    print(f"  query (permuted from): {query_label}  {query_source}")
    print(f"  reference:             {ref_label}  {reference}")
    print(f"  seed={seed} n_asms={n_asms} threads={threads}", flush=True)

    rng = random.Random(seed)
    all_truth: List[Tuple[int, Rearrangement]] = []
    all_detected: List[Tuple[int, dict]] = []

    for i in range(n_asms):
        asm_seed = rng.randint(0, 2 ** 30)
        asm_dir = tmp_path / f"asm_{i:02d}"
        asm_dir.mkdir()
        asm_fa = asm_dir / "permuted.fasta"
        n_rearr = rng.randint(1, 3)
        truth = generate_random_assembly(
            query_source, asm_fa,
            seed=asm_seed, n_rearrangements=n_rearr,
        )
        for r in truth:
            all_truth.append((i, r))
        print(f"  asm_{i:02d}: seed={asm_seed} n_rearr={n_rearr}", flush=True)
        for r in truth:
            print(f"    {r.rearrangement_type} {r.primary_ref}"
                  f"{':' + r.partner_ref if r.partner_ref else ''}"
                  f" @ {r.ref_breakpoint} ({r.span_bp/1e6:.1f} Mb)")

        out_dir = asm_dir / "out"
        cmd = [
            sys.executable, str(DNADIS_PY),
            "-r", str(reference),
            "-q", str(asm_fa),
            "-o", str(out_dir),
            # Telomere detection stays on: a fission call needs telomeres
            # at both ends of each piece.
            "--skip-organelles", "--skip-rdna", "--skip-rdna-consensus",
            "--skip-compleasm", "--skip-plot",
            "-t", str(threads),
        ]
        # Stream stdout/stderr to log files instead of capture_output=True.
        # subprocess.run with capture_output buffers both pipes in memory
        # and only reads them after the child exits — on verbose pipelines
        # the OS pipe buffer (~64 KB) fills up mid-run and the dnadis
        # child deadlocks waiting for the parent to drain the pipe.
        stdout_log = asm_dir / "dnadis.stdout.log"
        stderr_log = asm_dir / "dnadis.stderr.log"
        try:
            with stdout_log.open("w") as so, stderr_log.open("w") as se:
                subprocess.run(cmd, check=True, stdout=so, stderr=se,
                               timeout=1800)
        except (subprocess.CalledProcessError, subprocess.TimeoutExpired) as exc:
            print(f"  asm_{i:02d}: dnadis failed: {exc} "
                  f"(see {stderr_log})", flush=True)
            continue

        rearr_tsv = out_dir / "permuted" / "permuted.rearrangements.tsv"
        detected = _parse_rearrangements_tsv(rearr_tsv)
        for d in detected:
            all_detected.append((i, d))
        print(f"  asm_{i:02d}: dnadis detected {len(detected)} rearrangements",
              flush=True)
        for d in detected:
            print(
                f"      {d.get('rearrangement_type','?'):<24s}"
                f" {d.get('assigned_ref_id','?')}"
                f"{':' + d['partner_ref_id'] if d.get('partner_ref_id') else ''}"
                f" ref=[{d.get('ref_start','?')}-{d.get('ref_end','?')}]"
                f" span={d.get('span_bp','?')}"
                f" {d.get('strand','')}"
                f" conf={d.get('confidence','?')}"
            )

    # Compute strict and broad matches separately.  Use many-to-many
    # semantics under both: a single ground-truth event can match
    # multiple sub-events (e.g. a fission reported on each piece).
    from collections import Counter, defaultdict

    matched_truth_strict: set = set()
    matched_det_strict: set = set()
    matched_truth_broad: set = set()
    matched_det_broad: set = set()
    # truth -> set of distinct detection labels that matched it broadly
    truth_emitted_labels: dict = defaultdict(set)
    # truth -> minimum breakpoint error (bp) across its matching detections
    truth_best_bp_error: dict = {}

    for ti, (truth_asm, truth_r) in enumerate(all_truth):
        for di, (det_asm, det_d) in enumerate(all_detected):
            if det_asm != truth_asm:
                continue
            if _matches_truth_strict(det_d, truth_r):
                matched_truth_strict.add(ti)
                matched_det_strict.add(di)
            if _matches_truth_broad(det_d, truth_r):
                matched_truth_broad.add(ti)
                matched_det_broad.add(di)
                truth_emitted_labels[ti].add(
                    det_d.get("rearrangement_type", "?"))
                err = _breakpoint_error(det_d, truth_r)
                if err is not None:
                    cur = truth_best_bp_error.get(ti)
                    if cur is None or err < cur:
                        truth_best_bp_error[ti] = err

    per_type_total = Counter(r.rearrangement_type for _, r in all_truth)
    per_type_strict_hit = Counter(
        r.rearrangement_type for ti, (_, r) in enumerate(all_truth)
        if ti in matched_truth_strict
    )
    per_type_broad_hit = Counter(
        r.rearrangement_type for ti, (_, r) in enumerate(all_truth)
        if ti in matched_truth_broad
    )

    def _fmt_row(label, hit, tot):
        pct = (100.0 * hit / tot) if tot else 0
        return f"  {label:<28s} {hit:3d}/{tot:<3d}  ({pct:5.1f}%)"

    print(f"\n[synthetic-rearr][{case_tag}] sensitivity report (seed={seed})")
    print("\n  --- BROAD (any inter-chromosomal label satisfies any "
          "inter-chromosomal truth) ---")
    print("  Tracks whether the underlying event was detected at all.")
    for op in sorted(per_type_total):
        print(_fmt_row(op, per_type_broad_hit.get(op, 0), per_type_total[op]))
    overall_broad = sum(per_type_broad_hit.values())
    overall_tot = sum(per_type_total.values())
    print(_fmt_row("OVERALL", overall_broad, overall_tot))

    print("\n  --- STRICT (rearrangement_type label must match exactly) ---")
    print("  Tracks whether the detector emits the correct label.  Lower")
    print("  than BROAD means dnadis recognised the event but labelled it")
    print("  with a different (compatible) inter-chromosomal type.")
    for op in sorted(per_type_total):
        print(_fmt_row(op, per_type_strict_hit.get(op, 0), per_type_total[op]))
    overall_strict = sum(per_type_strict_hit.values())
    print(_fmt_row("OVERALL", overall_strict, overall_tot))

    # Label-confusion view: for each truth type, what labels did the
    # detector actually emit on matching detections?
    truth_type_to_label_counts: dict = defaultdict(Counter)
    for ti, (_, r) in enumerate(all_truth):
        for lbl in truth_emitted_labels.get(ti, ()):
            truth_type_to_label_counts[r.rearrangement_type][lbl] += 1
    print("\n  --- Label confusion (truth_type → emitted labels on matching detections) ---")
    for op in sorted(per_type_total):
        labels = truth_type_to_label_counts.get(op, Counter())
        if not labels:
            print(f"  {op:<28s} (no matching detections)")
            continue
        label_str = ", ".join(f"{k}={v}" for k, v in labels.most_common())
        print(f"  {op:<28s} {label_str}")

    # Breakpoint accuracy: for each matched truth, what's the smallest
    # bp distance from any det boundary to any truth boundary?
    print("\n  --- Breakpoint accuracy (bp distance from truth boundary) ---")
    print("  Lower is better.  Best-of detection per truth (when dnadis")
    print("  emits multiple sub-calls, the closest one wins).  Fusion")
    print("  events are excluded — they have no single ref breakpoint.")
    bp_by_type: dict = defaultdict(list)
    for ti, (_, r) in enumerate(all_truth):
        err = truth_best_bp_error.get(ti)
        if err is not None:
            bp_by_type[r.rearrangement_type].append(err)

    def _stats(vals):
        if not vals:
            return None
        vs = sorted(vals)
        n = len(vs)
        med = vs[n // 2] if n % 2 else (vs[n // 2 - 1] + vs[n // 2]) / 2
        p90 = vs[min(n - 1, int(0.9 * n))]
        return (vs[0], int(med), p90, vs[-1], n)
    print(f"  {'type':<28s} {'min':>10s} {'median':>10s} "
          f"{'p90':>10s} {'max':>10s}  n")
    for op in sorted(per_type_total):
        s = _stats(bp_by_type.get(op))
        if s is None:
            print(f"  {op:<28s} {'(n/a)':>10s}")
            continue
        lo, med, p90, hi, n = s
        print(f"  {op:<28s} {lo:>10,d} {med:>10,d} "
              f"{p90:>10,d} {hi:>10,d}  {n}")
    all_errs = [e for errs in bp_by_type.values() for e in errs]
    s = _stats(all_errs)
    if s is not None:
        lo, med, p90, hi, n = s
        print(f"  {'OVERALL':<28s} {lo:>10,d} {med:>10,d} "
              f"{p90:>10,d} {hi:>10,d}  {n}")

    # Recurring extras across assemblies are very likely real
    # ancestral structural differences between query and reference
    # (cross-species runs) or known artefacts (in-species runs) —
    # never the synthetic-truth signal, because each assembly carries
    # a different random subset of permutations.  Group the extras by
    # (type-class, normalised chromosome pair, ref-interval bucket) and
    # report any group that appears in ≥ ceil(n_asms / 2) assemblies.
    def _type_class(t: str) -> str:
        return "inter_chrom" if t in INTER_CHROM_TYPES else t

    def _bucket(v: int, size: int = 1_000_000) -> int:
        return v // size

    recurring: dict = defaultdict(lambda: defaultdict(list))
    # key -> {asm_idx -> [detected dicts]}; each (key, asm_idx) collects
    # all matching detections so we can report a representative span.
    extras_indices = [di for di in range(len(all_detected))
                      if di not in matched_det_broad]
    for di in extras_indices:
        asm, d = all_detected[di]
        try:
            rs = int(d.get("ref_start", 0) or 0)
            re_ = int(d.get("ref_end", 0) or 0)
        except ValueError:
            continue
        refs = tuple(sorted({
            _norm_ref(d.get("assigned_ref_id", "")),
            _norm_ref(d.get("partner_ref_id", "") or ""),
        } - {""}))
        key = (_type_class(d.get("rearrangement_type", "?")),
               refs, _bucket(rs), _bucket(re_))
        recurring[key][asm].append(d)

    recur_threshold = max(2, (n_asms + 1) // 2)
    recur_rows = [(key, asms) for key, asms in recurring.items()
                  if len(asms) >= recur_threshold]
    recur_rows.sort(key=lambda r: (-len(r[1]), r[0]))

    print("\n  --- Recurring detections (ancestral structural differences) ---")
    print(f"  Extras appearing in ≥{recur_threshold}/{n_asms} assemblies; ")
    print("  cannot be synthetic-truth signal (each assembly carries a")
    print("  different random subset of permutations) so these are best")
    print("  explained by real structural differences between query and")
    print("  reference (cross-species) or persistent detector artefacts.")
    if not recur_rows:
        print("  (none)")
    else:
        print(f"  {'type-class':<14s} {'refs':<24s} "
              f"{'ref start (Mb)':>14s} {'ref end (Mb)':>14s}   n_asms")
        for (tc, refs, rs_bucket, re_bucket), asms in recur_rows:
            refs_str = ":".join(refs) if refs else "(none)"
            print(f"  {tc:<14s} {refs_str:<24s} "
                  f"{rs_bucket:>14d} {re_bucket:>14d}   {len(asms)}/{n_asms}")

    # Per-assembly extras (the full list — including the recurring ones —
    # so individual rows are still inspectable when investigating an
    # unexpected call).
    n_extras = len(extras_indices)
    print(f"\n  --- Detection stats ---")
    print(f"  total detections: {len(all_detected)}")
    print(f"  detections matching ≥1 truth (broad): "
          f"{len(matched_det_broad)}")
    print(f"  detections matching no truth (extras): {n_extras}")
    if n_extras:
        print("    (extras may indicate real false positives, ancestral")
        print("     structural differences, or detector behaviour on")
        print("     chromosome boundaries.  See the recurring-detections")
        print("     section above for groups that span multiple assemblies.")
        print("     Per-row list:)")
        for di in extras_indices:
            asm, d = all_detected[di]
            print(f"      asm_{asm:02d}  {d.get('rearrangement_type','?')}"
                  f" {d.get('assigned_ref_id','?')}"
                  f"{':' + d['partner_ref_id'] if d.get('partner_ref_id') else ''}"
                  f" ref=[{d.get('ref_start','?')}-{d.get('ref_end','?')}]")

    broad_pct = (100.0 * overall_broad / overall_tot) if overall_tot else 0
    strict_pct = (100.0 * overall_strict / overall_tot) if overall_tot else 0
    if broad_pct < 70.0:
        warnings.warn(
            f"[{case_tag}] BROAD sensitivity {broad_pct:.1f}% < 70% "
            f"(seed={seed}).  Detection coverage gap; investigate the per-type "
            f"breakdown above."
        )
    if strict_pct < 70.0:
        warnings.warn(
            f"[{case_tag}] STRICT sensitivity {strict_pct:.1f}% < 70% "
            f"(seed={seed}).  Detection works but type labels frequently "
            f"disagree with truth.  Review the label-confusion table above."
        )


@pytest.mark.integration
def test_synthetic_rearrangement_col0_vs_col0(tmp_path):
    """In-species (Col-0 → Col-0) synthetic-rearrangement evaluation.

    Permute the TAIR10 Col-0 reference and align the result back to the
    same reference.  Tracks dnadis's detection sensitivity in the
    ideal case: no real evolutionary divergence between query and
    reference, just the synthetic operations.

    Skipped unless ``DNADIS_TAIR10_FASTA`` is set.
    """
    if TAIR10_FASTA is None or not TAIR10_FASTA.exists():
        pytest.skip("Set DNADIS_TAIR10_FASTA to run synthetic rearrangement tests")
    _run_synthetic_rearr_case(
        tmp_path,
        reference=TAIR10_FASTA,
        query_source=TAIR10_FASTA,
        ref_label="Col-0",
        query_label="Col-0",
    )


@pytest.mark.integration
def test_synthetic_rearrangement_lyrata_vs_col0(tmp_path):
    """Cross-species (A. lyrata → Col-0) synthetic-rearrangement evaluation.

    Permute the A. lyrata reference and align the result to TAIR10
    Col-0.  Tests detection against a realistic alignment landscape
    where the underlying genomes already differ by real evolutionary
    rearrangements; the synthetic operations sit on top of that
    background.  Expect a much higher "extras" count from natural
    cross-species rearrangements that have no synthetic-truth analog.

    Skipped unless both ``DNADIS_TAIR10_FASTA`` and
    ``DNADIS_LYRATA_FASTA`` are set.
    """
    if TAIR10_FASTA is None or not TAIR10_FASTA.exists():
        pytest.skip("Set DNADIS_TAIR10_FASTA to run synthetic rearrangement tests")
    if LYRATA_FASTA is None or not LYRATA_FASTA.exists():
        pytest.skip("Set DNADIS_LYRATA_FASTA to run the lyrata-vs-Col-0 case")
    _run_synthetic_rearr_case(
        tmp_path,
        reference=TAIR10_FASTA,
        query_source=LYRATA_FASTA,
        ref_label="Col-0",
        query_label="lyrata",
    )
