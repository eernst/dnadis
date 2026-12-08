"""Coverage and identity of the chromosome debris gate."""
from __future__ import annotations

from pathlib import Path

import pytest

from dnadis.detection.debris import paf_coverage_identity


def _paf(path: Path, rows) -> Path:
    lines = []
    for q, qlen, qs, qe, matches, blen, tags in rows:
        lines.append("\t".join(map(str, [
            q, qlen, qs, qe, "+", "chr1", 10_000_000, 0, blen, matches, blen, 60, *tags,
        ])))
    path.write_text("\n".join(lines) + "\n")
    return path


def test_indels_do_not_lower_identity(tmp_path):
    # 27 kb aligned with ~6 kb of indel columns: BLAST identity 0.76,
    # gap-compressed 0.992.
    paf = _paf(tmp_path / "a.paf", [
        ("q", 42_000, 0, 27_000, 25_400, 33_400, ["tp:A:P", "de:f:0.0080"]),
        ("q", 42_000, 27_000, 42_000, 14_900, 15_000, ["tp:A:P", "de:f:0.0050"]),
    ])
    cov, ident = paf_coverage_identity(paf, {"q": 42_000})["q"]
    assert cov == pytest.approx(1.0)
    assert ident == pytest.approx(1 - (0.008 * 33_400 + 0.005 * 15_000) / 48_400)
    assert ident > 0.99


def test_secondary_alignments_count_for_coverage_not_identity(tmp_path):
    paf = _paf(tmp_path / "b.paf", [
        ("q", 10_000, 0, 6_000, 5_970, 6_000, ["tp:A:P", "de:f:0.0050"]),
        ("q", 10_000, 6_000, 10_000, 2_800, 4_000, ["tp:A:S", "de:f:0.2500"]),
    ])
    cov, ident = paf_coverage_identity(paf, {"q": 10_000})["q"]
    assert cov == pytest.approx(1.0)
    assert ident == pytest.approx(0.995)


def test_missing_de_falls_back_to_blast_identity(tmp_path):
    paf = _paf(tmp_path / "c.paf", [
        ("q", 1_000, 0, 1_000, 950, 1_000, ["tp:A:P"]),
    ])
    assert paf_coverage_identity(paf, {"q": 1_000})["q"] == pytest.approx((1.0, 0.95))


def test_unknown_query_is_skipped(tmp_path):
    paf = _paf(tmp_path / "d.paf", [
        ("other", 1_000, 0, 1_000, 990, 1_000, ["tp:A:P", "de:f:0.01"]),
    ])
    assert paf_coverage_identity(paf, {"q": 1_000}) == {}
