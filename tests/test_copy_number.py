"""Single-copy read depth and collapsed copies (analysis/copy_number.py)."""
from __future__ import annotations

import gzip
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import pytest

from dnadis.analysis.copy_number import collapsed_bp, depth_groups, single_copy_depth


class TestSingleCopyDepth:
    def test_one_group_is_its_median(self):
        assert single_copy_depth([(30.0, 10), (31.0, 10), (29.0, 10)]) == 30.0

    def test_collapsed_half_takes_lower_group(self):
        # Half the chromosome sequence at 1x, half collapsed at 2x: the median
        # over all contigs would fall between or on the 2x group.
        depths = [(25.0, 10), (26.0, 10), (50.0, 10), (51.0, 10)]
        assert len(depth_groups(depths)) == 2
        assert single_copy_depth(depths) == 25.5

    def test_lower_group_below_share_is_passed_over(self):
        # A few half-depth haplotype contigs (< 25% of the bp) do not set it.
        depths = [(15.0, 10), (30.0, 40), (31.0, 40)]
        assert single_copy_depth(depths) == 30.5

    def test_no_depth(self):
        assert single_copy_depth([]) is None
        assert single_copy_depth([(0.0, 10), (None, 10)]) is None


def _regions(path: Path, rows):
    with gzip.open(path, "wt") as fh:
        for contig, start, end, depth in rows:
            fh.write(f"{contig}\t{start}\t{end}\t{depth}\n")


def test_collapsed_bp_counts_bins_at_ratio(tmp_path):
    bed = tmp_path / "depth.regions.bed.gz"
    rows = []
    # a: 30 kb at 20x, then 20 kb at 40x (two 10 kb bins collapsed)
    for i in range(50):
        rows.append(("a", i * 1000, (i + 1) * 1000, 20.0 if i < 30 else 40.0))
    # b: single copy, one 1 kb repeat window at 200x does not move its bin median
    for i in range(20):
        rows.append(("b", i * 1000, (i + 1) * 1000, 200.0 if i == 5 else 21.0))
    # c: last bin is a partial 2.5 kb bin at 2x
    for i, end in enumerate((1000, 2000, 2500)):
        rows.append(("c", end - 1000 if i < 2 else 2000, end, 45.0))
    _regions(bed, rows)
    out = collapsed_bp(bed, 20.0)
    assert out == {"a": 20_000, "b": 0, "c": 2_500}
    assert collapsed_bp(bed, 20.0, contigs={"b"}) == {"b": 0}


def test_collapsed_bp_threshold_is_inclusive(tmp_path):
    bed = tmp_path / "depth.regions.bed.gz"
    _regions(bed, [("a", 0, 10_000, 30.0)])
    assert collapsed_bp(bed, 20.0) == {"a": 10_000}
    assert collapsed_bp(bed, 20.1) == {"a": 0}


def _clf(name, depth, length=50_000, cls="chrom_assigned", ref="chr1", copy=1):
    from dnadis.models import ContigClassification

    c = ContigClassification(
        original_name=name, new_name=name, classification=cls, reversed=False,
        cobiont_taxid=None, cobiont_sci=None, assigned_ref_id=ref,
        ref_gene_proportion=None, contig_len=length, is_chromosome_scale=True)
    c.depth_median, c.ref_copy = depth, copy
    return c


def test_annotate_copy_number(tmp_path, caplog):
    from dnadis.analysis.copy_number import annotate_copy_number

    # Two chromosomes assembled once at 20x, two collapsed at 40x: the median
    # over all four would be 30x.
    clfs = [_clf("a", 20.0, ref="chr1"), _clf("b", 21.0, ref="chr2"),
            _clf("c", 40.0, ref="chr3"), _clf("d", 41.0, ref="chr4"),
            _clf("e", 60.0, length=2_000, cls="unclassified", ref=None)]
    rows = []
    for c in clfs:
        for i in range(c.contig_len // 1000):
            rows.append((c.original_name, i * 1000, (i + 1) * 1000, c.depth_median))
    bed = tmp_path / "depth.regions.bed.gz"
    _regions(bed, rows)
    assert annotate_copy_number(clfs, bed) == 20.5
    assert [round(c.depth_ratio, 2) for c in clfs] == [0.98, 1.02, 1.95, 2.0, 2.93]
    assert [c.collapsed_bp for c in clfs] == [0, 0, 50_000, 50_000, 2_000]
    assert "2 chromosome copies on 2 reference chromosomes are collapsed" in caplog.text
    assert "chr3, chr4" in caplog.text

    # Without window depths, depth_ratio is set and collapsed_bp is not.
    clfs = [_clf("a", 20.0), _clf("b", 40.0, ref="chr2")]
    assert annotate_copy_number(clfs, tmp_path / "missing.bed.gz") == 20.0
    assert clfs[1].depth_ratio == 2.0 and clfs[1].collapsed_bp is None
    assert annotate_copy_number([_clf("a", None)], None) is None


def test_annotate_copy_number_leaves_out_sex_chromosomes(tmp_path):
    from dnadis.analysis.copy_number import annotate_copy_number
    from dnadis.utils import reference_utils

    reference_utils.configure_sex_chromosomes(["chr1", "chr2", "chrX", "chrY"])
    try:
        # Heterogametic sex with large sex chromosomes: X and Y at half depth
        # hold half the bp, the autosomes set single-copy depth.
        clfs = [_clf("a", 40.0, ref="chr1"), _clf("b", 41.0, ref="chr2"),
                _clf("x", 20.0, ref="chrX"), _clf("y", 21.0, ref="chrY")]
        assert annotate_copy_number(clfs, None) == 40.5
    finally:
        reference_utils.configure_sex_chromosomes(None)


def test_annotate_copy_number_log(tmp_path, caplog):
    from dnadis.analysis.copy_number import annotate_copy_number

    clfs = [_clf("h", 10.0, length=5_000, ref="chr3"), _clf("a", 20.0, length=100_000, ref="chr10"),
            _clf("b", 40.0, ref="chr2"), _clf("c", 40.0, ref="chr10", copy=2),
            _clf("u", 40.0, ref="scaffold_9")]
    bed = tmp_path / "depth.regions.bed.gz"
    _regions(bed, [(c.original_name, i * 1000, (i + 1) * 1000, c.depth_median)
                   for c in clfs for i in range(c.contig_len // 1000)])
    caplog.set_level("INFO", logger="dnadis.copy_number")
    assert annotate_copy_number(clfs, bed) == 20.0
    # The 10x group (< 25% of the bp) is passed over
    assert "group 2 of 3" in caplog.text
    # Natural order, nuclear chromosomes only
    assert caplog.text.rstrip().endswith("chr2, chr10")
