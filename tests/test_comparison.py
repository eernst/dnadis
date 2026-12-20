"""Tests for multi-assembly comparison output."""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import pytest

from dnadis.models import (
    AssemblyResult,
    ChainEvidenceResult,
    ChromRefSummary,
    CompleasmResult,
    ContigClassification,
    DepthStats,
    RdnaArray,
)
from dnadis.output.comparison import (
    _chrom_contiguity_state,
    _compute_n50_l50,
    build_assembly_result,
    write_chromosome_completeness_tsv,
    write_comparison_summary_tsv,
)


# ---------------------------------------------------------------------------
# Contiguity state (anchors grouped into copies; fragments do not downgrade it)
# ---------------------------------------------------------------------------
def _anchor(name, ref_copy, t5=False, t3=False):
    c = _make_classification(name, has_5p_telomere=t5, has_3p_telomere=t3)
    c.ref_copy = ref_copy
    return c


class TestChromContiguityState:
    def test_empty_is_absent(self):
        assert _chrom_contiguity_state([], 0) == ("absent", 0)

    def test_fragments_only(self):
        assert _chrom_contiguity_state([], 3) == ("fragments_only", 0)

    def test_single_anchor_capped_is_t2t(self):
        assert _chrom_contiguity_state([_anchor("a", 1, True, True)], 0) == ("T2T", 1)

    def test_single_anchor_uncapped_is_single(self):
        assert _chrom_contiguity_state([_anchor("a", 1, True, False)], 0) == ("single", 1)

    def test_tiling_anchors_are_split(self):
        # Two arms of one copy, each carrying one telomere.
        anchors = [_anchor("p", 1, True, False), _anchor("q", 1, False, True)]
        assert _chrom_contiguity_state(anchors, 0) == ("split", 1)

    def test_overlapping_t2t_copies_stay_t2t(self):
        anchors = [_anchor("h1", 1, True, True), _anchor("h2", 2, True, True)]
        assert _chrom_contiguity_state(anchors, 0) == ("T2T", 2)

    def test_capped_anchor_with_gaps_is_gapped(self):
        a = _anchor("a", 1, True, True)
        a.n_gaps = 4
        assert _chrom_contiguity_state([a], 0) == ("gapped", 1)

    def test_uncapped_anchor_with_gaps_is_single(self):
        a = _anchor("a", 1, True, False)
        a.n_gaps = 4
        assert _chrom_contiguity_state([a], 0) == ("single", 1)

    def test_gapped_copy_ranks_between_t2t_and_single(self):
        gapped = _anchor("h2", 2, True, True)
        gapped.n_gaps = 1
        assert _chrom_contiguity_state([_anchor("h1", 1, True, True), gapped], 0) == ("gapped", 2)
        gapped2 = _anchor("h3", 1, True, True)
        gapped2.n_gaps = 1
        assert _chrom_contiguity_state([gapped2, _anchor("h4", 2)], 0) == ("single", 2)

    def test_copies_take_least_contiguous_state(self):
        anchors = [_anchor("h1", 1, True, True), _anchor("h2", 2)]
        assert _chrom_contiguity_state(anchors, 0) == ("single", 2)
        anchors.append(_anchor("h2_arm", 2))
        assert _chrom_contiguity_state(anchors, 0) == ("split", 2)

    def test_unplaced_anchor_does_not_change_state(self):
        # An anchor without ref_copy (no alignment to the reference) is left out.
        anchors = [_anchor("a", 1, True, True), _anchor("placed", None)]
        assert _chrom_contiguity_state(anchors, 0) == ("T2T", 1)

    def test_only_unplaced_anchors_form_one_copy(self):
        assert _chrom_contiguity_state([_anchor("a", None)], 0) == ("single", 1)
        assert _chrom_contiguity_state([_anchor("a", None), _anchor("b", None)], 0) == ("split", 1)

    def test_complete_anchor_plus_fragments_stays_t2t(self):
        # One T2T anchor + stray fragment(s) is not downgraded.
        assert _chrom_contiguity_state([_anchor("a", 1, True, True)], 1)[0] == "T2T"
        assert _chrom_contiguity_state([_anchor("a", 1)], 5)[0] == "single"


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------
def _make_classification(
    name: str,
    classification: str = "chrom_assigned",
    contig_len: int = 1_000_000,
    assigned_ref_id: str = "chr1",
    ref_coverage: float = 0.95,
    is_chromosome_scale: bool = True,
    has_5p_telomere: bool = False,
    has_3p_telomere: bool = False,
    seq_identity: float = 0.98,
    collinearity: float = 0.95,
    gc_deviation: float = 0.5,
    cobiont_sci: str = None,
    cobiont_taxid: int = None,
) -> ContigClassification:
    return ContigClassification(
        original_name=name,
        new_name=name,
        classification=classification,
        reversed=False,
        cobiont_taxid=cobiont_taxid,
        cobiont_sci=cobiont_sci,
        assigned_ref_id=assigned_ref_id if classification == "chrom_assigned" else None,
        ref_gene_proportion=0.8 if classification == "chrom_assigned" else None,
        contig_len=contig_len,
        ref_coverage=ref_coverage if classification == "chrom_assigned" else None,
        is_chromosome_scale=is_chromosome_scale if classification == "chrom_assigned" else None,
        has_5p_telomere=has_5p_telomere if classification == "chrom_assigned" else None,
        has_3p_telomere=has_3p_telomere if classification == "chrom_assigned" else None,
        seq_identity_vs_ref=seq_identity if classification == "chrom_assigned" else None,
        collinearity_score=collinearity if classification == "chrom_assigned" else None,
        gc_deviation=gc_deviation if classification == "chrom_assigned" else None,
    )


def _make_empty_ev() -> ChainEvidenceResult:
    """Create a minimal ChainEvidenceResult for testing."""
    return ChainEvidenceResult(
        qlens_from_paf={},
        qr_union_bp={},
        qr_matches={},
        qr_alnlen={},
        qr_gene_count={},
        contig_total={},
        contig_refs={},
        qr_score_topk={},
        qr_weight_all={},
        qr_nchains_kept={},
        best_ref={},
        best_score={},
        best_bp={},
        second_ref={},
        second_score={},
        second_bp={},
        chain_segments_rows=[],
        macro_block_rows=[],
        chain_summary_rows=[],
    )


def _make_assembly_result(
    name: str = "asm1",
    classifications: list = None,
    qry_lengths: dict = None,
    ref_lengths_norm: dict = None,
    tmp_path: Path = None,
    qry_gaps: dict = None,
    rdna_arrays: tuple | list | None = (),
) -> AssemblyResult:
    """Build an AssemblyResult using build_assembly_result with defaults
    (rdna_arrays None: the rDNA consensus step did not run)."""
    if classifications is None:
        classifications = [
            _make_classification("ctg1", "chrom_assigned", 30_000_000, "chr1"),
            _make_classification("ctg2", "chrom_assigned", 25_000_000, "chr2"),
            _make_classification("ctg3", "rDNA", 50_000),
            _make_classification("ctg4", "unclassified", 10_000),
        ]
    if qry_lengths is None:
        qry_lengths = {c.original_name: c.contig_len for c in classifications}
    if ref_lengths_norm is None:
        ref_lengths_norm = {"chr1": 30_000_000, "chr2": 25_000_000}

    base = tmp_path or Path("/tmp")
    outprefix = base / name / name

    ev = _make_empty_ev()
    # Populate ev fields for chrom_assigned contigs
    for c in classifications:
        if c.classification == "chrom_assigned" and c.assigned_ref_id:
            ev.contig_total[c.original_name] = c.contig_len
            ev.contig_refs[c.original_name] = {c.assigned_ref_id}
            ev.best_bp[c.original_name] = c.contig_len
            ev.second_bp[c.original_name] = 0

    return build_assembly_result(
        assembly_name=name,
        assembly_path=base / f"{name}.fa",
        outprefix=outprefix,
        classifications=classifications,
        qry_lengths=qry_lengths,
        ref_lengths_norm=ref_lengths_norm,
        ev=ev,
        cobionts_filtered={},
        chrC_contig=None,
        chrM_contig=None,
        rdna_arrays=None if rdna_arrays is None else list(rdna_arrays),
        depth_stats={},
        chimera_primary_frac=0.8,
        chimera_secondary_frac=0.2,
        summary_tsv=base / f"{name}.contig_summary.tsv",
        segments_tsv=base / f"{name}.segments.tsv",
        evidence_tsv=base / f"{name}.evidence_summary.tsv",
        macro_blocks_tsv=base / f"{name}.macro_blocks.tsv",
        qry_gaps=qry_gaps,
    )


# ---------------------------------------------------------------------------
# N50/L50 computation
# ---------------------------------------------------------------------------
class TestN50L50:
    def test_simple(self):
        """Known distribution: [10, 8, 6, 4, 2] total=30, half=15."""
        n50, l50 = _compute_n50_l50([10, 8, 6, 4, 2])
        assert n50 == 8
        assert l50 == 2

    def test_single_contig(self):
        n50, l50 = _compute_n50_l50([100])
        assert n50 == 100
        assert l50 == 1

    def test_empty(self):
        n50, l50 = _compute_n50_l50([])
        assert n50 == 0
        assert l50 == 0

    def test_equal_lengths(self):
        """Five contigs of equal length."""
        n50, l50 = _compute_n50_l50([100, 100, 100, 100, 100])
        assert n50 == 100
        assert l50 == 3  # 3 * 100 = 300 >= 250

    def test_two_contigs(self):
        """Two contigs: [100, 1] total=101, half=50.5."""
        n50, l50 = _compute_n50_l50([100, 1])
        assert n50 == 100
        assert l50 == 1

    def test_unsorted_input(self):
        """Input does not need to be pre-sorted."""
        n50, l50 = _compute_n50_l50([2, 10, 4, 8, 6])
        assert n50 == 8
        assert l50 == 2


# ---------------------------------------------------------------------------
# build_assembly_result
# ---------------------------------------------------------------------------
class TestBuildAssemblyResult:
    def test_basic_fields(self, tmp_path):
        r = _make_assembly_result("test_asm", tmp_path=tmp_path)
        assert r.assembly_name == "test_asm"
        assert r.total_contigs == 4
        assert r.total_bp == 30_000_000 + 25_000_000 + 50_000 + 10_000

    def test_classification_counts(self, tmp_path):
        r = _make_assembly_result(tmp_path=tmp_path)
        assert r.classification_counts["chrom_assigned"] == 2
        assert r.classification_counts["rDNA"] == 1
        assert r.classification_counts["unclassified"] == 1

    def test_classification_bp(self, tmp_path):
        r = _make_assembly_result(tmp_path=tmp_path)
        assert r.classification_bp["chrom_assigned"] == 30_000_000 + 25_000_000

    def test_n50_computation(self, tmp_path):
        r = _make_assembly_result(tmp_path=tmp_path)
        assert r.n50 > 0
        assert r.l50 > 0
        assert r.largest_contig == 30_000_000

    def test_chromosome_completeness(self, tmp_path):
        r = _make_assembly_result(tmp_path=tmp_path)
        assert r.n_chrom_assigned == 2
        assert r.n_chromosome_scale == 2  # both are full-length by default

    def test_quality_metrics(self, tmp_path):
        r = _make_assembly_result(tmp_path=tmp_path)
        assert r.mean_identity == pytest.approx(0.98)
        assert r.mean_collinearity == pytest.approx(0.95)
        assert r.mean_gc_deviation == pytest.approx(0.5)

    def test_weighted_identity_full_coverage(self, tmp_path):
        """When every chrom_assigned contig is fully aligned (best_bp == contig_len),
        weighted_identity collapses to mean_identity."""
        r = _make_assembly_result(tmp_path=tmp_path)
        assert r.weighted_identity == pytest.approx(0.98)

    def test_weighted_identity_penalizes_sparse_alignment(self, tmp_path):
        """A divergent assembly with high identity but sparse mapping should get
        a much lower weighted_identity than its mean_identity."""
        # 100 Mb chrom_assigned contig, 99% identity over only 5 Mb of aligned span
        clfs = [_make_classification("ctg1", "chrom_assigned", 100_000_000, "chr1",
                                     seq_identity=0.99)]
        ev = _make_empty_ev()
        ev.contig_total["ctg1"] = 5_000_000
        ev.contig_refs["ctg1"] = {"chr1"}
        ev.best_bp["ctg1"] = 5_000_000

        r = build_assembly_result(
            assembly_name="sparse", assembly_path=tmp_path / "sparse.fa",
            outprefix=tmp_path / "sparse" / "sparse",
            classifications=clfs, qry_lengths={"ctg1": 100_000_000},
            ref_lengths_norm={"chr1": 100_000_000},
            ev=ev, cobionts_filtered={},
            chrC_contig=None, chrM_contig=None, rdna_arrays=[], depth_stats={},
            chimera_primary_frac=0.8, chimera_secondary_frac=0.2,
            summary_tsv=tmp_path / "s.tsv", segments_tsv=tmp_path / "seg.tsv",
            evidence_tsv=tmp_path / "ev.tsv", macro_blocks_tsv=tmp_path / "mb.tsv",
        )
        assert r.mean_identity == pytest.approx(0.99)
        # 0.99 * 5e6 / 100e6 = 0.0495
        assert r.weighted_identity == pytest.approx(0.0495)
        assert r.weighted_identity < r.mean_identity

    def test_weighted_identity_none_in_protein_mode(self, tmp_path):
        """In protein mode best_bp is coding-exon bp, so weighted_identity would
        conflate gene density with quality; it is left as None and mean_identity
        still carries the protein-mode identity signal."""
        clfs = [_make_classification("ctg1", "chrom_assigned", 100_000_000, "chr1",
                                     seq_identity=0.99)]
        ev = _make_empty_ev()
        ev.contig_total["ctg1"] = 5_000_000
        ev.contig_refs["ctg1"] = {"chr1"}
        ev.best_bp["ctg1"] = 5_000_000

        r = build_assembly_result(
            assembly_name="prot", assembly_path=tmp_path / "prot.fa",
            outprefix=tmp_path / "prot" / "prot",
            classifications=clfs, qry_lengths={"ctg1": 100_000_000},
            ref_lengths_norm={"chr1": 100_000_000},
            ev=ev, cobionts_filtered={},
            chrC_contig=None, chrM_contig=None, rdna_arrays=[], depth_stats={},
            chimera_primary_frac=0.8, chimera_secondary_frac=0.2,
            summary_tsv=tmp_path / "s.tsv", segments_tsv=tmp_path / "seg.tsv",
            evidence_tsv=tmp_path / "ev.tsv", macro_blocks_tsv=tmp_path / "mb.tsv",
            synteny_mode="protein",
        )
        assert r.weighted_identity is None
        assert r.ref_coverage_identity is None
        assert r.mean_identity == pytest.approx(0.99)

    def test_ref_coverage_identity_counts_missing_chromosomes(self, tmp_path):
        """An assembly with one well-aligned chromosome-length contig must rank
        below one that covers every chromosome, although its weighted_identity
        (which sees only its own chrom_assigned contigs) is higher."""
        refs = {f"chr{i}": 100_000_000 for i in range(1, 5)}
        sparse = _make_assembly_result(
            name="sparse", tmp_path=tmp_path, ref_lengths_norm=refs,
            classifications=[_make_classification(
                "ctg1", "chrom_assigned", 100_000_000, "chr1",
                ref_coverage=0.9, seq_identity=0.99)])
        full = _make_assembly_result(
            name="full", tmp_path=tmp_path, ref_lengths_norm=refs,
            classifications=[_make_classification(
                f"ctg{i}", "chrom_assigned", 100_000_000, f"chr{i}",
                ref_coverage=0.6, seq_identity=0.98) for i in range(1, 5)])
        # 0.9 * 0.99 * 100 Mb / 400 Mb; chr2-chr4 count 0
        assert sparse.ref_coverage_identity == pytest.approx(0.22275)
        assert full.ref_coverage_identity == pytest.approx(0.588)
        assert full.ref_coverage_identity > sparse.ref_coverage_identity
        assert sparse.weighted_identity > full.weighted_identity

    def test_ref_coverage_identity_takes_best_copy(self, tmp_path):
        """Copies of a chromosome overlap on the reference, so a second copy
        adds nothing; pieces of one copy tile it and add up (capped at 1).
        Organelles are not chromosomes."""
        def asm(name, specs):
            clfs = []
            for i, (copy, cov, ident) in enumerate(specs):
                c = _make_classification(f"{name}{i}", "chrom_assigned",
                                         50_000_000, "chr1",
                                         ref_coverage=cov, seq_identity=ident)
                c.ref_copy = copy
                clfs.append(c)
            return _make_assembly_result(
                name=name, tmp_path=tmp_path, classifications=clfs,
                ref_lengths_norm={"chr1": 100_000_000, "chrC": 150_000})

        single = asm("single", [(1, 0.55, 0.99)])
        dup = asm("dup", [(1, 0.55, 0.99), (2, 0.55, 0.99)])
        assert dup.ref_coverage_identity == pytest.approx(0.5445)
        assert dup.ref_coverage_identity == pytest.approx(single.ref_coverage_identity)
        # better copy wins: 0.8 x 0.97 over 0.55 x 0.99
        assert asm("two", [(1, 0.55, 0.99), (2, 0.8, 0.97)]
                   ).ref_coverage_identity == pytest.approx(0.776)
        # pieces of one copy: min(1, 0.6 + 0.5) x (0.6*0.99 + 0.5*0.97) / 1.1
        assert asm("pieces", [(1, 0.6, 0.99), (1, 0.5, 0.97)]
                   ).ref_coverage_identity == pytest.approx(1.079 / 1.1)

    def test_ref_coverage_identity_skips_absent_sex_chromosome(self, tmp_path):
        """A sex chromosome the assembly has no contig on leaves the
        denominator (an assembly of the other sex cannot hold it); a missing
        autosome still counts 0."""
        refs = {"chr1": 100_000_000, "chr2": 100_000_000,
                "chrX": 100_000_000, "chrY": 50_000_000}
        r = _make_assembly_result(
            tmp_path=tmp_path, ref_lengths_norm=refs,
            classifications=[
                _make_classification("a", "chrom_assigned", 100_000_000, "chr1",
                                     ref_coverage=0.9, seq_identity=0.99),
                _make_classification("x", "chrom_assigned", 100_000_000, "chrX",
                                     ref_coverage=0.9, seq_identity=0.99),
            ])
        # chr1 + chrX scored, chr2 counts 0, chrY left out: 2 x 0.891 / 3
        assert r.ref_coverage_identity == pytest.approx(0.594)

    def test_ref_coverage_identity_counts_sex_chromosomes_when_none_held(self, tmp_path):
        """Without any sex chromosome the exception does not apply: a missing
        chrX counts 0, so an assembly lacking it cannot outrank one with a
        partial chrX."""
        refs = {"chr1": 100_000_000, "chrX": 100_000_000, "chrY": 50_000_000}
        no_x = _make_assembly_result(
            name="no_x", tmp_path=tmp_path, ref_lengths_norm=refs,
            classifications=[_make_classification(
                "a", "chrom_assigned", 100_000_000, "chr1",
                ref_coverage=0.9, seq_identity=1.0)])
        part_x = _make_assembly_result(
            name="part_x", tmp_path=tmp_path, ref_lengths_norm=refs,
            classifications=[
                _make_classification("a", "chrom_assigned", 100_000_000, "chr1",
                                     ref_coverage=0.9, seq_identity=1.0),
                _make_classification("x", "chrom_assigned", 100_000_000, "chrX",
                                     ref_coverage=0.5, seq_identity=1.0),
            ])
        # no_x: 0.9 x 100 / 250 (chrX and chrY count 0)
        assert no_x.ref_coverage_identity == pytest.approx(0.36)
        # part_x: (0.9 + 0.5) x 100 / 200 (chrY left out)
        assert part_x.ref_coverage_identity == pytest.approx(0.7)
        assert part_x.ref_coverage_identity > no_x.ref_coverage_identity

    def test_no_chrom_assigned(self, tmp_path):
        """Assembly with no chrom_assigned contigs."""
        clfs = [
            _make_classification("ctg1", "unclassified", 10_000),
            _make_classification("ctg2", "rDNA", 50_000),
        ]
        r = _make_assembly_result(
            "no_chrom", classifications=clfs,
            ref_lengths_norm={"chr1": 30_000_000},
            tmp_path=tmp_path,
        )
        assert r.n_chrom_assigned == 0
        assert r.mean_identity is None
        assert r.mean_ref_coverage is None

    def test_chrom_ref_coverage(self, tmp_path):
        """Per-ref-chromosome summaries include all ref chromosomes."""
        r = _make_assembly_result(tmp_path=tmp_path)
        assert "chr1" in r.chrom_ref_coverage
        assert "chr2" in r.chrom_ref_coverage
        crs1 = r.chrom_ref_coverage["chr1"]
        assert crs1.n_contigs == 1
        assert crs1.is_chromosome_scale is True

    def test_missing_ref_chromosome(self, tmp_path):
        """Ref chromosomes with no assigned contigs appear with n_contigs=0."""
        clfs = [
            _make_classification("ctg1", "chrom_assigned", 30_000_000, "chr1"),
        ]
        ref_lengths = {"chr1": 30_000_000, "chr2": 25_000_000, "chr3": 20_000_000}
        r = _make_assembly_result(
            classifications=clfs, ref_lengths_norm=ref_lengths, tmp_path=tmp_path,
        )
        assert r.chrom_ref_coverage["chr2"].n_contigs == 0
        assert r.chrom_ref_coverage["chr3"].n_contigs == 0
        assert r.chrom_ref_coverage["chr1"].n_contigs == 1

    def test_organelle_detection(self, tmp_path):
        """chrC_found/chrM_found are yes (one contig), partial (a set) or no."""
        ev = _make_empty_ev()
        base = tmp_path
        clfs = [_make_classification("ctg1", "unclassified", 10_000)]
        for name in ("m1", "m2"):
            c = _make_classification(name, "organelle_partial", 200_000)
            c.assigned_ref_id = "chrM"
            clfs.append(c)
        r = build_assembly_result(
            assembly_name="org",
            assembly_path=base / "org.fa",
            outprefix=base / "org" / "org",
            classifications=clfs,
            qry_lengths={"ctg1": 10_000, "m1": 200_000, "m2": 200_000},
            ref_lengths_norm={},
            ev=ev,
            cobionts_filtered={},
            chrC_contig="chrC_ctg",
            chrM_contig=None,
            rdna_arrays=[],
            depth_stats={},
            chimera_primary_frac=0.8,
            chimera_secondary_frac=0.2,
            summary_tsv=base / "s.tsv",
            segments_tsv=base / "seg.tsv",
            evidence_tsv=base / "ev.tsv",
            macro_blocks_tsv=base / "mb.tsv",
            organelle_ref_cov={"chrC": 0.99, "chrM": 0.93},
        )
        assert (r.chrC_found, r.chrC_n_contigs, r.chrC_ref_cov) == ("yes", 1, 0.99)
        assert (r.chrM_found, r.chrM_n_contigs, r.chrM_ref_cov) == ("partial", 2, 0.93)

        r_none = build_assembly_result(
            assembly_name="none",
            assembly_path=base / "none.fa",
            outprefix=base / "none" / "none",
            classifications=clfs[:1],
            qry_lengths={"ctg1": 10_000},
            ref_lengths_norm={},
            ev=ev,
            cobionts_filtered={},
            chrC_contig=None,
            chrM_contig=None,
            rdna_arrays=[],
            depth_stats={},
            chimera_primary_frac=0.8,
            chimera_secondary_frac=0.2,
            summary_tsv=base / "s.tsv",
            segments_tsv=base / "seg.tsv",
            evidence_tsv=base / "ev.tsv",
            macro_blocks_tsv=base / "mb.tsv",
            organelle_ref_cov={"chrM": 0.4},
        )
        assert (r_none.chrM_found, r_none.chrM_n_contigs, r_none.chrM_ref_cov) == ("no", 0, None)

    def test_cobiont_metrics(self, tmp_path):
        clfs = [
            _make_classification(
                "ctg1", "cobiont", 50_000,
                cobiont_sci="E. coli", cobiont_taxid=562,
            ),
            _make_classification(
                "ctg2", "cobiont", 30_000,
                cobiont_sci="E. coli", cobiont_taxid=562,
            ),
            _make_classification(
                "ctg3", "cobiont", 20_000,
                cobiont_sci="S. aureus", cobiont_taxid=1280,
            ),
        ]
        r = _make_assembly_result(
            classifications=clfs, ref_lengths_norm={}, tmp_path=tmp_path,
        )
        assert r.n_cobionts == 3
        assert r.total_cobiont_bp == 100_000
        assert r.n_unique_cobiont_species == 2

    def test_telomere_counts(self, tmp_path):
        clfs = [
            _make_classification(
                "ctg1", "chrom_assigned", 30_000_000, "chr1",
                has_5p_telomere=True, has_3p_telomere=True,
            ),
            _make_classification(
                "ctg2", "chrom_assigned", 25_000_000, "chr2",
                has_5p_telomere=True, has_3p_telomere=False,
            ),
            _make_classification(
                "ctg3", "chrom_assigned", 20_000_000, "chr3",
                has_5p_telomere=False, has_3p_telomere=False,
            ),
        ]
        r = _make_assembly_result(
            classifications=clfs,
            ref_lengths_norm={"chr1": 30_000_000, "chr2": 25_000_000, "chr3": 20_000_000},
            tmp_path=tmp_path,
        )
        assert r.n_with_both_telomeres == 1
        assert r.n_with_any_telomere == 2


# ---------------------------------------------------------------------------
# write_comparison_summary_tsv
# ---------------------------------------------------------------------------
class TestWriteComparisonSummaryTsv:
    def test_writes_correct_columns(self, tmp_path):
        r = _make_assembly_result("asm1", tmp_path=tmp_path)
        out = tmp_path / "comparison.tsv"
        write_comparison_summary_tsv(out, [r])

        lines = out.read_text().strip().split("\n")
        header = lines[0].split("\t")
        assert header[0] == "assembly"
        assert "n50" in header
        assert "mean_identity" in header
        assert "ref_coverage_identity" in header
        assert len(lines) == 2  # header + 1 data row

    def test_multiple_assemblies(self, tmp_path):
        r1 = _make_assembly_result("asm1", tmp_path=tmp_path)
        r2 = _make_assembly_result("asm2", tmp_path=tmp_path)
        out = tmp_path / "comparison.tsv"
        write_comparison_summary_tsv(out, [r1, r2])

        lines = out.read_text().strip().split("\n")
        assert len(lines) == 3  # header + 2 data rows
        assert lines[1].startswith("asm1\t")
        assert lines[2].startswith("asm2\t")

    def test_column_values(self, tmp_path):
        r = _make_assembly_result("asm1", tmp_path=tmp_path)
        out = tmp_path / "comparison.tsv"
        write_comparison_summary_tsv(out, [r])

        lines = out.read_text().strip().split("\n")
        header = lines[0].split("\t")
        data = lines[1].split("\t")
        col_map = dict(zip(header, data))
        assert col_map["assembly"] == "asm1"
        assert int(col_map["total_contigs"]) == 4
        assert int(col_map["n_chrom_assigned"]) == 2


# ---------------------------------------------------------------------------
# rDNA totals: array spans on chromosome contigs and on all others
# ---------------------------------------------------------------------------
def _rdna_array(array_id: str, contig: str, start: int, end: int) -> RdnaArray:
    return RdnaArray(
        array_id=array_id, contig=contig, start=start, end=end, strand="+", loci=[],
        n_total=1, n_full=1, n_partial=0, n_fragment=0,
        identity_median=0.99, identity_min=0.99, identity_max=0.99,
    )


def _rdna_columns(tmp_path, classifications, rdna_arrays) -> dict:
    r = _make_assembly_result("asm1", classifications, tmp_path=tmp_path,
                              rdna_arrays=rdna_arrays)
    out = tmp_path / "comparison.tsv"
    write_comparison_summary_tsv(out, [r])
    header, data = out.read_text().strip().split("\n")
    row = dict(zip(header.split("\t"), data.split("\t")))
    assert "rdna_bp" not in row
    return {k: row[k] for k in ("n_rdna", "rdna_contig_bp", "n_rdna_arrays",
                                "rdna_chr_bp", "rdna_other_bp")}


class TestRdnaTotals:
    def _contigs(self):
        return [
            _make_classification("ctg1", "chrom_assigned", 30_000_000, "chr1"),
            _make_classification("ctg2", "chrom_fragment", 2_000_000),
            _make_classification("ctg3", "rDNA", 500_000),
            _make_classification("ctg4", "unplaced", 100_000),
        ]

    def test_arrays_on_chromosomes_and_rdna_contigs(self, tmp_path):
        """Arrays on chrom_assigned and chrom_fragment contigs count as Chr,
        arrays on every other contig as Other, by span, not contig length."""
        arrays = [
            _rdna_array("array_1", "ctg1", 1_000_000, 3_000_000),  # NOR: 2 Mb
            _rdna_array("array_2", "ctg2", 0, 250_000),
            _rdna_array("array_3", "ctg3", 10_000, 480_000),
            _rdna_array("array_4", "ctg4", 0, 40_000),
        ]
        cols = _rdna_columns(tmp_path, self._contigs(), arrays)
        assert cols == {
            "n_rdna": "1",
            "rdna_contig_bp": "500000",
            "n_rdna_arrays": "4",
            "rdna_chr_bp": str(2_000_000 + 250_000),
            "rdna_other_bp": str(470_000 + 40_000),
        }

    def test_no_arrays_on_chromosomes(self, tmp_path):
        arrays = [_rdna_array("array_1", "ctg3", 0, 500_000)]
        cols = _rdna_columns(tmp_path, self._contigs(), arrays)
        assert cols["rdna_chr_bp"] == "0"
        assert cols["rdna_other_bp"] == "500000"
        assert cols["rdna_contig_bp"] == "500000"

    def test_no_arrays(self, tmp_path):
        cols = _rdna_columns(tmp_path, self._contigs(), [])
        assert cols == {"n_rdna": "1", "rdna_contig_bp": "500000", "n_rdna_arrays": "0",
                        "rdna_chr_bp": "0", "rdna_other_bp": "0"}

    def test_spans_empty_without_the_consensus_step(self, tmp_path):
        """rdna_arrays=None (the consensus step did not run): the spans are
        unknown, not zero."""
        cols = _rdna_columns(tmp_path, self._contigs(), None)
        assert cols["rdna_chr_bp"] == "" and cols["rdna_other_bp"] == ""
        assert cols["rdna_contig_bp"] == "500000"

    def test_array_on_unknown_contig_is_other(self):
        from dnadis.output.comparison import rdna_array_bp
        arrays = [_rdna_array("array_1", "missing", 0, 1_000)]
        assert rdna_array_bp(arrays, self._contigs()) == (0, 1_000)


# ---------------------------------------------------------------------------
# write_chromosome_completeness_tsv
# ---------------------------------------------------------------------------
class TestWriteChromosomeCompletenessTsv:
    def test_complete_matrix(self, tmp_path):
        """Every (ref, assembly) pair has a row, including missing assignments."""
        ref_lengths = {"chr1": 30_000_000, "chr2": 25_000_000}

        # asm1 has chr1 assigned, asm2 has chr2 assigned
        clfs1 = [_make_classification("ctg1", "chrom_assigned", 30_000_000, "chr1")]
        clfs2 = [_make_classification("ctg2", "chrom_assigned", 25_000_000, "chr2")]

        r1 = _make_assembly_result("asm1", clfs1, ref_lengths_norm=ref_lengths, tmp_path=tmp_path)
        r2 = _make_assembly_result("asm2", clfs2, ref_lengths_norm=ref_lengths, tmp_path=tmp_path)

        out = tmp_path / "completeness.tsv"
        write_chromosome_completeness_tsv(out, [r1, r2], ref_lengths)

        lines = out.read_text().strip().split("\n")
        header = lines[0].split("\t")
        assert header[0] == "ref_id"
        # 2 refs × 2 assemblies = 4 data rows
        assert len(lines) == 5  # header + 4 data rows

    def test_missing_assignment_has_zero(self, tmp_path):
        """Assembly without a ref chromosome gets n_contigs=0."""
        ref_lengths = {"chr1": 30_000_000, "chr2": 25_000_000}
        clfs = [_make_classification("ctg1", "chrom_assigned", 30_000_000, "chr1")]
        r = _make_assembly_result("asm1", clfs, ref_lengths_norm=ref_lengths, tmp_path=tmp_path)

        out = tmp_path / "completeness.tsv"
        write_chromosome_completeness_tsv(out, [r], ref_lengths)

        lines = out.read_text().strip().split("\n")
        header = lines[0].split("\t")
        # Find the chr2 row
        data_rows = [dict(zip(header, l.split("\t"))) for l in lines[1:]]
        chr2_rows = [d for d in data_rows if d["ref_id"] == "chr2"]
        assert len(chr2_rows) == 1
        assert chr2_rows[0]["n_contigs"] == "0"
        assert chr2_rows[0]["is_chromosome_scale"] == "no"

    def test_n_collapsed_empty_when_not_assessed(self, tmp_path):
        """n_collapsed is empty without window depths (collapsed_bp None),
        as n_chr_collapsed is, and a count once assessed."""
        ref_lengths = {"chr1": 30_000_000, "chr2": 25_000_000}

        def rows(collapsed):
            c = _make_classification("ctg1", "chrom_assigned", 30_000_000, "chr1")
            c.collapsed_bp = collapsed
            r = _make_assembly_result("asm1", [c], ref_lengths_norm=ref_lengths,
                                      tmp_path=tmp_path)
            out = tmp_path / "completeness.tsv"
            write_chromosome_completeness_tsv(out, [r], ref_lengths)
            lines = out.read_text().splitlines()  # strip() would drop an empty last field
            header = lines[0].split("\t")
            return {d["ref_id"]: d["n_collapsed"]
                    for d in (dict(zip(header, l.split("\t"))) for l in lines[1:])}

        assert rows(None) == {"chr1": "", "chr2": ""}
        assert rows(20_000_000) == {"chr1": "1", "chr2": "0"}

    def test_split_and_multi_copy_states(self, tmp_path):
        """Tiling anchors make a split chromosome; overlapping ones add copies."""
        ref_lengths = {"chr1": 30_000_000, "chr2": 25_000_000}
        clfs = [
            _anchor("p", 1, True, False), _anchor("q", 1, False, True),
            _anchor("h1", 1, True, True), _anchor("h2", 2, True, True),
        ]
        for c in clfs[2:]:
            c.assigned_ref_id = "chr2"
        r = _make_assembly_result("asm1", clfs, ref_lengths_norm=ref_lengths, tmp_path=tmp_path)

        out = tmp_path / "completeness.tsv"
        write_chromosome_completeness_tsv(out, [r], ref_lengths)
        lines = out.read_text().strip().split("\n")
        header = lines[0].split("\t")
        rows = {d["ref_id"]: d for d in (dict(zip(header, l.split("\t"))) for l in lines[1:])}
        assert (rows["chr1"]["state"], rows["chr1"]["n_copies"]) == ("split", "1")
        assert (rows["chr2"]["state"], rows["chr2"]["n_copies"]) == ("T2T", "2")

        summary = tmp_path / "summary.tsv"
        write_comparison_summary_tsv(summary, [r])
        s_lines = summary.read_text().strip().split("\n")
        data = dict(zip(s_lines[0].split("\t"), s_lines[1].split("\t")))
        assert (data["n_chr_t2t"], data["n_chr_split"], data["n_chr_multi_copy"]) == ("1", "1", "1")

    def test_gapped_state_and_gap_columns(self, tmp_path):
        """A telomere-to-telomere contig with scaffold gaps is counted as
        gapped, and the summary reports gaps and the gap-free contig N50."""
        ref_lengths = {"chr1": 30_000_000, "chr2": 25_000_000}
        c1 = _anchor("g", 1, True, True)
        c1.contig_len = 30_000_000
        c1.n_gaps, c1.gap_bp = 2, 200
        c2 = _anchor("t", 1, True, True)
        c2.assigned_ref_id, c2.contig_len = "chr2", 25_000_000
        gaps = {"g": [(10_000_000, 10_000_100), (20_000_000, 20_000_100)]}
        r = _make_assembly_result("asm1", [c1, c2],
                                  qry_lengths={"g": 30_000_000, "t": 25_000_000},
                                  ref_lengths_norm=ref_lengths, tmp_path=tmp_path,
                                  qry_gaps=gaps)
        assert (r.n_gaps, r.gap_bp) == (2, 200)
        assert r.n50 == 30_000_000
        # Pieces: 25 Mb, then 10 Mb and two 9.9999 Mb pieces of the gapped contig.
        assert (r.contig_n50, r.contig_l50) == (10_000_000, 2)

        out = tmp_path / "completeness.tsv"
        write_chromosome_completeness_tsv(out, [r], ref_lengths)
        lines = out.read_text().strip().split("\n")
        header = lines[0].split("\t")
        rows = {d["ref_id"]: d for d in (dict(zip(header, l.split("\t"))) for l in lines[1:])}
        assert (rows["chr1"]["state"], rows["chr1"]["n_gaps"]) == ("gapped", "2")
        assert (rows["chr2"]["state"], rows["chr2"]["n_gaps"]) == ("T2T", "0")

        summary = tmp_path / "summary.tsv"
        write_comparison_summary_tsv(summary, [r])
        s_lines = summary.read_text().strip().split("\n")
        data = dict(zip(s_lines[0].split("\t"), s_lines[1].split("\t")))
        assert (data["n_chr_t2t"], data["n_chr_gapped"]) == ("1", "1")
        assert (data["n_gaps"], data["gap_bp"], data["contig_n50"]) == ("2", "200", "10000000")

    def test_gapless_contig_n50_equals_n50(self, tmp_path):
        r = _make_assembly_result(tmp_path=tmp_path)
        assert (r.contig_n50, r.contig_l50, r.n_gaps) == (r.n50, r.l50, 0)

    def test_single_assembly(self, tmp_path):
        ref_lengths = {"chr1": 30_000_000}
        clfs = [_make_classification("ctg1", "chrom_assigned", 30_000_000, "chr1")]
        r = _make_assembly_result("asm1", clfs, ref_lengths_norm=ref_lengths, tmp_path=tmp_path)

        out = tmp_path / "completeness.tsv"
        write_chromosome_completeness_tsv(out, [r], ref_lengths)

        lines = out.read_text().strip().split("\n")
        assert len(lines) == 2  # header + 1 row
        header = lines[0].split("\t")
        data = dict(zip(header, lines[1].split("\t")))
        assert data["ref_id"] == "chr1"
        assert data["assembly"] == "asm1"
        assert int(data["n_contigs"]) == 1

    def test_nuclear_only_and_original_ids(self, tmp_path):
        """Scaffolds/organelles are dropped; ref_id uses the reference's spelling."""
        ref_lengths = {"chr01": 30_000_000, "scaffold_15": 400_000, "chrM": 500_000}
        clfs = [_make_classification("ctg1", "chrom_assigned", 30_000_000, "chr01")]
        r = _make_assembly_result("asm1", clfs, ref_lengths_norm=ref_lengths, tmp_path=tmp_path)

        out = tmp_path / "completeness.tsv"
        write_chromosome_completeness_tsv(
            out, [r], ref_lengths,
            {"chr01": "Chr01", "scaffold_15": "scaffold_15", "chrM": "chrM"},
        )

        lines = out.read_text().strip().split("\n")
        header = lines[0].split("\t")
        rows = [dict(zip(header, l.split("\t"))) for l in lines[1:]]
        assert [d["ref_id"] for d in rows] == ["Chr01"]


# ---------------------------------------------------------------------------
# parse_compleasm_summary
# ---------------------------------------------------------------------------
class TestParseCompleasmSummary:
    def test_parse_valid_summary(self, tmp_path):
        from dnadis.detection.compleasm import parse_compleasm_summary

        summary = tmp_path / "summary.txt"
        summary.write_text(
            "## lineage: eukaryota_odb12\n"
            "S:85.27%, 110\n"
            "D:6.98%, 9\n"
            "F:3.88%, 5\n"
            "I:0.78%, 1\n"
            "M:3.10%, 4\n"
            "N:129\n"
        )
        result = parse_compleasm_summary(summary)
        assert result is not None
        assert result.lineage == "eukaryota_odb12"
        assert result.n_total == 129
        assert result.n_single == 110
        assert result.n_duplicated == 9
        assert result.n_fragmented == 5
        assert result.n_interspersed == 1
        assert result.n_missing == 4
        assert result.pct_single == pytest.approx(85.27)
        assert result.pct_duplicated == pytest.approx(6.98)
        assert result.pct_missing == pytest.approx(3.10)
        assert result.summary_path == summary

    def test_parse_missing_file(self, tmp_path):
        from dnadis.detection.compleasm import parse_compleasm_summary

        result = parse_compleasm_summary(tmp_path / "nonexistent.txt")
        assert result is None

    def test_parse_all_missing(self, tmp_path):
        from dnadis.detection.compleasm import parse_compleasm_summary

        summary = tmp_path / "summary.txt"
        summary.write_text(
            "## lineage: viridiplantae_odb12\n"
            "S:0.00%, 0\n"
            "D:0.00%, 0\n"
            "F:0.00%, 0\n"
            "I:0.00%, 0\n"
            "M:100.00%, 129\n"
            "N:129\n"
        )
        result = parse_compleasm_summary(summary)
        assert result is not None
        assert result.n_missing == 129
        assert result.pct_missing == pytest.approx(100.0)
        assert result.n_single == 0


# ---------------------------------------------------------------------------
# Compleasm columns in comparison TSV
# ---------------------------------------------------------------------------
class TestComparisonWithCompleasm:
    def _read_tsv_rows(self, path):
        """Read TSV and return (header, [row_dicts]) preserving empty trailing columns."""
        lines = path.read_text().rstrip("\n").split("\n")
        header = lines[0].split("\t")
        rows = []
        for line in lines[1:]:
            # Pad short rows with empty strings to match header length
            vals = line.split("\t")
            vals += [""] * (len(header) - len(vals))
            rows.append(dict(zip(header, vals)))
        return header, rows

    def test_compleasm_columns_present(self, tmp_path):
        compleasm = CompleasmResult(
            lineage="eukaryota_odb12", n_total=129,
            n_single=110, n_duplicated=9, n_fragmented=5,
            n_interspersed=1, n_missing=4,
            pct_single=85.27, pct_duplicated=6.98, pct_fragmented=3.88,
            pct_interspersed=0.78, pct_missing=3.10,
            summary_path=tmp_path / "summary.txt",
        )
        r = _make_assembly_result("asm1", tmp_path=tmp_path)
        r.compleasm_chrs = compleasm
        r.compleasm_non_chrs = None

        out = tmp_path / "comparison.tsv"
        write_comparison_summary_tsv(out, [r])

        header, rows = self._read_tsv_rows(out)
        data = rows[0]

        assert "compleasm_lineage" in header
        assert "compleasm_chrs_S" in header
        assert "compleasm_non_chrs_S" in header
        assert data["compleasm_lineage"] == "eukaryota_odb12"
        assert data["compleasm_chrs_S"] == "85.27"
        assert data["compleasm_non_chrs_S"] == ""  # None result

    def test_no_compleasm_empty_columns(self, tmp_path):
        r = _make_assembly_result("asm1", tmp_path=tmp_path)
        out = tmp_path / "comparison.tsv"
        write_comparison_summary_tsv(out, [r])

        header, rows = self._read_tsv_rows(out)
        data = rows[0]

        assert data["compleasm_lineage"] == ""
        assert data["compleasm_chrs_S"] == ""


def test_contig_summary_writes_gap_columns(tmp_path):
    """contig_summary.tsv carries n_gaps and gap_bp after length."""
    from dnadis.output.tsv_output import write_contig_summary_tsv

    gapped = _make_classification("g", "chrom_assigned", 1_000)
    gapped.n_gaps, gapped.gap_bp = 2, 150
    clean = _make_classification("c", "chrom_assigned", 1_000)
    out = tmp_path / "x.contig_summary.tsv"
    write_contig_summary_tsv(
        out, [gapped, clean], {}, {"g": 1_000, "c": 1_000},
        {}, {}, {}, {}, {}, {}, {}, {}, {}, {}, {}, {}, {},
        chr_like_minlen=500, chimera_primary_frac=0.8, chimera_secondary_frac=0.2,
        assign_min_frac=0.1, assign_min_ratio=1.0,
    )
    lines = out.read_text().strip().split("\n")
    header = lines[0].split("\t")
    assert header[header.index("length") + 1:header.index("length") + 3] == ["n_gaps", "gap_bp"]
    rows = {d["original_name"]: d for d in (dict(zip(header, l.split("\t"))) for l in lines[1:])}
    assert (rows["g"]["n_gaps"], rows["g"]["gap_bp"]) == ("2", "150")
    assert (rows["c"]["n_gaps"], rows["c"]["gap_bp"]) == ("0", "0")


def test_contig_summary_writes_organelle_layout(tmp_path):
    """organelle_origin gives the contig position written first and its
    strand, organelle_layout how it was set, organelle_ssc the isomer."""
    from dnadis.models import OrganelleLayout
    from dnadis.output.tsv_output import write_contig_summary_tsv

    circ = _make_classification("circ", "organelle_complete", 1_000)
    circ.organelle_layout = OrganelleLayout(True, 300, circle=True, basis="refseq",
                                            ssc_status="opposite_to_reference")
    unit = _make_classification("cat", "organelle_complete", 1_000)
    unit.organelle_unit = (100, 600, False)
    unit.organelle_layout = OrganelleLayout(False, 50, circle=True, ssc_status="as_reference")
    part = _make_classification("part", "organelle_partial", 1_000)
    part.organelle_layout = OrganelleLayout(True)
    # A unit read along the reference's minus strand, written as assembled
    asm = _make_classification("asm", "organelle_complete", 1_000)
    asm.organelle_unit = (100, 600, True)
    asm.organelle_layout = OrganelleLayout(False, circle=True, basis="assembled")
    out = tmp_path / "x.contig_summary.tsv"
    write_contig_summary_tsv(
        out, [circ, unit, part, asm], {},
        {"circ": 1_000, "cat": 1_000, "part": 1_000, "asm": 1_000},
        {}, {}, {}, {}, {}, {}, {}, {}, {}, {}, {}, {}, {},
        chr_like_minlen=500, chimera_primary_frac=0.8, chimera_secondary_frac=0.2,
        assign_min_frac=0.1, assign_min_ratio=1.0,
    )
    lines = out.read_text().strip().split("\n")
    header = lines[0].split("\t")
    rows = {d["original_name"]: d for d in (dict(zip(header, l.split("\t"))) for l in lines[1:])}
    got = {k: (v["organelle_unit"], v["organelle_origin"], v["organelle_layout"],
               v["organelle_ssc"])
           for k, v in rows.items()}
    assert got == {"circ": ("", "700(-)", "refseq", "opposite_to_reference"),
                   "cat": ("101-600(+)", "151(+)", "reference", "as_reference"),
                   "part": ("", "1000(-)", "reference", ""),
                   # organelle_unit gives the strand the unit is written on
                   "asm": ("101-600(+)", "101(+)", "assembled", "")}


def test_cut_concatemer_bp_accounting(tmp_path):
    """A cut unit counts as organelle_complete bp, the rest of its concatemer as organelle fragment."""
    c = _make_classification("cat", "organelle_complete", 1_000_000)
    c.assigned_ref_id = "chrC"
    c.organelle_unit = (100, 140_100, False)
    base = tmp_path
    r = build_assembly_result(
        assembly_name="cc", assembly_path=base / "cc.fa", outprefix=base / "cc" / "cc",
        classifications=[c], qry_lengths={"cat": 1_000_000}, ref_lengths_norm={},
        ev=_make_empty_ev(), cobionts_filtered={}, chrC_contig="cat", chrM_contig=None,
        rdna_arrays=[], depth_stats={}, chimera_primary_frac=0.8, chimera_secondary_frac=0.2,
        summary_tsv=base / "s.tsv", segments_tsv=base / "seg.tsv",
        evidence_tsv=base / "ev.tsv", macro_blocks_tsv=base / "mb.tsv",
    )
    assert r.classification_bp["organelle_complete"] == 140_000
    assert r.classification_bp["organelle_fragment"] == 860_000


def test_contig_summary_writes_telomere_status_columns_last(tmp_path):
    """Per-end telomere statuses are the last contig_summary columns."""
    from dnadis.output.tsv_output import write_contig_summary_tsv

    c = _make_classification("t", "chrom_assigned", 1_000)
    c.telomere_5p_status, c.telomere_3p_status = "present", "wrong_strand"
    out = tmp_path / "x.contig_summary.tsv"
    write_contig_summary_tsv(
        out, [c], {}, {"t": 1_000},
        {}, {}, {}, {}, {}, {}, {}, {}, {}, {}, {}, {}, {},
        chr_like_minlen=500, chimera_primary_frac=0.8, chimera_secondary_frac=0.2,
        assign_min_frac=0.1, assign_min_ratio=1.0,
    )
    header, row = (l.split("\t") for l in out.read_text().strip().split("\n"))
    assert header[-2:] == ["telomere_5p_status", "telomere_3p_status"]
    assert row[-2:] == ["present", "wrong_strand"]
    assert len(row) == len(header)


# ---------------------------------------------------------------------------
# Collapsed copies (collapsed_bp from read depth)
# ---------------------------------------------------------------------------
class TestCollapsedCopies:
    def _clfs(self):
        # chr1: one copy collapsed over 80% of its length; chr2: two copies,
        # the second in two pieces of which only one is collapsed (40% of it).
        a = _anchor("a", 1, True, True)
        a.contig_len, a.collapsed_bp = 1_000_000, 800_000
        b1 = _make_classification("b1", assigned_ref_id="chr2")
        b1.ref_copy, b1.collapsed_bp = 1, 10_000
        b2 = _make_classification("b2", assigned_ref_id="chr2")
        b2.ref_copy, b2.collapsed_bp = 2, 800_000
        b3 = _make_classification("b3", assigned_ref_id="chr2")
        b3.ref_copy, b3.collapsed_bp = 2, 0
        b3.contig_len = 1_000_000
        frag = _make_classification("f", "chrom_fragment", 100_000)
        frag.collapsed_bp = 50_000
        return [a, b1, b2, b3, frag]

    def test_n_collapsed_copies(self):
        from dnadis.analysis.copy_number import n_collapsed_copies as _n_collapsed_copies

        a, b1, b2, b3, _ = self._clfs()
        assert _n_collapsed_copies([a]) == 1
        assert _n_collapsed_copies([b1, b2, b3]) == 0
        b3.collapsed_bp = 300_000  # 1.1 of 2 Mb
        assert _n_collapsed_copies([b1, b2, b3]) == 1
        b1.collapsed_bp = b2.collapsed_bp = b3.collapsed_bp = None  # no read depth
        assert _n_collapsed_copies([b1, b2, b3]) == 0

    def test_result_and_tsvs(self, tmp_path):
        clfs = self._clfs()
        r = _make_assembly_result(
            classifications=clfs, tmp_path=tmp_path,
            ref_lengths_norm={"chr1": 1_000_000, "chr2": 1_000_000})
        assert r.collapsed_bp == 800_000 + 10_000 + 800_000 + 50_000
        assert r.chrom_ref_coverage["chr1"].n_collapsed == 1
        assert r.chrom_ref_coverage["chr2"].n_collapsed == 0
        r.single_copy_depth = 21.5

        out = tmp_path / "comparison_summary.tsv"
        write_comparison_summary_tsv(out, [r])
        header, row = (line.split("\t") for line in out.read_text().splitlines())
        got = dict(zip(header, row))
        assert got["n_chr_collapsed"] == "1"
        assert got["single_copy_depth"] == "21.50"
        assert got["collapsed_bp"] == str(r.collapsed_bp)

        out = tmp_path / "chromosome_completeness.tsv"
        write_chromosome_completeness_tsv(
            out, [r], {"chr1": 1_000_000, "chr2": 1_000_000, "chr3": 1_000_000})
        lines = [line.split("\t") for line in out.read_text().splitlines()]
        col = lines[0].index("n_collapsed")
        assert {row[0]: row[col] for row in lines[1:]} == {"chr1": "1", "chr2": "0", "chr3": "0"}

    def test_no_read_depth_leaves_columns_empty(self, tmp_path):
        r = _make_assembly_result(tmp_path=tmp_path)
        assert r.collapsed_bp is None and r.single_copy_depth is None
        out = tmp_path / "comparison_summary.tsv"
        write_comparison_summary_tsv(out, [r])
        header, row = (line.split("\t") for line in out.read_text().splitlines())
        got = dict(zip(header, row))
        assert got["collapsed_bp"] == "" and got["single_copy_depth"] == ""
        assert got["n_chr_collapsed"] == ""


# ---------------------------------------------------------------------------
# Chromosome window-depth histogram (comparison report, Read Depth)
# ---------------------------------------------------------------------------

def _depth_result(tmp_path, name, windows, classes):
    """Minimal stand-in for AssemblyResult: classifications plus a mosdepth
    regions.bed.gz written from (contig, start, end, depth) windows."""
    import gzip
    from types import SimpleNamespace
    bed = tmp_path / f"{name}.regions.bed.gz"
    with gzip.open(bed, "wt") as fh:
        for contig, start, end, depth in windows:
            fh.write(f"{contig}\t{start}\t{end}\t{depth}\n")
    clfs = [SimpleNamespace(original_name=c, classification=k) for c, k in classes.items()]
    return SimpleNamespace(assembly_name=name, classifications=clfs, depth_regions_bed=bed)


def _read_hist(path):
    import csv
    return list(csv.DictReader(path.open(), delimiter="\t"))


def test_depth_hist_bins_chromosome_windows_by_bp(tmp_path):
    from dnadis.output.comparison import write_chromosome_depth_hist_tsv
    # chr1: 8 windows at 30x, one short end window at 10.3x, one collapsed
    # window at 5000x; the plastome contig and debris are left out.
    windows = [("chr1", i * 1000, (i + 1) * 1000, 30.0) for i in range(8)]
    windows += [("chr1", 8000, 8100, 10.3), ("chr1", 8100, 9100, 5000.0),
                ("ptg_chrC", 0, 1000, 9000.0), ("debris", 0, 1000, 1.0)]
    r = _depth_result(tmp_path, "asm", windows,
                      {"chr1": "chrom_assigned", "ptg_chrC": "organelle_complete",
                       "debris": "chrom_debris"})
    out = tmp_path / "hist.tsv"
    assert write_chromosome_depth_hist_tsv(out, [r])
    rows = _read_hist(out)
    # width 1 (3 x 30 = 90 bins fit under the cap): bins centered on 0..90, + overflow
    assert len(rows) == 92
    assert {float(x["median_depth"]) for x in rows} == {30.0}
    assert sum(int(x["bp"]) for x in rows) == 9100           # chr1 only
    assert float(rows[0]["depth_lo"]) == 0.0
    assert (float(rows[30]["depth_lo"]), float(rows[30]["depth_hi"])) == (29.5, 30.5)
    assert int(rows[30]["bp"]) == 8000
    assert int(rows[10]["bp"]) == 100                        # weighted by bp
    over = rows[-1]
    assert over["depth_hi"] == "Inf" and float(over["depth_lo"]) == 90.5
    assert int(over["bp"]) == 1000                           # the 5000x window


def test_depth_hist_widens_bins_at_high_depth(tmp_path):
    from dnadis.output.comparison import DEPTH_HIST_MAX_BINS, write_chromosome_depth_hist_tsv
    r = _depth_result(tmp_path, "asm", [("chr1", 0, 1000, 250.0)], {"chr1": "chrom_assigned"})
    out = tmp_path / "hist.tsv"
    assert write_chromosome_depth_hist_tsv(out, [r])
    rows = _read_hist(out)
    widths = {float(x["depth_hi"]) - float(x["depth_lo"]) for x in rows[1:-1]}
    assert widths == {3.0}                                   # 750 / 300 -> 3
    assert len(rows) - 1 <= DEPTH_HIST_MAX_BINS + 1


def test_depth_hist_skips_assemblies_without_depth(tmp_path):
    from types import SimpleNamespace
    from dnadis.output.comparison import write_chromosome_depth_hist_tsv
    no_reads = SimpleNamespace(assembly_name="noreads", depth_regions_bed=None,
                               classifications=[SimpleNamespace(original_name="chr1",
                                                                classification="chrom_assigned")])
    out = tmp_path / "hist.tsv"
    assert not write_chromosome_depth_hist_tsv(out, [no_reads])
    assert not out.exists()
    with_reads = _depth_result(tmp_path, "asm", [("chr1", 0, 1000, 20.0)],
                               {"chr1": "chrom_assigned"})
    assert write_chromosome_depth_hist_tsv(out, [no_reads, with_reads])
    assert {x["assembly"] for x in _read_hist(out)} == {"asm"}


def test_weighted_median_uses_window_lengths():
    from dnadis.output.comparison import _weighted_median
    assert _weighted_median({10.0: 100, 36.0: 1000}) == 36.0
    assert _weighted_median({5.0: 3, 1.0: 1, 9.0: 1}) == 5.0
    assert _weighted_median({}) == 0.0


def test_depth_hist_records_window_size(tmp_path):
    from dnadis.output.comparison import write_chromosome_depth_hist_tsv
    windows = [("chr1", i * 500, (i + 1) * 500, 20.0) for i in range(5)] + [("chr1", 2500, 2600, 20.0)]
    r = _depth_result(tmp_path, "asm", windows, {"chr1": "chrom_assigned"})
    out = tmp_path / "hist.tsv"
    assert write_chromosome_depth_hist_tsv(out, [r])
    assert {x["window_bp"] for x in _read_hist(out)} == {"500"}   # the short end window aside


def test_depth_hist_removes_stale_file_and_warns(tmp_path, caplog):
    import logging
    from types import SimpleNamespace
    from dnadis.output.comparison import write_chromosome_depth_hist_tsv
    out = tmp_path / "hist.tsv"
    out.write_text("left by an earlier run\n")
    no_chroms = _depth_result(tmp_path, "nochr", [("ctg1", 0, 1000, 20.0)], {"ctg1": "chrom_debris"})
    zero = _depth_result(tmp_path, "zero", [("chr1", 0, 1000, 0.0)], {"chr1": "chrom_assigned"})
    no_reads = SimpleNamespace(assembly_name="noreads", depth_regions_bed=None, classifications=[])
    with caplog.at_level(logging.WARNING):
        assert not write_chromosome_depth_hist_tsv(out, [no_chroms, zero, no_reads])
    assert not out.exists()
    text = caplog.text
    assert "nochr" in text and "zero" in text and "noreads" not in text
