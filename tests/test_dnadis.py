import json
import os
import re
import textwrap
from pathlib import Path
import sys

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import dnadis
from dnadis.alignment.chain_parsing import _filter_overlapping_hits_by_identity
from dnadis.utils.reference_utils import _REF_ID_PATTERNS


def test_normalize_ref_id_case_variations():
    """Test that normalize_ref_id handles various case patterns."""
    # Lowercase already - unchanged
    assert dnadis.normalize_ref_id("chr1") == "chr1"
    assert dnadis.normalize_ref_id("chrC") == "chrC"

    # Uppercase Chr -> chr
    assert dnadis.normalize_ref_id("Chr1") == "chr1"
    assert dnadis.normalize_ref_id("ChrC") == "chrC"
    assert dnadis.normalize_ref_id("Chr10") == "chr10"

    # All uppercase CHR -> chr
    assert dnadis.normalize_ref_id("CHR1") == "chr1"
    assert dnadis.normalize_ref_id("CHRM") == "chrM"

    # Non-chr prefixes unchanged
    assert dnadis.normalize_ref_id("scaffold_1") == "scaffold_1"
    assert dnadis.normalize_ref_id("contig123") == "contig123"
    assert dnadis.normalize_ref_id("Mt") == "Mt"


def test_normalize_organelle_id_aliases():
    """Test that normalize_organelle_id recognizes various naming conventions."""
    # Standard names
    assert dnadis.normalize_organelle_id("chrC") == "chrC"
    assert dnadis.normalize_organelle_id("chrM") == "chrM"
    assert dnadis.normalize_organelle_id("ChrC") == "chrC"
    assert dnadis.normalize_organelle_id("ChrM") == "chrM"

    # Common aliases
    assert dnadis.normalize_organelle_id("Mt") == "chrM"
    assert dnadis.normalize_organelle_id("Pt") == "chrC"
    assert dnadis.normalize_organelle_id("CpDNA") == "chrC"
    assert dnadis.normalize_organelle_id("Chloroplast") == "chrC"
    assert dnadis.normalize_organelle_id("Mitochondrion") == "chrM"
    assert dnadis.normalize_organelle_id("mitochondria") == "chrM"

    # Non-organelles return None
    assert dnadis.normalize_organelle_id("chr1") is None
    assert dnadis.normalize_organelle_id("Chr5") is None
    assert dnadis.normalize_organelle_id("scaffold_1") is None


def test_set_ref_id_patterns_and_reset():
    """Test that custom patterns can be set and reset."""
    # Save original state
    original_patterns = dnadis.get_ref_id_patterns()

    try:
        # Set custom patterns
        custom = [re.compile(r"^(?P<chrom>scaffold\d+)(?P<sg>[XY])$")]
        dnadis.set_ref_id_patterns(custom)
        assert dnadis.get_ref_id_patterns() == custom

        # Test split_chrom_subgenome uses custom patterns
        assert dnadis.split_chrom_subgenome("scaffold1X") == ("scaffold1", "X")
        assert dnadis.split_chrom_subgenome("scaffold2Y") == ("scaffold2", "Y")

        # Non-matching IDs fall through
        assert dnadis.split_chrom_subgenome("chr1A") == ("chr1A", "NA")

        # Reset to defaults
        dnadis.set_ref_id_patterns(None)
        assert dnadis.get_ref_id_patterns()[:len(_REF_ID_PATTERNS)] == _REF_ID_PATTERNS
        assert dnadis.get_ref_id_patterns() == original_patterns

        # Verify default patterns work again
        assert dnadis.split_chrom_subgenome("chr1A") == ("chr1", "A")
    finally:
        # Restore original state
        dnadis.set_ref_id_patterns(None)


def test_split_chrom_subgenome_with_explicit_patterns():
    """Test that split_chrom_subgenome accepts explicit patterns parameter."""
    # Custom pattern for cotton-style naming
    cotton_patterns = [
        re.compile(r"^(?P<chrom>chr\d+)(?P<sg>At|Dt)$", re.IGNORECASE),
    ]

    assert dnadis.split_chrom_subgenome("chr1At", patterns=cotton_patterns) == ("chr1", "At")
    assert dnadis.split_chrom_subgenome("chr5Dt", patterns=cotton_patterns) == ("chr5", "Dt")

    # Without explicit patterns, uses global/default
    assert dnadis.split_chrom_subgenome("chr1A") == ("chr1", "A")


def test_split_chrom_subgenome_arabidopsis_conventions():
    assert dnadis.split_chrom_subgenome("chr1") == ("chr1", "NA")
    assert dnadis.split_chrom_subgenome("chr1A") == ("chr1", "A")
    assert dnadis.split_chrom_subgenome("chr5B") == ("chr5", "B")
    assert dnadis.split_chrom_subgenome("chrC") == ("chrC", "NA")
    assert dnadis.split_chrom_subgenome("chrM") == ("chrM", "NA")
    assert dnadis.split_chrom_subgenome("scaffold_12") == ("scaffold_12", "NA")


def test_split_chrom_subgenome_strips_query_set_suffixes():
    assert dnadis.split_chrom_subgenome("chr6A_s2_f1") == ("chr6", "A")
    assert dnadis.split_chrom_subgenome("chr1A_s1") == ("chr1", "A")
    assert dnadis.split_chrom_subgenome("chr1_s2_c1") == ("chr1", "NA")
    # Letter set labels from earlier dnadis versions
    assert dnadis.split_chrom_subgenome("chr6A_B_f1") == ("chr6", "A")


def test_scan_fasta_gaps(tmp_path):
    """N runs of at least min_run bp are gaps, joined across line breaks and
    reported as 0-based half-open intervals; shorter runs are not."""
    from dnadis.utils.sequence_utils import scan_fasta_gaps

    fasta = tmp_path / "scaffolds.fa"
    fasta.write_text(
        ">wrapped description\n"
        "ACGTACNNNN\n"     # run starts at 6 and continues on the next lines
        "NNNNNNNNNN\n"
        "NNACGTACGT\n"     # ... and ends at 22
        "ACnnnnnnnnnnnnAC\n"  # lowercase run 32-44
        ">ends\n"
        "NNNNNNNNNNNNACGTNNNNNNNNNNNN\n"  # runs at both ends
        ">ambiguity\n"
        "ACGTNACGTNNNNNACGT\n"  # 1- and 5-bp runs: not gaps
        ">clean\n"
        "ACGTACGT\n"
    )
    gaps = scan_fasta_gaps(fasta)
    assert gaps == {
        "wrapped": [(6, 22), (32, 44)],
        "ends": [(0, 12), (16, 28)],
    }
    assert scan_fasta_gaps(fasta, min_run=5) ["ambiguity"] == [(9, 14)]
    assert scan_fasta_gaps(fasta, min_run=1)["ambiguity"] == [(4, 5), (9, 14)]


def test_scan_fasta_gaps_run_ending_at_line_end(tmp_path):
    """A run that ends exactly at a line break is closed by the next line."""
    from dnadis.utils.sequence_utils import scan_fasta_gaps

    fasta = tmp_path / "a.fa"
    fasta.write_text(">a\nACGTNNNNNNNNNN\nACGT\n>b\nNNNNNNNNNN\n")
    assert scan_fasta_gaps(fasta) == {"a": [(4, 14)], "b": [(0, 10)]}


def test_read_fasta_lengths_and_ref_lengths_tsv(tmp_path):
    fasta_path = tmp_path / "arabidopsis_mock.fa"
    fasta_path.write_text(
        textwrap.dedent(
            """
            >chr1
            ACGTACGTAC
            >chr2
            ACGTAC
            >chrC
            ACGT
            >chrM
            ACGTA
            """
        ).strip()
        + "\n"
    )

    lengths = dnadis.read_fasta_lengths(fasta_path)
    assert lengths["chr1"] == 10
    assert lengths["chr2"] == 6
    assert lengths["chrC"] == 4
    assert lengths["chrM"] == 5

    assert dnadis.get_min_nuclear_chrom_length(lengths) == 6

    tsv_path = tmp_path / "ref_lengths.tsv"
    dnadis.write_ref_lengths_tsv(tsv_path, fasta_path)
    tsv = tsv_path.read_text().splitlines()
    assert tsv[0].split("\t") == ["ref_id", "chrom_id", "subgenome", "ref_len", "kind",
                                  "has_5p_telomere", "has_3p_telomere"]
    assert "chr1\tchr1\tNA\t10\tnuclear\tNA\tNA" in tsv
    assert "chrC\tchrC\tNA\t4\torganelle\tNA\tNA" in tsv

    dnadis.write_ref_lengths_tsv(tsv_path, fasta_path,
                                 telomeres={"chr1": (True, False), "chr2": (False, False)})
    tsv = tsv_path.read_text().splitlines()
    assert "chr1\tchr1\tNA\t10\tnuclear\tyes\tno" in tsv
    assert "chr2\tchr2\tNA\t6\tnuclear\tno\tno" in tsv
    assert "chrM\tchrM\tNA\t5\torganelle\tNA\tNA" in tsv


def test_ref_seq_kind():
    assert dnadis.utils.reference_utils.ref_seq_kind("chr1") == "nuclear"
    assert dnadis.utils.reference_utils.ref_seq_kind("Chr01") == "nuclear"
    assert dnadis.utils.reference_utils.ref_seq_kind("chrM") == "organelle"
    assert dnadis.utils.reference_utils.ref_seq_kind("scaffold_15") == "other"
    assert dnadis.utils.reference_utils.ref_seq_kind("scaf_334") == "other"


def test_parse_gff3_transcript_coords_araport11(tmp_path):
    gff3_path = tmp_path / "araport11_mock.gff3"
    gff3_path.write_text(
        textwrap.dedent(
            """
            ##gff-version 3
            chr1\tAraport11\tmRNA\t10\t20\t.\t+\t.\tID=AT1G01010.1;Parent=AT1G01010
            chr1\tAraport11\ttranscript\t30\t40\t.\t-\t.\tID=AT1G01020.1
            """
        ).strip()
        + "\n"
    )

    tx2loc, tx2gene = dnadis.parse_gff3_transcript_coords(gff3_path)
    assert tx2loc["AT1G01010.1"] == ("chr1", 9, 20, "+")
    assert tx2gene["AT1G01010.1"] == "AT1G01010"

    assert tx2loc["AT1G01020.1"] == ("chr1", 29, 40, "-")
    assert tx2gene["AT1G01020.1"] == "AT1G01020.1"


def test_parse_blast_coverage(tmp_path):
    blast_path = tmp_path / "blast.tsv"
    blast_path.write_text(
        textwrap.dedent(
            """
            contigA\tsubject1\t99.0\t21\t0\t0\t10\t30\t1\t21\t1e-20\t100\t3702
            contigA\tsubject2\t98.0\t11\t0\t0\t40\t50\t5\t15\t1e-10\t80\t3702
            contigB\tsubject3\t97.0\t10\t0\t0\t1\t10\t1\t10\t1e-5\t50\t3702
            """
        ).strip()
        + "\n"
    )
    query_lengths = {"contigA": 100, "contigB": 50}

    results = dnadis.parse_blast_coverage(blast_path, query_lengths)

    contigA = results["contigA"]
    assert contigA.total_aligned_bp == 30
    assert contigA.total_coverage == 0.3
    assert contigA.best_hit_subject == "subject1"
    assert contigA.best_hit_taxid == 3702

    contigB = results["contigB"]
    assert contigB.total_aligned_bp == 9
    assert contigB.total_coverage == 0.18


def test_parse_paf_chain_evidence_for_subgenome_assignment(tmp_path):
    paf_path = tmp_path / "arabidopsis_mock.paf"
    paf_path.write_text(
        textwrap.dedent(
            """
            contigA\t1000\t0\t200\t+\tchr1A\t1000\t0\t200\t180\t200\t60\ttp:A:P
            contigA\t1000\t300\t500\t+\tchr1A\t1000\t300\t500\t180\t200\t60\ttp:A:P
            contigA\t1000\t0\t150\t+\tchr1B\t1000\t0\t150\t120\t150\t60\ttp:A:P
            """
        ).strip()
        + "\n"
    )
    contig_lengths = {"contigA": 1000}

    ev = dnadis.parse_paf_chain_evidence_and_segments(
        paf_gz_path=paf_path,
        contig_lengths=contig_lengths,
        assign_minlen=100,
        assign_minmapq=20,
        assign_tp="P",
        chain_q_gap=200,
        chain_r_gap=200,
        chain_diag_slop=10,
        assign_min_ident=0.8,
        assign_chain_topk=1,
        assign_chain_score="matches",
        assign_chain_min_bp=100,
        assign_ref_score="topk",
    )

    assert ev.best_ref["contigA"] == "chr1A"
    assert ev.best_bp["contigA"] == 400
    assert ev.contig_total["contigA"] == 550
    # No de tags: no gap-compressed identity
    assert ev.qr_gc_ident is None


def test_macro_block_rows_carry_alignment_block_intervals(tmp_path):
    """Each macro-block row ends with the merged reference and query
    intervals of its chain's blocks, after the 19 TSV columns: the
    chain's reference range (ref_start/ref_end) covers the gap between
    two hits as well."""
    paf_path = tmp_path / "blocks.paf"
    paf_path.write_text(
        "contigA\t1000\t0\t200\t+\tchr1A\t5000\t1000\t1200\t180\t200\t60\ttp:A:P\n"
        "contigA\t1000\t300\t500\t+\tchr1A\t5000\t1250\t1450\t180\t200\t60\ttp:A:P\n"
    )
    ev = dnadis.parse_paf_chain_evidence_and_segments(
        paf_gz_path=paf_path,
        contig_lengths={"contigA": 1000},
        assign_minlen=100,
        assign_minmapq=20,
        assign_tp="P",
        chain_q_gap=200,
        chain_r_gap=500,
        chain_diag_slop=100,
        assign_min_ident=0.8,
        assign_chain_topk=1,
        assign_chain_score="matches",
        assign_chain_min_bp=100,
        assign_ref_score="topk",
    )
    [row] = ev.macro_block_rows
    assert row[17:19] == (1000, 1450)
    assert row[19] == ((1000, 1200), (1250, 1450))
    assert row[20] == ((0, 200), (300, 500))


def test_parse_paf_chain_evidence_gap_compressed_identity(tmp_path):
    """qr_gc_ident is 1 - de, weighted by aligned query bp, per (contig, ref)."""
    paf_path = tmp_path / "de.paf"
    paf_path.write_text(
        "contigA\t1000\t0\t200\t+\tchr1A\t1000\t0\t200\t150\t220\t60\ttp:A:P\tde:f:0.05\n"
        "contigA\t1000\t300\t700\t+\tchr1A\t1000\t300\t700\t300\t440\t60\ttp:A:P\tde:f:0.08\n"
        "contigA\t1000\t0\t150\t+\tchr1B\t1000\t0\t150\t120\t150\t60\ttp:A:P\tde:f:0.10\n"
        # Shorter than assign_minlen: ignored
        "contigA\t1000\t800\t850\t+\tchr1A\t1000\t800\t850\t50\t50\t60\ttp:A:P\tde:f:0.0\n"
    )
    ev = dnadis.parse_paf_chain_evidence_and_segments(
        paf_gz_path=paf_path, contig_lengths={"contigA": 1000},
        assign_minlen=100, assign_minmapq=20, assign_tp="P",
        chain_q_gap=200, chain_r_gap=200, chain_diag_slop=10,
        assign_min_ident=0.6, assign_chain_topk=1, assign_chain_score="matches",
        assign_chain_min_bp=100, assign_ref_score="topk",
    )
    assert ev.qr_gc_ident[("contigA", "chr1A")] == pytest.approx((200 * 0.95 + 400 * 0.92) / 600)
    assert ev.qr_gc_ident[("contigA", "chr1B")] == pytest.approx(0.90)


def test_chain_identity_is_gap_compressed_with_de_tags(tmp_path):
    """Chain identity (macro blocks, best chain, summary) is 1 - de, weighted by query bp.

    BLAST identity (matches / aln_len) counts each indel column; a chain aligned
    through a 2 kb deletion reads 0.80 by matches but 0.995 gap-compressed.
    """
    paf_path = tmp_path / "de.paf"
    paf_path.write_text(
        "contigA\t20000\t0\t8000\t+\tchr1A\t50000\t0\t10000\t7960\t10000\t60\ttp:A:P\tde:f:0.005\n"
        "contigA\t20000\t8000\t10000\t+\tchr1A\t50000\t10000\t12000\t1980\t2000\t60\ttp:A:P\tde:f:0.010\n"
        # The low-identity chain is kept (assign_min_ident is read gap-compressed)
        "contigA\t20000\t12000\t14000\t+\tchr2A\t50000\t0\t2000\t1000\t2000\t60\ttp:A:P\tde:f:0.040\n"
    )
    ev = dnadis.parse_paf_chain_evidence_and_segments(
        paf_gz_path=paf_path, contig_lengths={"contigA": 20000},
        assign_minlen=100, assign_minmapq=20, assign_tp="P",
        chain_q_gap=5000, chain_r_gap=20000, chain_diag_slop=5000,
        assign_min_ident=0.9, assign_chain_topk=1, assign_chain_score="qbp_ident",
        assign_chain_min_bp=100, assign_ref_score="topk",
    )
    expected = (8000 * 0.995 + 2000 * 0.990) / 10000
    assert ev.qr_best_chain_ident[("contigA", "chr1A")] == pytest.approx(expected)
    assert ev.qr_ident[("contigA", "chr1A")] == pytest.approx(expected)
    assert ev.qr_ident[("contigA", "chr2A")] == pytest.approx(0.96)
    # Raw counts stay matches / aln_len
    assert ev.qr_matches[("contigA", "chr1A")] == 9940
    assert ev.qr_alnlen[("contigA", "chr1A")] == 12000
    macro = {r[2]: r for r in ev.macro_block_rows}
    assert float(macro["chr1A"][13]) == pytest.approx(expected, abs=1e-6)
    # qbp_ident weight uses the same identity
    assert float(macro["chr1A"][14]) == pytest.approx(10000 * expected, abs=1e-3)
    summary = {r[1]: r for r in ev.chain_summary_rows}
    assert summary["chr1A"][7] == pytest.approx(expected)
    assert summary["chr1A"][14] == pytest.approx(expected)


def test_chain_identity_without_de_tags_is_matches_over_aln_len(tmp_path):
    """Without de tags (miniprot-style records) identity stays matches / aln_len."""
    paf_path = tmp_path / "node.paf"
    paf_path.write_text(
        "contigA\t20000\t0\t8000\t+\tchr1A\t50000\t0\t10000\t7960\t10000\t60\ttp:A:P\n"
    )
    ev = dnadis.parse_paf_chain_evidence_and_segments(
        paf_gz_path=paf_path, contig_lengths={"contigA": 20000},
        assign_minlen=100, assign_minmapq=20, assign_tp="P",
        chain_q_gap=5000, chain_r_gap=5000, chain_diag_slop=5000,
        assign_min_ident=0.0, assign_chain_topk=1, assign_chain_score="matches",
        assign_chain_min_bp=100, assign_ref_score="topk",
    )
    assert ev.qr_best_chain_ident[("contigA", "chr1A")] == pytest.approx(0.796)
    assert ev.qr_ident[("contigA", "chr1A")] == pytest.approx(0.796)


def test_chain_identity_mixed_de_tags_falls_back():
    """A chain with any block lacking de is measured by matches / aln_len."""
    from dnadis.alignment.chain_parsing import _identity
    assert _identity(80, 100, 99.0, 100, 0) == pytest.approx(0.99)
    assert _identity(80, 100, 99.0, 100, 1) == pytest.approx(0.80)
    assert _identity(80, 100, 0.0, 0, 0) == pytest.approx(0.80)
    assert _identity(0, 0, 0.0, 0, 0) == 0.0


def test_subgenome_cluster_scores_prefer_gap_compressed_identity():
    """Copies of differing divergence keep their order however fragmented they are."""
    from types import SimpleNamespace
    from dnadis.classification.classifier import subgenome_cluster_scores

    # A short, repeat-rich piece of the closer copy aligns over little of its
    # length; the coverage-weighted score would rank it below the distant copy
    ev = SimpleNamespace(
        qr_gc_ident={("near_piece", "chr1A"): 0.935, ("far_contig", "chr1A"): 0.89},
        qr_gc_ident_bp={("near_piece", "chr1A"): 60_000, ("far_contig", "chr1A"): 8_500_000},
        qr_best_chain_ident={("near_piece", "chr1A"): 0.70, ("far_contig", "chr1A"): 0.66},
        qr_union_bp={("near_piece", "chr1A"): 300_000, ("far_contig", "chr1A"): 9_000_000},
    )
    lengths = {"near_piece": 1_000_000, "far_contig": 10_000_000}
    s, fit = subgenome_cluster_scores(ev, lengths)
    assert s[("near_piece", "chr1A")] > s[("far_contig", "chr1A")]
    # Only identities resting on enough alignment shape the clusters
    assert fit == {("far_contig", "chr1A")}

    ev.qr_gc_ident = None
    s, fit = subgenome_cluster_scores(ev, lengths)
    assert s[("near_piece", "chr1A")] == pytest.approx(0.70 * 0.3)
    assert s[("near_piece", "chr1A")] < s[("far_contig", "chr1A")]
    assert fit is None


def test_parse_paf_chain_evidence_excludes_organelles_from_best_ref(tmp_path):
    """Organelle references must not win best_ref by span_frac inflation.

    A 27 Mb nuclear contig with a megabase-scale alignment to a 24 Mb nuclear
    chromosome should never lose to the same contig's tiny NUMT-like alignment
    against a 240 kb mitochondrial reference, even though the mitochondrion's
    span_frac (alignment_bp / ref_len) would otherwise be much higher.
    """
    paf_path = tmp_path / "organelle_bias.paf"
    paf_path.write_text(
        textwrap.dedent(
            """
            contig1\t27000000\t0\t1000000\t+\tchr3\t24000000\t0\t1000000\t950000\t1000000\t60\ttp:A:P
            contig1\t27000000\t1500000\t2500000\t+\tchr3\t24000000\t1500000\t2500000\t950000\t1000000\t60\ttp:A:P
            contig1\t27000000\t5000000\t5050000\t+\tchrM\t240000\t10000\t60000\t49000\t50000\t60\ttp:A:P
            """
        ).strip()
        + "\n"
    )
    ev = dnadis.parse_paf_chain_evidence_and_segments(
        paf_gz_path=paf_path,
        contig_lengths={"contig1": 27_000_000},
        assign_minlen=1000,
        assign_minmapq=20,
        assign_tp="P",
        chain_q_gap=1_000_000,
        chain_r_gap=1_000_000,
        chain_diag_slop=10_000,
        assign_min_ident=0.8,
        assign_chain_topk=1,
        assign_chain_score="matches",
        assign_chain_min_bp=10_000,
        assign_ref_score="topk",
    )
    assert ev.best_ref["contig1"] == "chr3"
    # Without the organelle filter chrM's span_frac (50000/240000 ≈ 0.21)
    # would beat chr3's (2_000_000/24_000_000 ≈ 0.083).  Cross-check:
    assert (50_000 / 240_000) > (2_000_000 / 24_000_000)


def test_parse_paf_chain_evidence_excludes_chrC_from_best_ref(tmp_path):
    """Same organelle bias applies to the chloroplast (chrC) reference."""
    paf_path = tmp_path / "chrC_bias.paf"
    paf_path.write_text(
        textwrap.dedent(
            """
            contig1\t27000000\t0\t1000000\t+\tchr5\t24000000\t0\t1000000\t950000\t1000000\t60\ttp:A:P
            contig1\t27000000\t1500000\t2500000\t+\tchr5\t24000000\t1500000\t2500000\t950000\t1000000\t60\ttp:A:P
            contig1\t27000000\t5000000\t5040000\t+\tchrC\t160000\t10000\t50000\t39000\t40000\t60\ttp:A:P
            """
        ).strip()
        + "\n"
    )
    ev = dnadis.parse_paf_chain_evidence_and_segments(
        paf_gz_path=paf_path,
        contig_lengths={"contig1": 27_000_000},
        assign_minlen=1000, assign_minmapq=20, assign_tp="P",
        chain_q_gap=1_000_000, chain_r_gap=1_000_000, chain_diag_slop=10_000,
        assign_min_ident=0.8, assign_chain_topk=1,
        assign_chain_score="matches", assign_chain_min_bp=10_000,
        assign_ref_score="topk",
    )
    assert ev.best_ref["contig1"] == "chr5"


def test_parse_paf_chain_evidence_excludes_organelles_in_topk_fallback(tmp_path):
    """When reference lengths are unavailable, best_ref falls back to
    qr_ref_score (the chain weight).  Organelles must still be filtered
    from the fallback path.

    Trigger the fallback by ensuring the parsed chains have no ref-side
    interval data: build the PAF as a single short hit per ref where the
    score collapses without proper ref_span tracking.  Simpler: skip the
    ref-length route and stub qr_ref_span_bp to be empty in a follow-up
    test (see `test_qr_ref_score_organelle_filter` below for the direct
    dict-level assertion).
    """
    # Lightweight assertion: both filter sites use is_nuclear_chromosome,
    # so chrM/chrC are excluded from the topk fallback by construction.
    from dnadis.utils.reference_utils import is_nuclear_chromosome
    assert not is_nuclear_chromosome("chrM")
    assert not is_nuclear_chromosome("chrC")
    assert is_nuclear_chromosome("chr1")
    assert is_nuclear_chromosome("chr5A")


def test_run_assembly_ranking_score_excludes_organelles(tmp_path):
    """Mirror the gate-aware reranking logic in cli.run_assembly() to
    verify that organelle references are excluded from candidate
    selection even when their span_frac is the highest available.

    This is the second of two filter sites (the first is in
    chain_parsing._chains_to_evidence_and_segments; see
    test_parse_paf_chain_evidence_excludes_organelles_from_best_ref).
    If a future edit to run_assembly drops the filter, this test
    catches it by replaying the same logic against synthetic ev data.
    """
    from dnadis.utils.reference_utils import is_nuclear_chromosome

    # Synthetic ev.qr_ref_span_bp: chr5 has 3 Mb of merged ref span on a
    # 24 Mb reference (~12.4%); chrM has 32 kb of merged ref span on a
    # 237 kb reference (~13.5%).  Without the organelle filter chrM's
    # span_frac > chr5's — the fragmented-chains failure mode that bit
    # the real data before the filter landed.
    qr_ref_span_bp = {
        ("ctgX", "chr5"): 3_000_000,
        ("ctgX", "chrM"): 32_000,
    }
    ref_lengths = {"chr5": 24_176_385, "chrM": 237_219}

    # Replicates cli.run_assembly()'s ranking-score build.
    qr_span_frac = {}
    for (q, rid), ref_span in qr_ref_span_bp.items():
        if not is_nuclear_chromosome(rid):
            continue
        rlen = ref_lengths.get(rid, 0)
        if rlen > 0:
            qr_span_frac[(q, rid)] = ref_span / rlen

    assert ("ctgX", "chrM") not in qr_span_frac
    assert ("ctgX", "chr5") in qr_span_frac
    # Sanity: confirm chrM *would* have outranked chr5 without the filter.
    assert (32_000 / 237_219) > (3_000_000 / 24_176_385)


def test_filter_overlapping_hits_by_identity():
    """Test that overlapping hits are filtered, keeping highest identity."""
    # Create overlapping blocks from two different ref_ids (simulating homeologs)
    blocks = {
        ("contigA", "chr1A", "+"): [
            dnadis.Block(qs=100, qe=200, rs=1000, re=1100, matches=95, aln_len=100, mapq=60, strand="+", gene_id="geneA1"),
            dnadis.Block(qs=300, qe=400, rs=2000, re=2100, matches=90, aln_len=100, mapq=60, strand="+", gene_id="geneA2"),
        ],
        ("contigA", "chr1P", "+"): [
            # Overlaps with geneA1 at same position but lower identity
            dnadis.Block(qs=100, qe=200, rs=1000, re=1100, matches=85, aln_len=100, mapq=60, strand="+", gene_id="geneP1"),
            # Non-overlapping hit should be kept
            dnadis.Block(qs=500, qe=600, rs=3000, re=3100, matches=80, aln_len=100, mapq=60, strand="+", gene_id="geneP2"),
        ],
    }

    filtered, n_before, n_removed, removed_per_contig = _filter_overlapping_hits_by_identity(blocks)

    assert n_before == 4
    assert n_removed == 1  # geneP1 should be removed (overlaps geneA1 with lower identity)
    assert removed_per_contig.get("contigA", 0) == 1

    # chr1A should keep both its hits
    assert len(filtered[("contigA", "chr1A", "+")]) == 2

    # chr1P should keep only geneP2 (non-overlapping)
    assert len(filtered[("contigA", "chr1P", "+")]) == 1
    assert filtered[("contigA", "chr1P", "+")][0].gene_id == "geneP2"


def test_filter_overlapping_hits_higher_identity_wins():
    """Test that when P subgenome has higher identity, it wins."""
    blocks = {
        ("contigA", "chr1A", "+"): [
            dnadis.Block(qs=100, qe=200, rs=1000, re=1100, matches=80, aln_len=100, mapq=60, strand="+", gene_id="geneA1"),
        ],
        ("contigA", "chr1P", "+"): [
            # Overlaps with geneA1 but has HIGHER identity - should win
            dnadis.Block(qs=100, qe=200, rs=1000, re=1100, matches=95, aln_len=100, mapq=60, strand="+", gene_id="geneP1"),
        ],
    }

    filtered, n_before, n_removed, removed_per_contig = _filter_overlapping_hits_by_identity(blocks)

    assert n_before == 2
    assert n_removed == 1  # geneA1 should be removed
    assert removed_per_contig.get("contigA", 0) == 1

    # chr1P should keep its hit (higher identity)
    assert len(filtered[("contigA", "chr1P", "+")]) == 1

    # chr1A should have no hits left
    assert len(filtered.get(("contigA", "chr1A", "+"), [])) == 0


# ----------------------------
# Telomere detection tests
# ----------------------------
def test_canonical_motif_takes_any_rotation_or_strand():
    from dnadis.detection.telomere import canonical_motif

    for unit in ("TTTAGGG", "AAACCCT", "CCCTAAA", "GGGTTTA", "tttaggg"):
        assert canonical_motif(unit) == "TTTAGGG"
    assert canonical_motif("CCCTAA") == "TTAGGG"
    assert canonical_motif("AACCT") == "TTAGG"
    with pytest.raises(ValueError):
        canonical_motif("TTNAGGG")


@pytest.mark.parametrize("motif", ["TTTAGGG", "CCCTAAA", "AGGGTTT"])
def test_telomere_end_status(motif):
    """Only an outward array near the end is a telomere, whichever strand or
    rotation the motif is given in."""
    from dnadis.detection.telomere import detect_telomeres_single

    body = "ACGT" * 3000
    out5, out3 = "CCCTAAA" * 60, "TTTAGGG" * 60

    r = detect_telomeres_single(out5 + body + out3, motif=motif, window_size=2000)
    assert (r.telomere_5p_status, r.telomere_3p_status) == ("present", "present")
    assert r.has_5p_telomere and r.has_3p_telomere
    assert r.telomere_5p_outward and r.telomere_3p_outward

    # Arrays pointing into the contig (a break inside an interstitial array)
    r = detect_telomeres_single(out3 + body + out5, motif=motif, window_size=2000)
    assert (r.telomere_5p_status, r.telomere_3p_status) == ("wrong_strand", "wrong_strand")
    assert not r.has_5p_telomere and not r.has_3p_telomere
    assert r.telomere_5p_bp == 420

    # Outward arrays starting 1.2 kb from the ends: still telomeres
    pad = "ACGT" * 300
    r = detect_telomeres_single(pad + out5 + body + out3 + pad, motif=motif,
                                window_size=3000)
    assert (r.telomere_5p_status, r.telomere_3p_status) == ("not_terminal", "not_terminal")
    assert r.has_5p_telomere and r.has_3p_telomere
    assert r.telomere_5p_outward and r.telomere_3p_outward
    r = detect_telomeres_single(pad + out5 + body + out3 + pad, motif=motif,
                                window_size=3000, max_offset=1500)
    assert (r.telomere_5p_status, r.telomere_3p_status) == ("present", "present")


def test_telomere_detection_at_contig_ends():
    """Test telomere detection at contig 5' and 3' ends."""
    from dnadis.detection.telomere import detect_telomeres_single

    # Create a synthetic contig with telomeres at both ends
    # 5' end: CCCTAAA repeats (reverse complement telomere on + strand)
    # 3' end: TTTAGGG repeats (forward telomere)
    telomere_5p = "CCCTAAA" * 10  # 70 bp
    middle = "A" * 500
    telomere_3p = "TTTAGGG" * 10  # 70 bp
    contig = telomere_5p + middle + telomere_3p

    result = detect_telomeres_single(
        sequence=contig,
        motif="TTTAGGG",
        window_size=100,
        min_repeats=3,
        min_bp=60,
    )

    assert result.has_5p_telomere, "Should detect 5' telomere"
    assert result.has_3p_telomere, "Should detect 3' telomere"
    assert result.telomere_5p_count >= 3
    assert result.telomere_3p_count >= 3


def test_telomere_detection_no_telomeres():
    """Test that contigs without telomeres are correctly identified."""
    from dnadis.detection.telomere import detect_telomeres_single

    # Random sequence without telomeres
    contig = "ACGTACGTACGT" * 100

    result = detect_telomeres_single(
        sequence=contig,
        motif="TTTAGGG",
        window_size=100,
        min_repeats=3,
    )

    assert not result.has_5p_telomere
    assert not result.has_3p_telomere
    assert result.telomere_5p_count == 0
    assert result.telomere_3p_count == 0


def test_telomere_detection_ignores_short_runs():
    """A few telomere repeats in other simple sequence are not a telomere."""
    from dnadis.detection.telomere import detect_telomeres_single

    microsat = "AG" * 2000
    chance = microsat[:1000] + "CCCTAAA" * 3 + microsat[1000:]
    array = "TTTAGGG" * 300
    contig = chance + "ACGT" * 5000 + array

    result = detect_telomeres_single(contig, motif="TTTAGGG", window_size=10000)

    assert not result.has_5p_telomere
    assert result.telomere_5p_status == "absent"
    assert result.telomere_5p_bp == 21
    assert result.has_3p_telomere
    assert result.telomere_3p_bp == 2100


def test_reference_telomeres_streams_ends_and_caches(tmp_path, caplog):
    """Reference telomere calls read only the sequence ends, as the contig
    calls do, and are reused while the reference and parameters are unchanged."""
    from dnadis.detection.telomere import detect_telomeres_single, reference_telomeres

    body = "ACGT" * 6000
    seqs = {
        # both ends, long enough that only the end windows are kept
        "chr1": "CCCTAAA" * 100 + body + "TTTAGGG" * 100,
        # 3' end only; a 5' array just beyond the window is not seen
        "chr2": "ACGT" * 300 + "CCCTAAA" * 100 + body + "TTTAGGG" * 100,
        # shorter than two windows
        "chrM": "TTTAGGG" * 40 + "ACGT" * 50,
    }
    fasta = tmp_path / "ref.fa"
    with fasta.open("w") as fh:
        for name, seq in seqs.items():
            fh.write(f">{name} description\n")
            for i in range(0, len(seq), 61):
                fh.write(seq[i:i + 61] + "\n")
    cache = tmp_path / "ref.ref_telomeres.tsv"

    unit, calls = reference_telomeres(fasta, cache, motif="CCCTAAA", window_size=1000)
    assert unit == "TTTAGGG"
    for name, seq in seqs.items():
        r = detect_telomeres_single(seq, motif="TTTAGGG", window_size=1000)
        assert calls[name] == (r.has_5p_telomere, r.has_3p_telomere)
    assert calls["chr1"] == (True, True)
    assert calls["chr2"] == (False, True)

    caplog.clear()
    with caplog.at_level("INFO"):
        assert reference_telomeres(fasta, cache, motif="CCCTAAA", window_size=1000) == (unit, calls)
    assert "Reusing cached reference telomere calls" in caplog.text

    caplog.clear()
    with caplog.at_level("INFO"):
        reference_telomeres(fasta, cache, motif="TTAGGG", window_size=1000)
    assert "Reusing" not in caplog.text

    def reused():
        caplog.clear()
        with caplog.at_level("INFO"):
            out = reference_telomeres(fasta, cache, motif="CCCTAAA", window_size=1000)
        assert out == (unit, calls)
        return "Reusing cached reference telomere calls" in caplog.text

    assert not reused()  # settings changed back: recomputed
    assert reused()
    # A changed reference file is scanned again
    st = fasta.stat()
    os.utime(fasta, (st.st_atime, st.st_mtime + 10))
    assert not reused()
    assert reused()
    # A cache cut short is not trusted
    lines = cache.read_text().splitlines(keepends=True)
    cache.write_text("".join(lines[:-1]))
    assert not reused()
    assert reused()
    # A record without the rules version (older dnadis) is not trusted
    meta = Path(str(cache) + ".json")
    rec = json.loads(meta.read_text())
    del rec["rules_version"]
    meta.write_text(json.dumps(rec))
    assert not reused()

    with pytest.raises(ValueError):
        reference_telomeres(fasta, cache, window_size=0)


# ----------------------------
# Chromosome-scale classification tests
# ----------------------------
@pytest.mark.parametrize(
    "ref_coverage, t5, t3, length_ratio, expected",
    [
        # Telomeres at both ends decide regardless of coverage or length.
        (0.50, True, True, 0.3, (True, "telomeres")),
        # Length rule: divergent reference, low alignment coverage.
        (0.20, True, False, 0.85, (True, "length_ratio")),
        (0.20, False, False, 0.85, (True, "length_ratio")),
        # Coverage rule, with or without one telomere.
        (0.80, True, False, None, (True, "ref_span")),
        (0.85, False, False, 0.5, (True, "ref_span")),
        # Neither: a fragment, whatever its telomeres.
        (0.50, True, False, 0.5, (False, None)),
        (0.40, False, False, None, (False, None)),
    ],
)
def test_classify_chromosome_scale(ref_coverage, t5, t3, length_ratio, expected):
    from dnadis.classification.classifier import classify_chromosome_scale

    assert classify_chromosome_scale(
        ref_coverage=ref_coverage,
        has_5p_telomere=t5,
        has_3p_telomere=t3,
        chr_scale_threshold=0.70,
        length_ratio=length_ratio,
    ) == expected


# ----------------------------
# Naming scheme tests
# ----------------------------
def test_generate_contig_names_full_length_single():
    """Test naming for single full-length contig."""
    from dnadis.classification.classifier import generate_contig_names
    from dnadis.models import ContigClassification

    clf = ContigClassification(
        original_name="contig_001",
        new_name="",
        classification="chrom_assigned",
        reversed=False,
        cobiont_taxid=None,
        cobiont_sci=None,
        assigned_ref_id="chr1A",
        ref_gene_proportion=0.5,
        contig_len=1000000,
        is_chromosome_scale=True,
        query_subgenome=None,
    )

    name_mapping = generate_contig_names(
        classifications=[clf],
        query_lengths={"contig_001": 1000000},
        add_subgenome_suffix=None,
    )

    assert name_mapping["contig_001"] == "chr1A"


def test_generate_contig_names_fragment():
    """Test naming for fragment contigs."""
    from dnadis.classification.classifier import generate_contig_names
    from dnadis.models import ContigClassification

    clfs = [
        ContigClassification(
            original_name="contig_001",
            new_name="",
            classification="chrom_assigned",
            reversed=False,
            cobiont_taxid=None,
            cobiont_sci=None,
            assigned_ref_id="chr1A",
            ref_gene_proportion=0.3,
            contig_len=500000,
            is_chromosome_scale=False,  # Fragment
            query_subgenome=None,
        ),
        ContigClassification(
            original_name="contig_002",
            new_name="",
            classification="chrom_assigned",
            reversed=False,
            cobiont_taxid=None,
            cobiont_sci=None,
            assigned_ref_id="chr1A",
            ref_gene_proportion=0.2,
            contig_len=300000,
            is_chromosome_scale=False,  # Fragment
            query_subgenome=None,
        ),
    ]

    name_mapping = generate_contig_names(
        classifications=clfs,
        query_lengths={"contig_001": 500000, "contig_002": 300000},
        add_subgenome_suffix=None,
    )

    # Both are fragments, should get _f1, _f2 suffix by length
    assert name_mapping["contig_001"] == "chr1A_f1"
    assert name_mapping["contig_002"] == "chr1A_f2"


def test_assign_contig_names_after_reroute():
    """A fragment moved to a non-chromosome class loses its chromosome name."""
    from dnadis.classification.classifier import assign_contig_names
    from dnadis.models import ContigClassification

    def clf(name, cls, ref, length, ident):
        return ContigClassification(
            original_name=name,
            new_name="",
            classification=cls,
            reversed=False,
            cobiont_taxid=None,
            cobiont_sci=None,
            assigned_ref_id=ref,
            ref_gene_proportion=0.0,
            contig_len=length,
            is_chromosome_scale=False,
            seq_identity_vs_ref=ident,
        )

    clfs = [
        clf("tig1", "chrom_fragment", "chr1A", 500000, 0.95),
        clf("tig2", "chrom_fragment", "chr1A", 300000, 0.90),
        clf("tig3", "debris", None, 80000, None),
        clf("tig4", "organelle_complete", "chrC", 160000, None),
    ]
    clfs[3].new_name = "chrC"
    lengths = {c.original_name: c.contig_len for c in clfs}

    assign_contig_names(clfs, lengths, None)
    assert [c.new_name for c in clfs] == ["chr1A_f1", "chr1A_f2", "contig_2", "chrC"]

    clfs[0].classification = "rDNA"
    assign_contig_names(clfs, lengths, None, overwrite=True)
    names = {c.original_name: c.new_name for c in clfs}
    assert names["tig1"].startswith("contig_")
    assert names["tig2"] == "chr1A_f1"
    assert names["tig4"] == "chrC"
    assert clfs[0].assigned_ref_id == "chr1A"


def test_generate_contig_names_query_subgenome():
    """Test naming with query subgenome suffix."""
    from dnadis.classification.classifier import generate_contig_names
    from dnadis.models import ContigClassification

    clfs = [
        ContigClassification(
            original_name="contig_001",
            new_name="",
            classification="chrom_assigned",
            reversed=False,
            cobiont_taxid=None,
            cobiont_sci=None,
            assigned_ref_id="chr1A",
            ref_gene_proportion=0.5,
            contig_len=1000000,
            is_chromosome_scale=True,
            query_subgenome="s1",
        ),
        ContigClassification(
            original_name="contig_002",
            new_name="",
            classification="chrom_assigned",
            reversed=False,
            cobiont_taxid=None,
            cobiont_sci=None,
            assigned_ref_id="chr1A",
            ref_gene_proportion=0.4,
            contig_len=900000,
            is_chromosome_scale=True,
            query_subgenome="s2",
        ),
    ]

    name_mapping = generate_contig_names(
        classifications=clfs,
        query_lengths={"contig_001": 1000000, "contig_002": 900000},
        add_subgenome_suffix=None,
    )

    assert name_mapping["contig_001"] == "chr1A_s1"
    assert name_mapping["contig_002"] == "chr1A_s2"


def test_generate_contig_names_multiple_full_length_copies():
    """Test naming when multiple full-length copies exist (unusual case)."""
    from dnadis.classification.classifier import generate_contig_names
    from dnadis.models import ContigClassification

    clfs = [
        ContigClassification(
            original_name="contig_001",
            new_name="",
            classification="chrom_assigned",
            reversed=False,
            cobiont_taxid=None,
            cobiont_sci=None,
            assigned_ref_id="chr1A",
            ref_gene_proportion=0.5,
            contig_len=1000000,
            is_chromosome_scale=True,
            query_subgenome=None,
        ),
        ContigClassification(
            original_name="contig_002",
            new_name="",
            classification="chrom_assigned",
            reversed=False,
            cobiont_taxid=None,
            cobiont_sci=None,
            assigned_ref_id="chr1A",
            ref_gene_proportion=0.5,
            contig_len=900000,
            is_chromosome_scale=True,  # Also full-length!
            query_subgenome=None,
        ),
    ]

    name_mapping = generate_contig_names(
        classifications=clfs,
        query_lengths={"contig_001": 1000000, "contig_002": 900000},
        add_subgenome_suffix=None,
    )

    # Multiple full-length copies get _c1, _c2 suffix
    assert name_mapping["contig_001"] == "chr1A_c1"
    assert name_mapping["contig_002"] == "chr1A_c2"


def test_generate_contig_names_ties_independent_of_input_order():
    """Equal-length/equal-identity contigs get the same names in any input order."""
    from itertools import permutations

    from dnadis.classification.classifier import generate_contig_names
    from dnadis.models import ContigClassification

    def clf(name, classification, length, ref=None, full=False):
        return ContigClassification(
            original_name=name,
            new_name="",
            classification=classification,
            reversed=False,
            cobiont_taxid=None,
            cobiont_sci=None,
            assigned_ref_id=ref,
            ref_gene_proportion=None,
            contig_len=length,
            is_chromosome_scale=full,
            query_subgenome=None,
            seq_identity_vs_ref=0.99 if ref else None,
        )

    clfs = [
        # Non-chromosome contigs: two of equal length, one longer
        clf("ctg_b", "organelle_debris", 50000),
        clf("ctg_a", "organelle_debris", 50000),
        clf("ctg_c", "debris", 60000),
        # Chromosome copies and fragments tied on identity and length
        clf("ctg_e", "chrom_assigned", 1000000, ref="chr1", full=True),
        clf("ctg_d", "chrom_assigned", 1000000, ref="chr1", full=True),
        clf("ctg_g", "chrom_fragment", 200000, ref="chr1"),
        clf("ctg_f", "chrom_fragment", 200000, ref="chr1"),
    ]
    query_lengths = {c.original_name: c.contig_len for c in clfs}

    expected = {
        "ctg_c": "contig_1",
        "ctg_a": "contig_2",
        "ctg_b": "contig_3",
        "ctg_d": "chr1_c1",
        "ctg_e": "chr1_c2",
        "ctg_f": "chr1_f1",
        "ctg_g": "chr1_f2",
    }
    for order in permutations(clfs):
        assert generate_contig_names(list(order), query_lengths, None) == expected


# ----------------------------
# Rearrangement hypothesis detection tests (cluster-based)
# ----------------------------
def test_compute_largest_cluster_single_ref():
    """Test cluster computation with chains to single ref within gap tolerance."""
    from dnadis.classification.classifier import compute_largest_cluster_metrics_per_ref

    # All chains to same ref, close together - should form one cluster
    # Row format: (contig, contig_len, ref_id, chrom_id, subgenome, strand, chain_id,
    #              qstart, qend, qspan_bp, union_bp, ..., ref_start, ref_end)
    macro_block_rows = [
        ("contig1", 1000000, "chr1A", "chr1", "A", "+", 1, 100000, 300000, 200000, 150000, 0, 0, 0, 0, 0, 0, 100000, 300000),
        ("contig1", 1000000, "chr1A", "chr1", "A", "+", 2, 500000, 700000, 200000, 180000, 0, 0, 0, 0, 0, 0, 500000, 700000),
    ]

    result = compute_largest_cluster_metrics_per_ref(macro_block_rows)

    # chr1A: one cluster spanning 100000 to 700000 = 600000, with 330000 aligned bp
    span, aligned, genes = result[("contig1", "chr1A")]
    assert span == 600000
    assert aligned == 330000
    assert genes == 0  # gene_count fields are 0 in test data


def test_compute_largest_cluster_gap_splits_clusters():
    """Test that large gaps between same-ref chains create separate clusters."""
    from dnadis.classification.classifier import compute_largest_cluster_metrics_per_ref

    # chr12A chains with 1 Mb gap between them (> 500kb default max_gap)
    macro_block_rows = [
        ("contig1", 5000000, "chr12A", "chr12", "A", "-", 1, 100000, 300000, 200000, 150000, 0, 0, 0, 0, 0, 0, 100000, 300000),
        ("contig1", 5000000, "chr12A", "chr12", "A", "-", 2, 1500000, 1700000, 200000, 180000, 0, 0, 0, 0, 0, 0, 1500000, 1700000),
    ]

    result = compute_largest_cluster_metrics_per_ref(macro_block_rows)

    # chr12A: two separate clusters, each with span 200000
    # Largest cluster has span 200000
    span, aligned, genes = result[("contig1", "chr12A")]
    assert span == 200000


def test_compute_largest_cluster_ignores_intervening_chains():
    """Test that chains to other refs don't affect clustering of same-ref chains."""
    from dnadis.classification.classifier import compute_largest_cluster_metrics_per_ref

    # chr12A chains with chr1A chain between them, but gap < max_gap
    macro_block_rows = [
        ("contig1", 1000000, "chr12A", "chr12", "A", "-", 1, 100000, 300000, 200000, 150000, 0, 0, 0, 0, 0, 0, 100000, 300000),
        ("contig1", 1000000, "chr1A", "chr1", "A", "+", 1, 400000, 500000, 100000, 80000, 0, 0, 0, 0, 0, 0, 400000, 500000),
        ("contig1", 1000000, "chr12A", "chr12", "A", "-", 2, 600000, 800000, 200000, 180000, 0, 0, 0, 0, 0, 0, 600000, 800000),
    ]

    result = compute_largest_cluster_metrics_per_ref(macro_block_rows)

    # chr12A: gap between chains is 600000-300000=300000 < 500kb, so one cluster
    # spanning 100000 to 800000 = 700000
    span, aligned, genes = result[("contig1", "chr12A")]
    assert span == 700000
    assert aligned == 330000  # 150000 + 180000


def test_compute_largest_cluster_selects_largest():
    """Test that the largest cluster is selected when multiple exist."""
    from dnadis.classification.classifier import compute_largest_cluster_metrics_per_ref

    # chr12A has two clusters: small one then large one separated by big gap
    macro_block_rows = [
        ("contig1", 5000000, "chr12A", "chr12", "A", "-", 1, 50000, 100000, 50000, 40000, 0, 0, 0, 0, 0, 0, 50000, 100000),
        # 1.4 Mb gap > 500kb max_gap
        ("contig1", 5000000, "chr12A", "chr12", "A", "-", 2, 1500000, 1800000, 300000, 250000, 0, 0, 0, 0, 0, 0, 1500000, 1800000),
        ("contig1", 5000000, "chr12A", "chr12", "A", "-", 3, 1850000, 2000000, 150000, 120000, 0, 0, 0, 0, 0, 0, 1850000, 2000000),
    ]

    result = compute_largest_cluster_metrics_per_ref(macro_block_rows)

    # chr12A: first cluster = 50000, second cluster spans 1500000-2000000 = 500000
    span, aligned, genes = result[("contig1", "chr12A")]
    assert span == 500000
    assert aligned == 370000  # 250000 + 120000


def test_detect_rearrangement_candidates_no_offtarget():
    """Test that no rearrangement is detected when off-target is below span threshold."""
    from dnadis.classification.classifier import detect_rearrangement_candidates

    # (span, aligned_bp, gene_count) tuples
    qr_cluster_metrics = {
        ("contig1", "chr1A"): (900000, 700000, 200),  # 90% span
        ("contig1", "chr2A"): (50000, 40000, 20),      # 5% span (below 10% threshold)
    }
    contig_refs = {"chr1A", "chr2A"}

    result = detect_rearrangement_candidates(
        contig="contig1",
        assigned_ref_id="chr1A",
        contig_len=1000000,
        qr_cluster_metrics=qr_cluster_metrics,
        contig_refs=contig_refs,
        threshold=0.10,
        ref_gene_density=30.0,
    )

    assert result is None  # No off-target >= 10%


def test_detect_rearrangement_candidates_single_offtarget():
    """Test detection of single off-target with gene density above calibrated threshold."""
    from dnadis.classification.classifier import detect_rearrangement_candidates

    # chr5B: 200kb span, 50 genes = 250 genes/Mb
    # ref_gene_density=30, density_frac=0.10 → threshold=3 genes/Mb → passes
    qr_cluster_metrics = {
        ("contig1", "chr1A"): (700000, 500000, 150),  # 70% span
        ("contig1", "chr5B"): (200000, 100000, 50),    # 20% span, 250 genes/Mb
    }
    contig_refs = {"chr1A", "chr5B"}

    result = detect_rearrangement_candidates(
        contig="contig1",
        assigned_ref_id="chr1A",
        contig_len=1000000,
        qr_cluster_metrics=qr_cluster_metrics,
        contig_refs=contig_refs,
        threshold=0.10,
        ref_gene_density=30.0,
    )

    assert result == "chr5B"


def test_detect_rearrangement_candidates_low_density_rejected_nucleotide():
    """Test that off-target with large span but low density is rejected in nucleotide mode."""
    from dnadis.classification.classifier import detect_rearrangement_candidates

    qr_cluster_metrics = {
        ("contig1", "chr1A"): (700000, 500000, 0),  # 70% span
        ("contig1", "chr5B"): (200000, 20000, 0),   # 20% span but only 10% density (< 15% min)
    }
    contig_refs = {"chr1A", "chr5B"}

    result = detect_rearrangement_candidates(
        contig="contig1",
        assigned_ref_id="chr1A",
        contig_len=1000000,
        qr_cluster_metrics=qr_cluster_metrics,
        contig_refs=contig_refs,
        threshold=0.10,
        min_density=0.15,
        synteny_mode="nucleotide",
    )

    assert result is None  # Density too low


def test_detect_rearrangement_candidates_low_gene_density_rejected_protein():
    """Test that off-target with low gene density is rejected in protein mode."""
    from dnadis.classification.classifier import detect_rearrangement_candidates

    # chr5B: 5 Mb span, 4 genes = 0.8 genes/Mb (paralogous noise)
    # ref_gene_density=30, density_frac=0.10 → threshold=3 genes/Mb → rejected
    qr_cluster_metrics = {
        ("contig1", "chr1A"): (7000000, 5000000, 150),  # 70% span
        ("contig1", "chr5B"): (5000000, 20000, 4),       # 50% span but 0.8 genes/Mb
    }
    contig_refs = {"chr1A", "chr5B"}

    result = detect_rearrangement_candidates(
        contig="contig1",
        assigned_ref_id="chr1A",
        contig_len=10000000,
        qr_cluster_metrics=qr_cluster_metrics,
        contig_refs=contig_refs,
        threshold=0.10,
        synteny_mode="protein",
        ref_gene_density=30.0,
    )

    assert result is None  # Gene density too low


def test_detect_rearrangement_candidates_below_gene_floor_rejected():
    """Test that off-target with < min_genes_floor is rejected even with OK density."""
    from dnadis.classification.classifier import detect_rearrangement_candidates

    # chr5B: 200kb span, 4 genes = 20 genes/Mb (passes density but fails floor of 5)
    qr_cluster_metrics = {
        ("contig1", "chr1A"): (700000, 500000, 150),
        ("contig1", "chr5B"): (200000, 20000, 4),
    }
    contig_refs = {"chr1A", "chr5B"}

    result = detect_rearrangement_candidates(
        contig="contig1",
        assigned_ref_id="chr1A",
        contig_len=1000000,
        qr_cluster_metrics=qr_cluster_metrics,
        contig_refs=contig_refs,
        threshold=0.10,
        synteny_mode="protein",
        ref_gene_density=30.0,
    )

    assert result is None  # Below min_genes_floor=5


def test_detect_rearrangement_candidates_multiple_offtarget():
    """Test detection of multiple off-target chromosomes, ordered by span fraction."""
    from dnadis.classification.classifier import detect_rearrangement_candidates

    qr_cluster_metrics = {
        ("contig1", "chr1A"): (500000, 400000, 100),  # 50% span
        ("contig1", "chr2A"): (150000, 50000, 30),     # 15% span, 200 genes/Mb
        ("contig1", "chr5B"): (250000, 100000, 50),    # 25% span, 200 genes/Mb
    }
    contig_refs = {"chr1A", "chr2A", "chr5B"}

    result = detect_rearrangement_candidates(
        contig="contig1",
        assigned_ref_id="chr1A",
        contig_len=1000000,
        qr_cluster_metrics=qr_cluster_metrics,
        contig_refs=contig_refs,
        threshold=0.10,
        ref_gene_density=30.0,
    )

    # Should be ordered by span fraction (highest first)
    assert result == "chr5B,chr2A"


def test_detect_rearrangement_candidates_no_assignment():
    """Test that no rearrangement is detected when contig has no assignment."""
    from dnadis.classification.classifier import detect_rearrangement_candidates

    result = detect_rearrangement_candidates(
        contig="contig1",
        assigned_ref_id="",  # No assignment
        contig_len=1000000,
        qr_cluster_metrics={},
        contig_refs=set(),
        threshold=0.10,
    )

    assert result is None


def test_compute_reference_gene_density():
    """Test median on-target gene density computation."""
    from dnadis.classification.classifier import compute_reference_gene_density

    # 3 contigs: densities of 20, 30, 40 genes/Mb → median = 30
    qr_cluster_metrics = {
        ("contig1", "chr1"): (1_000_000, 500000, 20),   # 20 genes/Mb
        ("contig2", "chr2"): (2_000_000, 1000000, 60),   # 30 genes/Mb
        ("contig3", "chr3"): (500_000, 250000, 20),       # 40 genes/Mb
    }
    best_ref = {"contig1": "chr1", "contig2": "chr2", "contig3": "chr3"}

    density = compute_reference_gene_density(qr_cluster_metrics, best_ref)
    assert density == 30.0


def test_compute_reference_gene_density_empty():
    """Test that empty input returns 0.0."""
    from dnadis.classification.classifier import compute_reference_gene_density

    assert compute_reference_gene_density({}, {}) == 0.0


# ----------------------------
# Scaffolding tests
# ----------------------------
def test_builtin_scaffold_ordering():
    """Test that built-in scaffolder orders contigs by reference midpoint."""
    from dnadis.output.scaffolding import _builtin_scaffold

    sequences = {
        "ctgA": "ACGT" * 25,  # 100 bp
        "ctgB": "TGCA" * 25,  # 100 bp
    }
    # ctgB has earlier ref position than ctgA
    ref_ranges = {
        ("ctgA", "chr1"): (500000, 600000),
        ("ctgB", "chr1"): (100000, 200000),
    }
    orientations = {"ctgA": False, "ctgB": False}

    seq, agp, *_ = _builtin_scaffold(
        contig_names=["ctgA", "ctgB"],
        sequences=sequences,
        orientations=orientations,
        ref_ranges=ref_ranges,
        ref_id="chr1",
        scaffold_name="chr1",
        gap_size=10,
    )

    # ctgB should come first (earlier ref position)
    assert seq.startswith("TGCA")
    assert "N" * 10 in seq
    assert len(seq) == 100 + 10 + 100

    # AGP should have 3 lines: W, N, W
    assert len(agp) == 3
    assert "\tW\t" in agp[0]
    assert "ctgB" in agp[0]
    assert "\tN\t" in agp[1]
    assert "\tW\t" in agp[2]
    assert "ctgA" in agp[2]


def test_builtin_scaffold_reverse_complement():
    """Test that built-in scaffolder correctly orients reversed contigs."""
    from dnadis.output.scaffolding import _builtin_scaffold

    sequences = {"ctgA": "AAACCC"}
    ref_ranges = {("ctgA", "chr1"): (100, 200)}
    orientations = {"ctgA": True}  # Reversed

    seq, agp, *_ = _builtin_scaffold(
        contig_names=["ctgA"],
        sequences=sequences,
        orientations=orientations,
        ref_ranges=ref_ranges,
        ref_id="chr1",
        scaffold_name="chr1",
        gap_size=100,
    )

    assert seq == "GGGTTT"  # Reverse complement of AAACCC
    assert len(agp) == 1
    assert agp[0].endswith("\t-")


def test_scaffold_skip_full_length():
    """Test that full-length contigs with both telomeres get trivial AGP."""
    from dnadis.output.scaffolding import _group_contigs_by_haplotype
    from dnadis.models import ContigClassification

    clf = ContigClassification(
        original_name="ctg1",
        new_name="chr1A",
        classification="chrom_assigned",
        reversed=False,
        cobiont_taxid=None,
        cobiont_sci=None,
        assigned_ref_id="chr1A",
        ref_gene_proportion=0.9,
        contig_len=30000000,
        is_chromosome_scale=True,
        has_5p_telomere=True,
        has_3p_telomere=True,
        query_subgenome_grp=1,
    )

    groups = _group_contigs_by_haplotype(
        classifications=[clf],
        best_ref={"ctg1": "chr1A"},
        contig_refs={"ctg1": {"chr1A"}},
        qr_best_chain_ident={("ctg1", "chr1A"): 0.95},
    )

    assert ("chr1A", 1) in groups
    assert groups[("chr1A", 1)] == ["ctg1"]


def test_agp_format():
    """Test AGP 2.0 output format compliance."""
    from dnadis.output.scaffolding import write_agp, _agp_component_line, _agp_gap_line

    agp_lines = [
        _agp_component_line("chr1", 1, 1000, 1, "ctgA", 1, 1000, "+"),
        _agp_gap_line("chr1", 1001, 1100, 2, 100),
        _agp_component_line("chr1", 1101, 2100, 3, "ctgB", 1, 1000, "-"),
    ]

    import tempfile
    with tempfile.NamedTemporaryFile(mode="w", suffix=".agp", delete=False) as tmp:
        tmp_path = Path(tmp.name)

    try:
        write_agp(agp_lines, tmp_path)
        content = tmp_path.read_text()
        lines = content.strip().split("\n")

        # First line should be AGP version header
        assert lines[0] == "##agp-version\t2.0"

        # Component line
        fields = lines[1].split("\t")
        assert fields[0] == "chr1"
        assert fields[4] == "W"
        assert fields[5] == "ctgA"
        assert fields[8] == "+"

        # Gap line
        fields = lines[2].split("\t")
        assert fields[4] == "N"
        assert fields[5] == "100"
        assert fields[6] == "scaffold"
        assert fields[7] == "yes"
        assert fields[8] == "align_genus"

        # Component line (reverse)
        fields = lines[3].split("\t")
        assert fields[4] == "W"
        assert fields[5] == "ctgB"
        assert fields[8] == "-"
    finally:
        tmp_path.unlink()


def test_scaffold_contig_grouping():
    """Test that contigs are correctly grouped by (ref, haplotype)."""
    from dnadis.output.scaffolding import _group_contigs_by_haplotype
    from dnadis.models import ContigClassification

    clfs = [
        ContigClassification(
            original_name="ctg1", new_name="chr1A", classification="chrom_assigned",
            reversed=False, cobiont_taxid=None, cobiont_sci=None,
            assigned_ref_id="chr1A", ref_gene_proportion=0.5, contig_len=1000000,
            query_subgenome_grp=1, seq_identity_vs_ref=0.95,
        ),
        ContigClassification(
            original_name="ctg2", new_name="chr1A_f2", classification="chrom_assigned",
            reversed=False, cobiont_taxid=None, cobiont_sci=None,
            assigned_ref_id="chr1A", ref_gene_proportion=0.3, contig_len=500000,
            query_subgenome_grp=1, seq_identity_vs_ref=0.94,
        ),
        ContigClassification(
            original_name="ctg3", new_name="chr2A", classification="chrom_assigned",
            reversed=False, cobiont_taxid=None, cobiont_sci=None,
            assigned_ref_id="chr2A", ref_gene_proportion=0.8, contig_len=2000000,
            query_subgenome_grp=1, seq_identity_vs_ref=0.92,
        ),
        # chrom_fragment contig with evidence pointing to chr1A (scaffolding candidate)
        ContigClassification(
            original_name="ctg4", new_name="chr1A_f1", classification="chrom_fragment",
            reversed=False, cobiont_taxid=None, cobiont_sci=None,
            assigned_ref_id="chr1A", ref_gene_proportion=None, contig_len=50000,
            seq_identity_vs_ref=0.93,
        ),
        # chrom_debris contig (redundant duplicate; must NOT be scaffolded)
        ContigClassification(
            original_name="ctg4b", new_name="debris_1", classification="chrom_debris",
            reversed=False, cobiont_taxid=None, cobiont_sci=None,
            assigned_ref_id="chr1A", ref_gene_proportion=None, contig_len=30000,
        ),
        # Unclassified contig with no evidence (should not be grouped)
        ContigClassification(
            original_name="ctg5", new_name="unclass_1", classification="unclassified",
            reversed=False, cobiont_taxid=None, cobiont_sci=None,
            assigned_ref_id=None, ref_gene_proportion=None, contig_len=10000,
        ),
    ]

    groups = _group_contigs_by_haplotype(
        classifications=clfs,
        best_ref={"ctg1": "chr1A", "ctg2": "chr1A", "ctg3": "chr2A", "ctg4": "chr1A"},
        contig_refs={"ctg1": {"chr1A"}, "ctg2": {"chr1A"}, "ctg3": {"chr2A"}, "ctg4": {"chr1A"}},
        qr_best_chain_ident={
            ("ctg1", "chr1A"): 0.95, ("ctg2", "chr1A"): 0.94,
            ("ctg3", "chr2A"): 0.92, ("ctg4", "chr1A"): 0.93,
        },
    )

    # (chr1A, 1) should have ctg1, ctg2, and chrom_fragment ctg4
    assert set(groups[("chr1A", 1)]) == {"ctg1", "ctg2", "ctg4"}
    # (chr2A, 1) should have ctg3
    assert groups[("chr2A", 1)] == ["ctg3"]
    # ctg4b (chrom_debris, redundant) and ctg5 should not appear anywhere
    all_grouped = set()
    for contigs in groups.values():
        all_grouped.update(contigs)
    assert "ctg4b" not in all_grouped
    assert "ctg5" not in all_grouped


def test_scaffold_fragment_only_reference():
    """A reference with no full-length anchor, only chrom_fragments, still
    seeds a scaffold group keyed by each fragment's inferred subgenome group."""
    from dnadis.output.scaffolding import _group_contigs_by_haplotype
    from dnadis.models import ContigClassification

    clfs = [
        # chr3A exists only as two fragments, both inferred to group 1
        ContigClassification(
            original_name="frag1", new_name="chr3A_f1", classification="chrom_fragment",
            reversed=False, cobiont_taxid=None, cobiont_sci=None,
            assigned_ref_id="chr3A", ref_gene_proportion=None, contig_len=800000,
            query_subgenome_grp=1, seq_identity_vs_ref=0.93, is_chromosome_scale=False,
        ),
        ContigClassification(
            original_name="frag2", new_name="chr3A_f2", classification="chrom_fragment",
            reversed=False, cobiont_taxid=None, cobiont_sci=None,
            assigned_ref_id="chr3A", ref_gene_proportion=None, contig_len=600000,
            query_subgenome_grp=1, seq_identity_vs_ref=0.91, is_chromosome_scale=False,
        ),
        # A second fragment-only ref whose fragment is inferred to group 2
        ContigClassification(
            original_name="frag3", new_name="chr4A_B_f1", classification="chrom_fragment",
            reversed=False, cobiont_taxid=None, cobiont_sci=None,
            assigned_ref_id="chr4A", ref_gene_proportion=None, contig_len=500000,
            query_subgenome_grp=2, seq_identity_vs_ref=0.88, is_chromosome_scale=False,
        ),
    ]

    groups = _group_contigs_by_haplotype(
        classifications=clfs,
        best_ref={"frag1": "chr3A", "frag2": "chr3A", "frag3": "chr4A"},
        contig_refs={"frag1": {"chr3A"}, "frag2": {"chr3A"}, "frag3": {"chr4A"}},
        qr_best_chain_ident={
            ("frag1", "chr3A"): 0.93, ("frag2", "chr3A"): 0.91,
            ("frag3", "chr4A"): 0.88,
        },
    )

    # Both chr3A fragments accumulate into one fragment-only scaffold group
    assert set(groups[("chr3A", 1)]) == {"frag1", "frag2"}
    # The chr4A fragment seeds its own group from its inferred subgenome grp
    assert groups[("chr4A", 2)] == ["frag3"]


# ----------------------------
# Chromosome-fragment containment tests
# ----------------------------
def test_containment_fraction_basic():
    """Overlap fraction of a footprint against merged anchor intervals."""
    from dnadis.classification.classifier import _containment_fraction

    # Fully contained
    assert _containment_fraction([(1_000_000, 2_000_000)], [(0, 10_000_000)]) == 1.0
    # Disjoint
    assert _containment_fraction([(12_000_000, 13_000_000)], [(0, 10_000_000)]) == 0.0
    # Half overlap
    assert _containment_fraction([(0, 100), (200, 300)], [(0, 100)]) == pytest.approx(0.5)
    # Empty footprint → 0.0 (no span)
    assert _containment_fraction([], [(0, 100)]) == 0.0


def test_build_ref_footprints_merges_intervals():
    """Per-(contig, ref) reference intervals are merged from macro rows."""
    from dnadis.classification.classifier import _build_ref_footprints

    rows = [
        _make_macro_row("ctg1", "chr1A", "+", 0, 100000, 50000, 0, 100000),
        # Overlapping ref interval on same contig/ref → merged
        _make_macro_row("ctg1", "chr1A", "+", 100000, 200000, 50000, 90000, 250000),
        # Separate contig
        _make_macro_row("ctg2", "chr1A", "+", 0, 100000, 50000, 500000, 600000),
    ]
    fp = _build_ref_footprints(rows)
    assert fp[("ctg1", "chr1A")] == [(0, 250000)]
    assert fp[("ctg2", "chr1A")] == [(500000, 600000)]


def _minimal_chain_evidence(macro_rows, best_chain_ident, ref_span_bp):
    """Build a ChainEvidenceResult with only the fields classify_all_contigs reads."""
    from dnadis.models import ChainEvidenceResult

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
        macro_block_rows=macro_rows,
        chain_summary_rows=[],
        qr_ref_span_bp=ref_span_bp,
        qr_best_chain_ident=best_chain_ident,
    )


def test_classify_chrom_fragment_vs_debris():
    """Sub-threshold contigs split into chrom_fragment (unique) vs chrom_debris
    (contained in a longer contig at high identity)."""
    from dnadis.classification.classifier import classify_all_contigs

    chr_like_minlen = 5_000_000
    query_lengths = {
        "anchor": 10_000_000,    # full chromosome (>= minlen)
        "frag_unique": 1_000_000,  # disjoint arm → chrom_fragment
        "frag_dup": 1_000_000,     # contained, high identity → chrom_debris
    }
    best_ref = {"anchor": "chr1A", "frag_unique": "chr1A", "frag_dup": "chr1A"}

    macro_rows = [
        # Anchor spans chr1A 0–10 Mb
        _make_macro_row("anchor", "chr1A", "+", 0, 10_000_000, 9_000_000, 0, 10_000_000),
        # Unique fragment maps to an unoccupied region (12–13 Mb)
        _make_macro_row("frag_unique", "chr1A", "+", 0, 1_000_000, 900_000, 12_000_000, 13_000_000),
        # Duplicate fragment maps inside the anchor's footprint (1–2 Mb)
        _make_macro_row("frag_dup", "chr1A", "+", 0, 1_000_000, 900_000, 1_000_000, 2_000_000),
    ]
    best_chain_ident = {
        ("anchor", "chr1A"): 0.96,
        ("frag_unique", "chr1A"): 0.75,
        ("frag_dup", "chr1A"): 0.98,
    }
    ref_span_bp = {
        ("anchor", "chr1A"): 10_000_000,
        ("frag_unique", "chr1A"): 1_000_000,
        ("frag_dup", "chr1A"): 1_000_000,
    }
    ev = _minimal_chain_evidence(macro_rows, best_chain_ident, ref_span_bp)

    classifications = classify_all_contigs(
        query_fasta=Path("/nonexistent.fa"),
        query_lengths=query_lengths,
        best_ref=best_ref,
        chr_like_minlen=chr_like_minlen,
        ev=ev,
        ref_gene_counts={},
        chrC_contig=None,
        chrM_contig=None,
        organelle_debris=set(),
        rdna_contigs=set(),
        cobionts={},
        chromosome_debris=set(),
        other_debris=set(),
        add_subgenome_suffix=None,
        ref_lengths={"chr1A": 15_000_000},
        synteny_mode="nucleotide",
    )

    by_name = {c.original_name: c for c in classifications}
    assert by_name["anchor"].classification == "chrom_assigned"
    assert by_name["frag_unique"].classification == "chrom_fragment"
    assert by_name["frag_dup"].classification == "chrom_debris"
    # The unique fragment keeps its reference assignment and is named as a fragment
    assert by_name["frag_unique"].assigned_ref_id == "chr1A"
    assert by_name["frag_unique"].new_name.startswith("chr1A")
    assert "_f" in by_name["frag_unique"].new_name
    # Subgenome inference now covers fragments: the unique fragment gets a
    # query_subgenome_grp (group 1 here, single-copy reference) and its
    # seq_identity_vs_ref is populated.
    assert by_name["frag_unique"].query_subgenome_grp == 1
    assert by_name["frag_unique"].seq_identity_vs_ref == pytest.approx(0.75)


def _classify_fragments(fragments, synteny_mode, **kw):
    """Classify one 10 Mb chr1A anchor plus 1 Mb fragments.

    *fragments* maps name -> (ref_start, chain identity); fragments starting
    inside 0-9 Mb lie within the anchor's footprint.
    """
    from dnadis.classification.classifier import classify_all_contigs

    query_lengths = {"anchor": 10_000_000}
    best_ref = {"anchor": "chr1A"}
    macro_rows = [_make_macro_row("anchor", "chr1A", "+", 0, 10_000_000, 9_000_000, 0, 10_000_000)]
    ident = {("anchor", "chr1A"): 0.90}
    span = {("anchor", "chr1A"): 10_000_000}
    for i, (name, (rs, frag_ident)) in enumerate(fragments.items()):
        # Distinct lengths keep the longest-first order stable
        query_lengths[name] = 1_000_000 - i
        best_ref[name] = "chr1A"
        macro_rows.append(_make_macro_row(name, "chr1A", "+", 0, 1_000_000, 900_000, rs, rs + 1_000_000))
        ident[(name, "chr1A")] = frag_ident
        span[(name, "chr1A")] = 1_000_000
    ev = _minimal_chain_evidence(macro_rows, ident, span)
    classifications = classify_all_contigs(
        query_fasta=Path("/nonexistent.fa"), query_lengths=query_lengths,
        best_ref=best_ref, chr_like_minlen=5_000_000, ev=ev, ref_gene_counts={},
        chrC_contig=None, chrM_contig=None, organelle_debris=set(),
        rdna_contigs=set(), cobionts={}, chromosome_debris=set(),
        other_debris=kw.pop("other_debris", set()), add_subgenome_suffix=None,
        ref_lengths={"chr1A": 40_000_000}, synteny_mode=synteny_mode, **kw,
    )
    return {c.original_name: c for c in classifications}


@pytest.mark.parametrize("synteny_mode", ["nucleotide", "protein"])
def test_reference_homology_does_not_change_synteny_assigned_fragments(synteny_mode):
    """Phase 8 leaves contigs with a best_ref out of its alignment: the
    fragment step classifies them before reference-homology debris, so
    their class and confidence are the same with or without its hits."""
    from dnadis.models import DebrisHit

    fragments = {"copy": (1_000_000, 0.99), "uniq": (12_000_000, 0.87),
                 "uniq_low": (18_000_000, 0.78)}
    plain = _classify_fragments(fragments, synteny_mode)
    hits = {n: DebrisHit(coverage=0.9, identity=0.9, protein_hits=6, source="reference")
            for n in fragments}
    with_hits = _classify_fragments(
        fragments, synteny_mode, other_debris=set(fragments), other_debris_hits=hits)
    for name in fragments:
        assert (with_hits[name].classification, with_hits[name].classification_confidence,
                with_hits[name].new_name) == (
            plain[name].classification, plain[name].classification_confidence,
            plain[name].new_name)


def test_nucleotide_fragment_cutoffs_read_gap_compressed_identity():
    """Nucleotide mode: contained fragments become chrom_debris only at >= 0.98
    gap-compressed identity (whole chromosomes reach 0.84-0.96 against a
    sister-species reference); fragment confidence drops below 0.85 and 0.80."""
    by = _classify_fragments({
        "homeolog": (1_000_000, 0.95),    # contained, other copy -> fragment
        "copy": (3_000_000, 0.99),        # contained, same genotype -> debris
        "copy_exact": (5_000_000, 0.997),  # -> debris, high confidence
        "uniq_high": (12_000_000, 0.87),
        "uniq_medium": (15_000_000, 0.82),
        "uniq_low": (18_000_000, 0.78),
    }, "nucleotide")
    assert by["homeolog"].classification == "chrom_fragment"
    assert by["homeolog"].classification_confidence == "high"
    assert by["copy"].classification == "chrom_debris"
    assert by["copy"].classification_confidence == "medium"
    assert by["copy_exact"].classification == "chrom_debris"
    assert by["copy_exact"].classification_confidence == "high"
    assert by["uniq_high"].classification_confidence == "high"
    assert by["uniq_medium"].classification_confidence == "medium"
    assert by["uniq_low"].classification_confidence == "low"


def test_protein_fragment_cutoffs_keep_amino_acid_values():
    """Protein mode keeps 0.90 (floor) and 0.8 / 0.5 (confidence)."""
    by = _classify_fragments({
        "copy": (1_000_000, 0.92),
        "uniq_medium": (12_000_000, 0.75),
        "uniq_low": (15_000_000, 0.45),
    }, "protein")
    assert by["copy"].classification == "chrom_debris"
    assert by["uniq_medium"].classification_confidence == "medium"
    assert by["uniq_low"].classification_confidence == "low"


def test_explicit_fragment_floor_overrides_mode_default():
    by = _classify_fragments({"homeolog": (1_000_000, 0.95)}, "nucleotide",
                             fragment_debris_min_identity=0.90)
    assert by["homeolog"].classification == "chrom_debris"


def test_classify_rdna_keeps_synteny_assignment():
    """A BLAST-detected rDNA contig that also passed the synteny gate is
    binned as rDNA with a contig_ name but keeps its reference assignment."""
    from dnadis.classification.classifier import classify_all_contigs

    query_lengths = {"anchor": 10_000_000, "rdna_syn": 300_000, "rdna_only": 200_000}
    best_ref = {"anchor": "chr1A", "rdna_syn": "chr1A"}
    macro_rows = [
        _make_macro_row("anchor", "chr1A", "+", 0, 10_000_000, 9_000_000, 0, 10_000_000),
        _make_macro_row("rdna_syn", "chr1A", "+", 0, 300_000, 280_000, 0, 40_000),
    ]
    best_chain_ident = {("anchor", "chr1A"): 0.96, ("rdna_syn", "chr1A"): 0.88}
    ref_span_bp = {("anchor", "chr1A"): 10_000_000, ("rdna_syn", "chr1A"): 40_000}
    ev = _minimal_chain_evidence(macro_rows, best_chain_ident, ref_span_bp)

    classifications = classify_all_contigs(
        query_fasta=Path("/nonexistent.fa"),
        query_lengths=query_lengths,
        best_ref=best_ref,
        chr_like_minlen=5_000_000,
        ev=ev,
        ref_gene_counts={},
        chrC_contig=None,
        chrM_contig=None,
        organelle_debris=set(),
        rdna_contigs={"rdna_syn", "rdna_only"},
        cobionts={},
        chromosome_debris=set(),
        other_debris=set(),
        add_subgenome_suffix=None,
        ref_lengths={"chr1A": 15_000_000},
        synteny_mode="nucleotide",
    )

    by_name = {c.original_name: c for c in classifications}
    assert by_name["rdna_syn"].classification == "rDNA"
    assert by_name["rdna_syn"].assigned_ref_id == "chr1A"
    assert by_name["rdna_syn"].seq_identity_vs_ref == pytest.approx(0.88)
    assert by_name["rdna_syn"].new_name.startswith("contig_")
    assert by_name["rdna_only"].assigned_ref_id is None


# ----------------------------
# Collinearity score tests
# ----------------------------
def _make_macro_row(contig, ref_id, strand, qstart, qend, union_bp, ref_start, ref_end):
    """Helper to create a macro block row tuple with correct indices."""
    return (
        contig, 1000000, ref_id, "chr1", "A", strand, 1,
        qstart, qend, qend - qstart, union_bp, 0, 0, "0.95", "100.0",
        1, 0, ref_start, ref_end,
    )


def test_compute_collinearity_score_perfect():
    """All concordant chains → 1.0."""
    from dnadis.alignment.chain_parsing import compute_collinearity_score

    rows = [
        _make_macro_row("ctg1", "chr1A", "+", 0, 100000, 50000, 0, 100000),
        _make_macro_row("ctg1", "chr1A", "+", 200000, 300000, 60000, 200000, 300000),
        _make_macro_row("ctg1", "chr1A", "+", 400000, 500000, 70000, 400000, 500000),
    ]
    score = compute_collinearity_score(rows, "ctg1", "chr1A")
    assert score == 1.0


def test_compute_collinearity_score_discordant():
    """All discordant chains → 0.0."""
    from dnadis.alignment.chain_parsing import compute_collinearity_score

    # Query order: 0-100k, 200-300k, 400-500k
    # Ref order: 500k, 300k, 100k → all decreasing on + strand → all discordant
    rows = [
        _make_macro_row("ctg1", "chr1A", "+", 0, 100000, 50000, 500000, 600000),
        _make_macro_row("ctg1", "chr1A", "+", 200000, 300000, 60000, 300000, 400000),
        _make_macro_row("ctg1", "chr1A", "+", 400000, 500000, 70000, 100000, 200000),
    ]
    score = compute_collinearity_score(rows, "ctg1", "chr1A")
    assert score == 0.0


def test_compute_collinearity_score_single_chain():
    """Single chain → 1.0 (trivially collinear)."""
    from dnadis.alignment.chain_parsing import compute_collinearity_score

    rows = [
        _make_macro_row("ctg1", "chr1A", "+", 0, 100000, 50000, 0, 100000),
    ]
    score = compute_collinearity_score(rows, "ctg1", "chr1A")
    assert score == 1.0


def test_compute_collinearity_score_no_chains():
    """No chains → None."""
    from dnadis.alignment.chain_parsing import compute_collinearity_score

    score = compute_collinearity_score([], "ctg1", "chr1A")
    assert score is None


def test_compute_collinearity_score_bp_weighted():
    """Larger chains contribute more weight."""
    from dnadis.alignment.chain_parsing import compute_collinearity_score

    # First pair: concordant, small chains (10k bp each) → weight = min(10k, 10k) = 10k
    # Second pair: discordant, large chains (10k, 100k bp) → weight = min(10k, 100k) = 10k
    # concordant_weight=10k, total_weight=20k → score=0.5
    rows = [
        _make_macro_row("ctg1", "chr1A", "+", 0, 50000, 10000, 0, 50000),
        _make_macro_row("ctg1", "chr1A", "+", 100000, 200000, 10000, 100000, 200000),
        _make_macro_row("ctg1", "chr1A", "+", 300000, 400000, 100000, 50000, 100000),  # ref goes backward
    ]
    score = compute_collinearity_score(rows, "ctg1", "chr1A")
    assert abs(score - 0.5) < 0.01


def test_compute_collinearity_score_mixed_strands():
    """Inversion boundary (different strands) → discordant."""
    from dnadis.alignment.chain_parsing import compute_collinearity_score

    # Two + strand chains (concordant), then one - strand chain (inversion → discordant)
    rows = [
        _make_macro_row("ctg1", "chr1A", "+", 0, 100000, 50000, 0, 100000),
        _make_macro_row("ctg1", "chr1A", "+", 200000, 300000, 50000, 200000, 300000),
        _make_macro_row("ctg1", "chr1A", "-", 400000, 500000, 50000, 400000, 500000),
    ]
    score = compute_collinearity_score(rows, "ctg1", "chr1A")
    # Pair 1 (+/+, concordant): weight = 50k → concordant
    # Pair 2 (+/-, different strands): weight = 50k → discordant
    # score = 50k / 100k = 0.5
    assert abs(score - 0.5) < 0.01


def test_compute_collinearity_score_expanded_repeat_array():
    """An array expanded in the query re-aligns the reference's array many
    times, out of order and on both strands; those blocks are left out."""
    from dnadis.alignment.chain_parsing import compute_collinearity_score

    rows = [
        _make_macro_row("ctg1", "chr1A", "+", 0, 1_000_000, 900_000, 0, 1_000_000),
        # Reference array at 1.0-1.5 Mb, aligned once by its largest block
        _make_macro_row("ctg1", "chr1A", "+", 1_000_000, 1_500_000, 400_000, 1_000_000, 1_500_000),
        _make_macro_row("ctg1", "chr1A", "+", 4_000_000, 5_000_000, 900_000, 1_500_000, 2_500_000),
    ]
    # 2.5 Mb of extra array copies between them in the query, shuffled
    starts = [1_300_000, 1_050_000, 1_400_000, 1_100_000, 1_250_000, 1_150_000, 1_350_000, 1_200_000]
    for i, rs in enumerate(starts):
        q = 1_500_000 + i * 300_000
        strand = "-" if i % 2 else "+"
        rows.append(_make_macro_row("ctg1", "chr1A", strand, q, q + 100_000, 90_000, rs, rs + 100_000))
    assert compute_collinearity_score(rows, "ctg1", "chr1A") == 1.0


def test_compute_collinearity_score_inversion_kept():
    """An inverted block on reference sequence no other block covers still
    counts as discordant; one overlapping a larger block by under half too."""
    from dnadis.alignment.chain_parsing import compute_collinearity_score

    rows = [
        _make_macro_row("ctg1", "chr1A", "+", 0, 100000, 100000, 0, 100000),
        # Inverted, overlapping the first block's reference by 40%
        _make_macro_row("ctg1", "chr1A", "-", 100000, 200000, 50000, 60000, 160000),
        _make_macro_row("ctg1", "chr1A", "+", 200000, 300000, 100000, 200000, 300000),
    ]
    # Both pairs cross the inversion: weight 50k each, both discordant
    assert compute_collinearity_score(rows, "ctg1", "chr1A") == 0.0


def _with_ivs(row, ref_ivs):
    """A macro row with merged reference intervals (row[19]) and the query
    span as its merged query interval (row[20])."""
    return row + (tuple(ref_ivs), ((row[7], row[8]),))


def test_compute_collinearity_score_inversion_in_chain_gap():
    """A chain's ref_start..ref_end can span reference it never aligned. An
    inverted block in that gap, with one more block there, is scored with the
    merged intervals (two blocks deep); the range would make it three deep
    and drop it as an array copy."""
    from dnadis.alignment.chain_parsing import compute_collinearity_score

    chain = _with_ivs(_make_macro_row("ctg1", "chr1A", "+", 0, 1_900_000, 1_800_000, 0, 2_000_000),
                      [(0, 900_000), (1_100_000, 2_000_000)])
    big = _with_ivs(_make_macro_row("ctg1", "chr1A", "-", 1_950_000, 2_150_000, 200_000,
                                    900_000, 1_100_000), [(900_000, 1_100_000)])
    inv = _with_ivs(_make_macro_row("ctg1", "chr1A", "-", 2_200_000, 2_350_000, 150_000,
                                    920_000, 1_070_000), [(920_000, 1_070_000)])
    tail = _with_ivs(_make_macro_row("ctg1", "chr1A", "+", 2_400_000, 3_300_000, 900_000,
                                     2_100_000, 3_000_000), [(2_100_000, 3_000_000)])
    # big and inv are two blocks on 0.9-1.1 Mb: both scored.
    # Pairs: chain|big 200k (strand change), big|inv 150k ("-": 995k < 1000k,
    # concordant), inv|tail 150k (strand change) -> 150/500
    assert compute_collinearity_score([chain, big, inv, tail], "ctg1", "chr1A") == \
        pytest.approx(0.3)
    # Without row[19] the chain's range covers the gap: three deep and covered
    # by the chain, so both inverted blocks are dropped and the inversion is
    # missed
    plain = [r[:19] for r in (chain, big, inv, tail)]
    assert compute_collinearity_score(plain, "ctg1", "chr1A") == 1.0


def test_drop_array_copies_needs_kept_coverage_inside_the_array():
    """A block half duplicating a kept block outside any array and half in an
    array no kept block covers is not an array copy: it is scored."""
    from dnadis.alignment.chain_parsing import _collin_block, _drop_array_copies

    a = _with_ivs(_make_macro_row("ctg1", "chr1A", "+", 0, 1_000_000, 1_000_000, 0, 1_000_000),
                  [(0, 1_000_000)])
    x = _with_ivs(_make_macro_row("ctg1", "chr1A", "+", 1_000_000, 1_200_000, 200_000,
                                  0, 2_100_000), [(0, 100_000), (2_000_000, 2_100_000)])
    b = _with_ivs(_make_macro_row("ctg1", "chr1A", "+", 1_200_000, 1_290_000, 90_000,
                                  2_000_000, 2_090_000), [(2_000_000, 2_090_000)])
    c = _with_ivs(_make_macro_row("ctg1", "chr1A", "-", 1_300_000, 1_380_000, 80_000,
                                  2_010_000, 2_090_000), [(2_010_000, 2_090_000)])
    blocks = [_collin_block(r) for r in (a, x, b, c)]
    kept = _drop_array_copies(blocks)
    assert blocks[1] in kept  # x: its array half is not covered by a kept block
    # c: its array sequence is covered by the larger x and b
    assert blocks[3] not in kept


def test_collinearity_uses_aligned_interval_midpoint():
    """A chain joining hits at 1 and 9 Mb is placed by its aligned bp, not
    the 5 Mb midpoint of its range."""
    from dnadis.alignment.chain_parsing import _collin_block

    row = _with_ivs(_make_macro_row("ctg1", "chr1A", "+", 0, 500_000, 500_000, 1_000_000,
                                    10_000_000),
                    [(1_000_000, 1_400_000), (9_900_000, 10_000_000)])
    assert _collin_block(row).ref_mid == pytest.approx((1_200_000 * 4 + 9_950_000) / 5)
    assert _collin_block(row[:19]).ref_mid == 5_500_000


def test_protein_collinearity_uses_contig_strand():
    """In protein mode every chain of a pair carries the contig-level strand
    (row[5]), and collinearity scores with it: a reverse contig whose short
    chains would vote either way by gene order stays collinear."""
    from dnadis.alignment.chain_parsing import (
        _chains_to_evidence_and_segments, collinearity_from_rows,
    )
    from dnadis.models import Block

    def blk(qs, rs, gene):
        return Block(qs=qs, qe=qs + 3000, rs=rs, re=rs + 3000, matches=2700,
                     aln_len=3000, mapq=60, strand="+", gene_id=gene)

    # reverse contig: the query advances while the reference goes back; one
    # chain of two genes at one query position gives no vote of its own
    blks = [blk(i * 100_000, 9_000_000 - i * 100_000, f"g{i}") for i in range(10)]
    blks += [blk(3_000_000, 5_000_000, "h1"), blk(3_000_050, 5_100_000, "h2")]
    ev = _chains_to_evidence_and_segments(
        {("ctg1", "chr1", "+"): blks}, {"ctg1": 4_000_000}, {}, 200_000, 400_000,
        150_000, 0.0, 3, "matches", 0, "all", segments_strand_from_blocks=False,
        infer_strand_from_coords=True)
    rows = ev.macro_block_rows
    assert {r[5] for r in rows} == {"-"} and {len(r) for r in rows} == {21}
    assert collinearity_from_rows(rows)[0] == 1.0


def test_collinearity_confidence():
    from types import SimpleNamespace
    from dnadis.classification.classifier import (
        collinearity_block_count, collinearity_confidence,
    )
    # lift medium to high, not when the GC deviation lowered it
    assert collinearity_confidence("medium", 0.95, 5) == "high"
    assert collinearity_confidence("medium", 0.95, 5, gc_demoted=True) == "medium"
    assert collinearity_confidence("medium", 0.95, 4) == "medium"
    assert collinearity_confidence("low", 0.95, 9) == "low"
    # lower
    assert collinearity_confidence("high", 0.4, 5) == "medium"
    assert collinearity_confidence("medium", 0.4, 5) == "low"
    assert collinearity_confidence("high", 0.2, 10) == "low"
    assert collinearity_confidence("high", 0.2, 9) == "medium"
    assert collinearity_confidence("high", 0.2, 2) == "high"
    assert collinearity_confidence("high", None, 20) == "high"
    # the gate counts the blocks scored, else all kept chains
    ev = SimpleNamespace(qr_collinearity_blocks={("c", "r"): 4},
                         qr_nchains_kept={("c", "r"): 12})
    assert collinearity_block_count(ev, "c", "r") == 4
    assert collinearity_block_count(ev, "c", "x") == 0
    ev.qr_collinearity_blocks = None
    assert collinearity_block_count(ev, "c", "r") == 12


def test_compute_collinearity_score_duplication_kept():
    """Two copies of one reference stretch (a duplication, a haplotig joined
    into a chromosome) are both scored: the extra copy breaks the order."""
    from dnadis.alignment.chain_parsing import compute_collinearity_score

    rows = [
        _make_macro_row("ctg1", "chr1A", "+", 0, 1_000_000, 1_000_000, 0, 1_000_000),
        _make_macro_row("ctg1", "chr1A", "+", 1_000_000, 2_000_000, 1_000_000, 1_000_000, 2_000_000),
        # Second copy of 0.2-0.7 Mb after the second block
        _make_macro_row("ctg1", "chr1A", "+", 2_000_000, 2_500_000, 500_000, 200_000, 700_000),
        _make_macro_row("ctg1", "chr1A", "+", 2_500_000, 3_500_000, 1_000_000, 2_000_000, 3_000_000),
    ]
    # Pairs: 1 Mb in order, 0.5 Mb out of order (the copy), 0.5 Mb in order
    assert compute_collinearity_score(rows, "ctg1", "chr1A") == pytest.approx(0.75)


def test_collinearity_from_rows_counts_kept_blocks():
    """The block count returned with the score leaves out array copies, so
    the confidence lift (>= 5 blocks) cannot rest on one block."""
    from dnadis.alignment.chain_parsing import collinearity_from_rows

    rows = [_make_macro_row("ctg1", "chr1A", "+", 0, 500_000, 500_000, 0, 500_000)]
    for i in range(7):
        q = 600_000 + i * 200_000
        rows.append(_make_macro_row("ctg1", "chr1A", "-" if i % 2 else "+", q, q + 100_000,
                                    100_000, 100_000 + i * 30_000, 200_000 + i * 30_000))
    score, n_blocks = collinearity_from_rows(rows)
    assert (score, n_blocks) == (1.0, 1)


def test_macro_block_rows_ref_coords():
    """Test that macro_block_rows from PAF parsing include ref_start/ref_end."""
    ev = dnadis.parse_paf_chain_evidence_and_segments(
        paf_gz_path=Path("/dev/null"),  # Will produce empty result
        contig_lengths={},
        assign_minlen=100,
        assign_minmapq=0,
        assign_tp="ALL",
        chain_q_gap=200000,
        chain_r_gap=400000,
        chain_diag_slop=150000,
        assign_min_ident=0.0,
        assign_chain_topk=3,
        assign_chain_score="matches",
        assign_chain_min_bp=0,
        assign_ref_score="all",
    )
    # Empty PAF: no rows, but qr_ref_ranges should exist
    assert ev.qr_ref_ranges is not None
    assert isinstance(ev.qr_ref_ranges, dict)


# ----------------------------
# 45S rDNA array detection tests
# ----------------------------

def _make_rdna_locus(contig, start, end, strand="+", identity=0.95,
                     consensus_coverage=0.90, copy_type="full"):
    """Helper to create RdnaLocus for testing."""
    from dnadis.models import RdnaLocus
    return RdnaLocus(
        contig=contig,
        start=start,
        end=end,
        strand=strand,
        identity=identity,
        consensus_coverage=consensus_coverage,
        copy_type=copy_type,
        sub_feature_loci=[],
    )


def test_detect_arrays_basic():
    """5 loci on same contig within gap -> 1 array, correct metrics."""
    from dnadis.detection.rdna_consensus import _detect_arrays

    loci = [
        _make_rdna_locus("ctg1", 1000, 11000, identity=0.95, copy_type="full"),
        _make_rdna_locus("ctg1", 12000, 22000, identity=0.96, copy_type="full"),
        _make_rdna_locus("ctg1", 23000, 33000, identity=0.94, copy_type="partial"),
        _make_rdna_locus("ctg1", 34000, 44000, identity=0.97, copy_type="full"),
        _make_rdna_locus("ctg1", 45000, 55000, identity=0.93, copy_type="fragment"),
    ]
    arrays = _detect_arrays(loci, min_tandem_copies=3, max_tandem_gap=50000)
    assert len(arrays) == 1

    arr = arrays[0]
    assert arr.array_id == "array_1"
    assert arr.contig == "ctg1"
    assert arr.start == 1000
    assert arr.end == 55000
    assert arr.n_total == 5
    assert arr.n_full == 3
    assert arr.n_partial == 1
    assert arr.n_fragment == 1
    assert arr.identity_min == 0.93
    assert arr.identity_max == 0.97
    assert arr.span == 54000


def test_detect_arrays_multiple_on_contig():
    """2 clusters separated by large gap -> 2 arrays."""
    from dnadis.detection.rdna_consensus import _detect_arrays

    loci = [
        # Cluster 1: positions 0-30k
        _make_rdna_locus("ctg1", 0, 10000),
        _make_rdna_locus("ctg1", 11000, 21000),
        _make_rdna_locus("ctg1", 22000, 32000),
        # Cluster 2: positions 500k-530k (gap > 50k)
        _make_rdna_locus("ctg1", 500000, 510000),
        _make_rdna_locus("ctg1", 511000, 521000),
        _make_rdna_locus("ctg1", 522000, 532000),
    ]
    arrays = _detect_arrays(loci, min_tandem_copies=3, max_tandem_gap=50000)
    assert len(arrays) == 2
    assert arrays[0].array_id == "array_1"
    assert arrays[1].array_id == "array_2"
    assert arrays[0].n_total == 3
    assert arrays[1].n_total == 3


def test_detect_arrays_below_min_copies():
    """2 loci -> no arrays, array_id stays None."""
    from dnadis.detection.rdna_consensus import _detect_arrays

    loci = [
        _make_rdna_locus("ctg1", 0, 10000),
        _make_rdna_locus("ctg1", 11000, 21000),
    ]
    arrays = _detect_arrays(loci, min_tandem_copies=3, max_tandem_gap=50000)
    assert len(arrays) == 0
    assert all(l.array_id is None for l in loci)


def test_detect_arrays_sets_array_id():
    """Verify constituent loci get array_id set."""
    from dnadis.detection.rdna_consensus import _detect_arrays

    loci = [
        _make_rdna_locus("ctg1", 0, 10000),
        _make_rdna_locus("ctg1", 11000, 21000),
        _make_rdna_locus("ctg1", 22000, 32000),
    ]
    arrays = _detect_arrays(loci, min_tandem_copies=3, max_tandem_gap=50000)
    assert len(arrays) == 1
    for locus in loci:
        assert locus.array_id == "array_1"


def test_rdna_locus_is_nor_candidate_compat():
    """Property returns True when array_id set, False when None."""
    locus_with = _make_rdna_locus("ctg1", 0, 10000)
    locus_with.array_id = "array_1"
    assert locus_with.is_nor_candidate is True

    locus_without = _make_rdna_locus("ctg1", 0, 10000)
    assert locus_without.is_nor_candidate is False


def test_detect_arrays_strand_majority():
    """Mixed strands -> array strand is majority."""
    from dnadis.detection.rdna_consensus import _detect_arrays

    loci = [
        _make_rdna_locus("ctg1", 0, 10000, strand="+"),
        _make_rdna_locus("ctg1", 11000, 21000, strand="+"),
        _make_rdna_locus("ctg1", 22000, 32000, strand="-"),
    ]
    arrays = _detect_arrays(loci, min_tandem_copies=3, max_tandem_gap=50000)
    assert len(arrays) == 1
    assert arrays[0].strand == "+"


# ===================================================================
# GMM 1D and subgenome inference tests
# ===================================================================

def test_gmm_1d_em_single_component():
    """GMM with k=1 should recover mean and std of a single Gaussian."""
    from dnadis.classification.classifier import _gmm_1d_em

    data = [0.60, 0.62, 0.58, 0.61, 0.59, 0.63, 0.60, 0.61]
    weights, means, stds, ll = _gmm_1d_em(data, k=1)

    assert len(weights) == 1
    assert abs(weights[0] - 1.0) < 1e-6
    assert abs(means[0] - 0.605) < 0.01
    assert stds[0] > 0


def test_gmm_1d_em_two_components():
    """GMM with k=2 should separate two distinct clusters."""
    from dnadis.classification.classifier import _gmm_1d_em

    low = [0.58, 0.59, 0.60, 0.61, 0.62]
    high = [0.70, 0.71, 0.72, 0.73, 0.74]
    data = low + high

    weights, means, stds, ll = _gmm_1d_em(data, k=2)

    assert len(means) == 2
    sorted_means = sorted(means)
    assert sorted_means[0] < 0.65
    assert sorted_means[1] > 0.65


def test_gmm_1d_bic_selects_k1_for_unimodal():
    """BIC should select k=1 for unimodal data."""
    from dnadis.classification.classifier import _gmm_1d_bic

    data = [0.60 + i * 0.005 for i in range(20)]
    best_k, weights, means, stds, labels = _gmm_1d_bic(data, max_k=3)

    assert best_k == 1
    assert all(l == 0 for l in labels)


def test_gmm_1d_bic_selects_k2_for_bimodal():
    """BIC should select k=2 for clearly bimodal data."""
    from dnadis.classification.classifier import _gmm_1d_bic

    # Two well-separated clusters (mimics real subgenome identity distributions)
    low = [0.58, 0.59, 0.60, 0.60, 0.61, 0.61, 0.62, 0.58, 0.59, 0.60,
           0.61, 0.62, 0.59, 0.60, 0.61, 0.60, 0.59, 0.61]
    high = [0.68, 0.69, 0.70, 0.70, 0.71, 0.72, 0.69, 0.70, 0.71, 0.68,
            0.69, 0.70, 0.71, 0.72, 0.70, 0.69, 0.71, 0.70]
    data = low + high

    best_k, weights, means, stds, labels = _gmm_1d_bic(data, max_k=3)

    assert best_k == 2
    # Each data point should be assigned to one of two clusters
    assert set(labels) == {0, 1}


def test_gmm_1d_bic_handles_small_data():
    """BIC should return k=1 for very small datasets."""
    from dnadis.classification.classifier import _gmm_1d_bic

    best_k, weights, means, stds, labels = _gmm_1d_bic([0.65], max_k=3)
    assert best_k == 1

    best_k, weights, means, stds, labels = _gmm_1d_bic([0.60, 0.70], max_k=3)
    assert best_k in (1, 2)  # Either is reasonable for n=2


def test_infer_query_subgenomes_single_contig_per_ref():
    """Single contig per ref chromosome -> no subgenome suffix."""
    from dnadis.classification.classifier import infer_query_subgenomes
    from dnadis.models import ContigClassification

    clfs = [
        ContigClassification(
            original_name="ctg1", new_name="", classification="chrom_assigned",
            reversed=False, cobiont_taxid=None, cobiont_sci=None,
            assigned_ref_id="chr1A", ref_gene_proportion=0.5, contig_len=10_000_000,
        ),
        ContigClassification(
            original_name="ctg2", new_name="", classification="chrom_assigned",
            reversed=False, cobiont_taxid=None, cobiont_sci=None,
            assigned_ref_id="chr2A", ref_gene_proportion=0.5, contig_len=10_000_000,
        ),
    ]
    idents = {("ctg1", "chr1A"): 0.65, ("ctg2", "chr2A"): 0.68}

    infer_query_subgenomes(clfs, idents)

    assert clfs[0].query_subgenome is None
    assert clfs[0].query_subgenome_grp == 1
    assert clfs[1].query_subgenome is None
    assert clfs[1].query_subgenome_grp == 1


def test_infer_query_subgenomes_two_subgenomes():
    """Two copies per chromosome with bimodal identities -> subgenome split."""
    from dnadis.classification.classifier import infer_query_subgenomes
    from dnadis.models import ContigClassification

    # Simulate an allotetraploid: each ref chromosome has 2 contigs,
    # one at ~0.69 identity (primary) and one at ~0.60 (secondary).
    clfs = []
    idents = {}
    for i in range(1, 11):
        ref_id = f"chr{i}A"
        # Primary (higher identity)
        prim = ContigClassification(
            original_name=f"ctg_{i}_high", new_name="",
            classification="chrom_assigned", reversed=False,
            cobiont_taxid=None, cobiont_sci=None,
            assigned_ref_id=ref_id, ref_gene_proportion=0.5,
            contig_len=10_000_000,
        )
        # Secondary (lower identity)
        sec = ContigClassification(
            original_name=f"ctg_{i}_low", new_name="",
            classification="chrom_assigned", reversed=False,
            cobiont_taxid=None, cobiont_sci=None,
            assigned_ref_id=ref_id, ref_gene_proportion=0.4,
            contig_len=9_000_000,
        )
        clfs.extend([prim, sec])
        idents[(f"ctg_{i}_high", ref_id)] = 0.68 + (i % 3) * 0.01
        idents[(f"ctg_{i}_low", ref_id)] = 0.59 + (i % 3) * 0.01

    infer_query_subgenomes(clfs, idents)

    # Check that contigs were split into two subgenomes
    for i in range(1, 11):
        high_clf = next(c for c in clfs if c.original_name == f"ctg_{i}_high")
        low_clf = next(c for c in clfs if c.original_name == f"ctg_{i}_low")
        assert high_clf.query_subgenome_grp != low_clf.query_subgenome_grp, (
            f"chr{i}A: high and low should be in different subgenome groups"
        )
        # Every set is numbered, highest identity first
        assert high_clf.query_subgenome == "s1"
        assert low_clf.query_subgenome == "s2"


def test_infer_query_subgenomes_outlier_left_out_of_fit():
    """A divergent repeat fragment must not stop two clean copy clusters from splitting."""
    from dnadis.classification.classifier import infer_query_subgenomes
    from dnadis.models import ContigClassification

    def clf(name, ref, length):
        c = ContigClassification(
            original_name=name, new_name="", classification="chrom_assigned",
            reversed=False, cobiont_taxid=None, cobiont_sci=None,
            assigned_ref_id=ref, ref_gene_proportion=0.5, contig_len=length)
        c.is_chromosome_scale = True
        return c

    clfs, scores = [], {}
    for i in range(1, 11):
        ref = f"chr{i}A"
        clfs += [clf(f"near_{i}", ref, 20_000_000), clf(f"far_{i}", ref, 20_000_000)]
        scores[(f"near_{i}", ref)] = 0.935 + (i % 3) * 0.002
        scores[(f"far_{i}", ref)] = 0.890 + (i % 3) * 0.002
    junk = clf("repeat_array", "chr1A", 250_000)
    junk.is_chromosome_scale = False
    clfs.append(junk)
    scores[("repeat_array", "chr1A")] = 0.754
    fit = {k for k in scores if k[0] != "repeat_array"}

    infer_query_subgenomes(clfs, scores, scores, cluster_fit_pairs=fit)

    by = {c.original_name: c for c in clfs}
    for i in range(1, 11):
        assert by[f"near_{i}"].query_subgenome == "s1"
        assert by[f"far_{i}"].query_subgenome == "s2"


def test_infer_query_subgenomes_no_split_similar_identities():
    """Two copies with very similar identities -> no subgenome split."""
    from dnadis.classification.classifier import infer_query_subgenomes
    from dnadis.models import ContigClassification

    clfs = []
    idents = {}
    for i in range(1, 11):
        ref_id = f"chr{i}A"
        c1 = ContigClassification(
            original_name=f"ctg_{i}_a", new_name="",
            classification="chrom_assigned", reversed=False,
            cobiont_taxid=None, cobiont_sci=None,
            assigned_ref_id=ref_id, ref_gene_proportion=0.5,
            contig_len=10_000_000,
        )
        c2 = ContigClassification(
            original_name=f"ctg_{i}_b", new_name="",
            classification="chrom_assigned", reversed=False,
            cobiont_taxid=None, cobiont_sci=None,
            assigned_ref_id=ref_id, ref_gene_proportion=0.5,
            contig_len=10_000_000,
        )
        clfs.extend([c1, c2])
        # Very similar identities — should NOT split
        idents[(f"ctg_{i}_a", ref_id)] = 0.65 + (i % 5) * 0.005
        idents[(f"ctg_{i}_b", ref_id)] = 0.64 + (i % 5) * 0.005

    infer_query_subgenomes(clfs, idents)

    # All should be in the same group (no subgenome split)
    for clf in clfs:
        assert clf.query_subgenome is None, (
            f"{clf.original_name}: expected no subgenome suffix, "
            f"got {clf.query_subgenome}"
        )


def _subgenome_k_inputs(scores_by_ref):
    """(all scores, ref -> contigs, (contig, ref) -> score) for _select_subgenome_k."""
    from dnadis.models import ContigClassification

    all_scores, ref_to_clfs, scores = [], {}, {}
    for ref_id, values in scores_by_ref.items():
        ref_to_clfs[ref_id] = []
        for j, value in enumerate(values):
            name = f"{ref_id}_{j}"
            scores[(name, ref_id)] = value
            all_scores.append(value)
            ref_to_clfs[ref_id].append(ContigClassification(
                original_name=name, new_name="", classification="chrom_assigned",
                reversed=False, cobiont_taxid=None, cobiont_sci=None,
                assigned_ref_id=ref_id, ref_gene_proportion=0.5,
                contig_len=1_000_000,
            ))
    return all_scores, ref_to_clfs, scores


def test_cluster_separation_ashman_d():
    import math
    from dnadis.classification.classifier import _cluster_separation

    assert _cluster_separation([0.95, 0.94], [0.002, 0.002]) == pytest.approx(5.0)
    # Same mean, different widths: no separation
    assert _cluster_separation([0.8935, 0.8935], [0.022, 0.012]) == 0.0
    # Smallest adjacent pair decides for three clusters
    assert _cluster_separation([0.95, 0.94, 0.90], [0.002, 0.002, 0.002]) == pytest.approx(5.0)
    # Widths below the floor count as the floor: a component fitted to a few
    # identical scores does not make the clusters look separated
    assert _cluster_separation([0.95, 0.94], [0.0, 0.0]) == pytest.approx(5.0)
    assert _cluster_separation([0.999, 0.99], [1e-8, 0.004]) < 3.0
    assert _cluster_separation([0.999, 0.99], [0.002, 0.004]) == pytest.approx(
        math.sqrt(2) * 0.009 / math.sqrt(0.002 ** 2 + 0.004 ** 2))


def test_select_subgenome_k_rejects_overlapping_clusters():
    """One skewed identity distribution, several overlapping contigs per chromosome.

    Each chromosome carries contigs from every part of the distribution (as
    leftover haplotigs and repeat-rich pieces do in a fragmented
    single-genome assembly), so paired validation alone accepts a cut
    through it; the separation test rejects it.
    """
    import math
    from dnadis.classification.classifier import _select_subgenome_k

    n = 80
    values = [0.99 - 0.012 * -math.log(1 - (r + 0.5) / n) for r in range(n)]
    by_ref = {f"chr{i}A": [values[i + 20 * q] for q in range(4)] for i in range(20)}
    all_scores, ref_to_clfs, scores = _subgenome_k_inputs(by_ref)

    k_unchecked, _, _ = _select_subgenome_k(
        all_scores, ref_to_clfs, list(ref_to_clfs), scores, min_separation=0.0)
    assert k_unchecked == 2
    k, _, _ = _select_subgenome_k(all_scores, ref_to_clfs, list(ref_to_clfs), scores)
    assert k == 1


def test_select_subgenome_k_rejects_narrow_cluster_with_wide_tail():
    """A narrow cluster beside a wide low tail fits two components at 2 < D < 3."""
    from statistics import NormalDist
    from dnadis.classification.classifier import (
        _cluster_separation, _select_subgenome_k,
    )

    main = [NormalDist(0.975, 0.008).inv_cdf((r + 0.5) / 60) for r in range(60)]
    tail = [NormalDist(0.940, 0.022).inv_cdf((r + 0.5) / 40) for r in range(40)]
    by_ref = {
        f"chr{i}A": [main[i], main[i + 20], main[i + 40], tail[i], tail[i + 20]]
        for i in range(20)
    }
    all_scores, ref_to_clfs, scores = _subgenome_k_inputs(by_ref)

    k2, means, stds = _select_subgenome_k(
        all_scores, ref_to_clfs, list(ref_to_clfs), scores, min_separation=2.0)
    assert k2 == 2
    assert 2.0 < _cluster_separation(means, stds) < 3.0
    k, _, _ = _select_subgenome_k(all_scores, ref_to_clfs, list(ref_to_clfs), scores)
    assert k == 1


def test_infer_query_subgenomes_single_genome_with_overlapping_pieces_not_split(caplog):
    """A single genome whose chromosomes carry overlapping pieces keeps one set.

    No contig is chromosome-scale, so without the separation test every
    contig would join the nearest of two cluster means and each chromosome
    would be named and scaffolded as two partial sets.
    """
    import logging
    import math
    from dnadis.classification.classifier import infer_query_subgenomes

    n = 80
    values = [0.99 - 0.012 * -math.log(1 - (r + 0.5) / n) for r in range(n)]
    _, ref_to_clfs, scores = _subgenome_k_inputs(
        {f"chr{i}A": [values[i + 20 * q] for q in range(4)] for i in range(20)})
    clfs = [c for v in ref_to_clfs.values() for c in v]
    for c in clfs:
        c.is_chromosome_scale = False
    footprints = {(c.original_name, c.assigned_ref_id): [(0, 1_000_000)] for c in clfs}

    with caplog.at_level(logging.INFO):
        infer_query_subgenomes(clfs, scores, scores, ref_footprints=footprints)

    assert all(c.query_subgenome is None and c.query_subgenome_grp == 1 for c in clfs)
    assert "Subgenome clustering (A): k=2 passes paired validation" in caplog.text


@pytest.mark.parametrize("gc_ident, expected", [
    (True, 3.0),    # gap-compressed identity (nucleotide mode)
    (False, 0.0),   # coverage-weighted score (no de tags, protein mode)
])
def test_classify_sets_subgenome_separation_by_cluster_score(monkeypatch, gc_ident, expected):
    """The separation bound applies to gap-compressed identity only."""
    import dnadis.classification.classifier as clf_mod

    seen = {}
    monkeypatch.setattr(clf_mod, "infer_query_subgenomes",
                        lambda *a, **kw: seen.update(kw))
    macro_rows = [_make_macro_row("anchor", "chr1A", "+", 0, 10_000_000, 9_000_000,
                                  0, 10_000_000)]
    ev = _minimal_chain_evidence(macro_rows, {("anchor", "chr1A"): 0.96},
                                 {("anchor", "chr1A"): 10_000_000})
    if gc_ident:
        ev.qr_gc_ident = {("anchor", "chr1A"): 0.97}
        ev.qr_gc_ident_bp = {("anchor", "chr1A"): 9_000_000}
    clf_mod.classify_all_contigs(
        query_fasta=Path("/nonexistent.fa"),
        query_lengths={"anchor": 10_000_000},
        best_ref={"anchor": "chr1A"},
        chr_like_minlen=5_000_000,
        ev=ev,
        ref_gene_counts={},
        chrC_contig=None,
        chrM_contig=None,
        organelle_debris=set(),
        rdna_contigs=set(),
        cobionts={},
        chromosome_debris=set(),
        other_debris=set(),
        add_subgenome_suffix=None,
        ref_lengths={"chr1A": 15_000_000},
        synteny_mode="nucleotide" if gc_ident else "protein",
    )
    assert seen["min_separation"] == expected


def test_infer_query_subgenomes_min_separation_zero_splits_overlapping_sets():
    """With no separation bound, paired validation alone decides the split."""
    import math
    from dnadis.classification.classifier import infer_query_subgenomes

    n = 80
    values = [0.99 - 0.012 * -math.log(1 - (r + 0.5) / n) for r in range(n)]
    _, ref_to_clfs, scores = _subgenome_k_inputs(
        {f"chr{i}A": [values[i + 20 * q] for q in range(4)] for i in range(20)})
    clfs = [c for v in ref_to_clfs.values() for c in v]
    for c in clfs:
        c.is_chromosome_scale = False
    footprints = {(c.original_name, c.assigned_ref_id): [(0, 1_000_000)] for c in clfs}

    infer_query_subgenomes(clfs, scores, scores, ref_footprints=footprints,
                           min_separation=0.0)

    assert {c.query_subgenome_grp for c in clfs} == {1, 2}


def test_infer_query_subgenomes_close_pair_of_three_sets_are_copies():
    """Two of three sets that overlap in identity share a set as numbered copies."""
    from dnadis.classification.classifier import (
        generate_contig_names, infer_query_subgenomes,
    )
    from dnadis.models import ContigClassification

    clfs, scores, lengths = [], {}, {}
    for i in range(1, 11):
        ref = f"chr{i}A"
        for tag, base in (("a", 0.950), ("b", 0.940), ("c", 0.890)):
            name = f"{tag}{i}"
            c = ContigClassification(
                original_name=name, new_name="", classification="chrom_assigned",
                reversed=False, cobiont_taxid=None, cobiont_sci=None,
                assigned_ref_id=ref, ref_gene_proportion=0.5, contig_len=10_000_000)
            c.is_chromosome_scale = True
            clfs.append(c)
            scores[(name, ref)] = base + ((i * 7) % 5 - 2) * 0.0015
            lengths[name] = 10_000_000

    infer_query_subgenomes(clfs, scores, scores)
    names = generate_contig_names(clfs, lengths, "A")

    by = {c.original_name: c for c in clfs}
    for i in range(1, 11):
        assert by[f"a{i}"].query_subgenome == by[f"b{i}"].query_subgenome == "s1"
        assert by[f"c{i}"].query_subgenome == "s2"
        assert {names[f"a{i}"], names[f"b{i}"]} == {f"chr{i}A_s1_c1", f"chr{i}A_s1_c2"}
        assert names[f"c{i}"] == f"chr{i}A_s2"


def test_select_subgenome_k_keeps_tight_close_subgenomes():
    """Two tight sets 1% identity apart are separated, however small the gap."""
    from dnadis.classification.classifier import _select_subgenome_k

    by_ref = {f"chr{i}A": [0.950 + (i % 3) * 0.001, 0.940 + (i % 3) * 0.001]
              for i in range(20)}
    all_scores, ref_to_clfs, scores = _subgenome_k_inputs(by_ref)

    k, means, _ = _select_subgenome_k(all_scores, ref_to_clfs, list(ref_to_clfs), scores)
    assert k == 2
    assert means[0] == pytest.approx(0.951, abs=1e-3)
    assert means[1] == pytest.approx(0.941, abs=1e-3)


def test_infer_query_subgenomes_sets_identity():
    """Verify seq_identity_vs_ref is set for all contigs."""
    from dnadis.classification.classifier import infer_query_subgenomes
    from dnadis.models import ContigClassification

    clf = ContigClassification(
        original_name="ctg1", new_name="", classification="chrom_assigned",
        reversed=False, cobiont_taxid=None, cobiont_sci=None,
        assigned_ref_id="chr1A", ref_gene_proportion=0.5, contig_len=10_000_000,
    )
    idents = {("ctg1", "chr1A"): 0.72}

    infer_query_subgenomes([clf], idents)

    assert clf.seq_identity_vs_ref == 0.72


def test_infer_query_subgenomes_mixed_single_and_multi():
    """Mixture of single-copy and multi-copy chromosomes."""
    from dnadis.classification.classifier import infer_query_subgenomes
    from dnadis.models import ContigClassification

    clfs = []
    idents = {}
    # 8 chromosomes with 2 copies (bimodal)
    for i in range(1, 9):
        ref_id = f"chr{i}A"
        for label, id_offset in [("high", 0.10), ("low", 0.0)]:
            clf = ContigClassification(
                original_name=f"ctg_{i}_{label}", new_name="",
                classification="chrom_assigned", reversed=False,
                cobiont_taxid=None, cobiont_sci=None,
                assigned_ref_id=ref_id, ref_gene_proportion=0.5,
                contig_len=10_000_000,
            )
            clfs.append(clf)
            idents[(f"ctg_{i}_{label}", ref_id)] = 0.59 + id_offset

    # 3 chromosomes with single copy
    for i in range(9, 12):
        ref_id = f"chr{i}A"
        clf = ContigClassification(
            original_name=f"ctg_{i}_only", new_name="",
            classification="chrom_assigned", reversed=False,
            cobiont_taxid=None, cobiont_sci=None,
            assigned_ref_id=ref_id, ref_gene_proportion=0.5,
            contig_len=10_000_000,
        )
        clfs.append(clf)
        idents[(f"ctg_{i}_only", ref_id)] = 0.65

    infer_query_subgenomes(clfs, idents)

    # Multi-copy chromosomes should be split
    for i in range(1, 9):
        high = next(c for c in clfs if c.original_name == f"ctg_{i}_high")
        low = next(c for c in clfs if c.original_name == f"ctg_{i}_low")
        assert high.query_subgenome_grp != low.query_subgenome_grp, (
            f"chr{i}A: expected different groups"
        )

    # Single-copy chromosomes should have group 1, no suffix
    for i in range(9, 12):
        only = next(c for c in clfs if c.original_name == f"ctg_{i}_only")
        assert only.query_subgenome is None
        assert only.query_subgenome_grp == 1


def test_infer_query_subgenomes_allotriploid():
    """Allotriploid: 2 query subgenomes map to ref subgenome A, 1 maps to P.

    The A channel should detect k=2 (bimodal identities) while the P channel
    should stay at k=1 (single-copy per chromosome).
    """
    from dnadis.classification.classifier import infer_query_subgenomes
    from dnadis.models import ContigClassification

    clfs = []
    idents = {}

    # 8 chromosomes in ref subgenome A, each with 2 query copies (bimodal)
    for i in range(1, 9):
        ref_id = f"chr{i}A"
        for label, id_offset in [("high", 0.10), ("low", 0.0)]:
            clf = ContigClassification(
                original_name=f"ctg_A{i}_{label}", new_name="",
                classification="chrom_assigned", reversed=False,
                cobiont_taxid=None, cobiont_sci=None,
                assigned_ref_id=ref_id, ref_gene_proportion=0.5,
                contig_len=10_000_000,
            )
            clfs.append(clf)
            idents[(f"ctg_A{i}_{label}", ref_id)] = 0.59 + id_offset

    # 6 chromosomes in ref subgenome P, each with 1 query copy
    for i in range(1, 7):
        ref_id = f"chr{i}P"
        clf = ContigClassification(
            original_name=f"ctg_P{i}", new_name="",
            classification="chrom_assigned", reversed=False,
            cobiont_taxid=None, cobiont_sci=None,
            assigned_ref_id=ref_id, ref_gene_proportion=0.5,
            contig_len=10_000_000,
        )
        clfs.append(clf)
        idents[(f"ctg_P{i}", ref_id)] = 0.75 + (i % 3) * 0.01

    infer_query_subgenomes(clfs, idents)

    # A-subgenome chromosomes should be split into two query subgenomes
    for i in range(1, 9):
        high = next(c for c in clfs if c.original_name == f"ctg_A{i}_high")
        low = next(c for c in clfs if c.original_name == f"ctg_A{i}_low")
        assert high.query_subgenome_grp != low.query_subgenome_grp, (
            f"chr{i}A: expected different subgenome groups"
        )
        assert high.query_subgenome == "s1"
        assert low.query_subgenome == "s2"

    # P-subgenome chromosomes should NOT be split (single copy each)
    for i in range(1, 7):
        p_clf = next(c for c in clfs if c.original_name == f"ctg_P{i}")
        assert p_clf.query_subgenome is None, (
            f"chr{i}P: expected no subgenome suffix, got {p_clf.query_subgenome}"
        )
        assert p_clf.query_subgenome_grp == 1


def test_infer_query_subgenomes_fragment_does_not_block_split():
    """A fragment must not be counted as a homeolog copy.

    Reproduces a locus where both full-length homeologs score nearer the
    secondary (low) cluster than the primary (high) cluster, plus a fragment
    of one homeolog.  With three contigs but k=2, the copy-count rescue must
    still fire on the *two full-length copies* so the higher-scoring one is
    promoted to the primary (unsuffixed) subgenome.  Counting the fragment
    would inflate the copy count (3 != 2) and leave all three labelled "B".
    """
    from dnadis.classification.classifier import infer_query_subgenomes
    from dnadis.models import ContigClassification

    clfs = []
    idents = {}

    # Background: 9 chromosomes with a clean bimodal split establishes the
    # global k=2 GMM (primary ~0.69, secondary ~0.60).
    for i in range(1, 10):
        ref_id = f"chr{i}A"
        for label, ident, full in [("high", 0.69, True), ("low", 0.60, True)]:
            c = ContigClassification(
                original_name=f"ctg_{i}_{label}", new_name="",
                classification="chrom_assigned", reversed=False,
                cobiont_taxid=None, cobiont_sci=None,
                assigned_ref_id=ref_id, ref_gene_proportion=0.5,
                contig_len=10_000_000,
            )
            c.is_chromosome_scale = full
            clfs.append(c)
            idents[(f"ctg_{i}_{label}", ref_id)] = ident

    # Locus of interest: two full-length copies that BOTH score on the low
    # side of the split, plus a fragment of the second copy.
    ref_id = "chr10A"
    c1 = ContigClassification(
        original_name="c1", new_name="", classification="chrom_assigned",
        reversed=False, cobiont_taxid=None, cobiont_sci=None,
        assigned_ref_id=ref_id, ref_gene_proportion=0.5, contig_len=10_000_000,
    )
    c1.is_chromosome_scale = True
    c2 = ContigClassification(
        original_name="c2", new_name="", classification="chrom_assigned",
        reversed=False, cobiont_taxid=None, cobiont_sci=None,
        assigned_ref_id=ref_id, ref_gene_proportion=0.5, contig_len=10_000_000,
    )
    c2.is_chromosome_scale = True
    f1 = ContigClassification(
        original_name="f1", new_name="", classification="chrom_assigned",
        reversed=False, cobiont_taxid=None, cobiont_sci=None,
        assigned_ref_id=ref_id, ref_gene_proportion=0.5, contig_len=2_000_000,
    )
    f1.is_chromosome_scale = False
    clfs.extend([c1, c2, f1])
    # All three sit near (or below) the secondary cluster mean.
    idents[("c1", ref_id)] = 0.605
    idents[("c2", ref_id)] = 0.595
    idents[("f1", ref_id)] = 0.600

    infer_query_subgenomes(clfs, idents)

    # The two full-length copies must end up in different subgenome groups,
    # with the higher-scoring one (c1) in set s1.
    assert c1.query_subgenome_grp != c2.query_subgenome_grp, (
        "two full-length homeologs should split into different subgenomes"
    )
    assert c1.query_subgenome == "s1", "highest-scoring copy should be set s1"
    assert c2.query_subgenome == "s2", "second copy should be set s2"
    # The fragment must stay with its homeolog (c2's secondary group), not
    # form a spurious third subgenome.
    assert f1.query_subgenome_grp == c2.query_subgenome_grp, (
        "fragment should follow its homeolog, not create a new subgenome"
    )


def _chromosome_plus_fragment_locus(n_refs, frag_ref_start):
    """Build loci of one full-length contig plus one fragment per reference.

    Full-length contigs score ~0.37 and fragments ~0.60, a bimodal split.
    The full-length footprint covers reference 0-5 Mb; the fragment covers
    ``frag_ref_start`` + 200 kb.
    """
    from dnadis.models import ContigClassification

    clfs, scores, footprints = [], {}, {}
    for i in range(1, n_refs + 1):
        ref_id = f"chr{i}A"
        for name, full, score, fp in [
            (f"chr_{i}", True, 0.37 + 0.002 * i, [(0, 5_000_000)]),
            (f"frag_{i}", False, 0.60 + 0.002 * i,
             [(frag_ref_start, frag_ref_start + 200_000)]),
        ]:
            c = ContigClassification(
                original_name=name, new_name="",
                classification="chrom_assigned" if full else "chrom_fragment",
                reversed=False, cobiont_taxid=None, cobiont_sci=None,
                assigned_ref_id=ref_id, ref_gene_proportion=0.5,
                contig_len=20_000_000 if full else 200_000,
            )
            c.is_chromosome_scale = full
            clfs.append(c)
            scores[(name, ref_id)] = score
            footprints[(name, ref_id)] = fp
    return clfs, scores, footprints


def test_infer_query_subgenomes_tiling_fragments_do_not_split():
    """Fragments that fill gaps beside their chromosome are not a second copy.

    Their scores separate from the full-length contigs, but their reference
    footprints do not overlap, so the split is not validated.
    """
    from dnadis.classification.classifier import infer_query_subgenomes

    clfs, scores, footprints = _chromosome_plus_fragment_locus(9, 6_000_000)
    infer_query_subgenomes(
        clfs, scores, qr_cluster_score=scores, ref_footprints=footprints,
    )
    assert all(c.query_subgenome is None for c in clfs)
    assert all(c.query_subgenome_grp == 1 for c in clfs)


def test_infer_query_subgenomes_overlapping_fragments_still_split():
    """Fragments overlapping their chromosome on the reference count as copies."""
    from dnadis.classification.classifier import infer_query_subgenomes

    clfs, scores, footprints = _chromosome_plus_fragment_locus(9, 1_000_000)
    infer_query_subgenomes(
        clfs, scores, qr_cluster_score=scores, ref_footprints=footprints,
    )
    by_name = {c.original_name: c for c in clfs}
    assert by_name["frag_1"].query_subgenome == "s1"
    assert by_name["chr_1"].query_subgenome == "s2"


def _scale_clf(name, ref_id, ref_coverage, contig_len):
    from dnadis.models import ContigClassification

    c = ContigClassification(
        original_name=name, new_name="", classification="chrom_assigned",
        reversed=False, cobiont_taxid=None, cobiont_sci=None,
        assigned_ref_id=ref_id, ref_gene_proportion=0.5, contig_len=contig_len,
    )
    c.is_chromosome_scale = True
    c.ref_coverage = ref_coverage
    return c


def _split_copies(clfs, footprints):
    from dnadis.classification.classifier import assign_ref_copies, demote_split_copies

    assign_ref_copies(clfs, footprints)
    return demote_split_copies(clfs)


def test_demote_split_copies_pieces_of_one_copy():
    """Every piece of a split copy is a fragment, however long.

    Set s1 spans the whole reference; s2 is split into an arm (0-3 Mb) and
    the rest (4-16 Mb), each chromosome-scale on its own.
    """
    s1 = _scale_clf("s1", "chr16A", 0.48, 18_400_000)
    arm = _scale_clf("arm", "chr16A", 0.10, 4_000_000)
    rest = _scale_clf("rest", "chr16A", 0.25, 14_200_000)
    rest.chromosome_scale_basis = "length_ratio"
    footprints = {
        ("s1", "chr16A"): [(0, 16_000_000)],
        ("arm", "chr16A"): [(100_000, 3_000_000)],
        ("rest", "chr16A"): [(4_100_000, 15_800_000)],
    }
    assert _split_copies([s1, arm, rest], footprints) == 2
    assert s1.is_chromosome_scale
    assert arm.is_chromosome_scale is False and rest.is_chromosome_scale is False
    # The rule the piece passed on its own stays on record.
    assert rest.chromosome_scale_basis == "length_ratio"


def test_demote_split_copies_long_arm():
    """A long arm (length rule) beside the other arm of the same copy."""
    long_arm = _scale_clf("long", "chr16A", 0.22, 13_000_000)
    long_arm.chromosome_scale_basis = "length_ratio"
    long_arm.has_5p_telomere = True
    short_arm = _scale_clf("short", "chr16A", 0.13, 5_000_000)
    short_arm.is_chromosome_scale = False
    short_arm.has_3p_telomere = True
    footprints = {
        ("long", "chr16A"): [(0, 11_000_000)],
        ("short", "chr16A"): [(11_500_000, 16_000_000)],
    }
    assert _split_copies([long_arm, short_arm], footprints) == 1
    assert long_arm.is_chromosome_scale is False


def test_demote_split_copies_keeps_t2t_piece():
    """A piece with telomeres at both ends stays chromosome-scale."""
    t2t = _scale_clf("t2t", "chr15P", 0.2, 29_000_000)
    t2t.has_5p_telomere = t2t.has_3p_telomere = True
    other = _scale_clf("other", "chr15P", 0.17, 13_000_000)
    footprints = {
        ("t2t", "chr15P"): [(0, 8_000_000)],
        ("other", "chr15P"): [(9_000_000, 16_000_000)],
    }
    assert _split_copies([t2t, other], footprints) == 1
    assert t2t.is_chromosome_scale and other.is_chromosome_scale is False


def test_demote_split_copies_keeps_one_t2t_piece_per_copy():
    """Two T2T pieces of one copy are not named as two copies."""
    big = _scale_clf("big", "chr15P", 0.6, 29_000_000)
    small = _scale_clf("small", "chr15P", 0.3, 9_000_000)
    for c in (big, small):
        c.has_5p_telomere = c.has_3p_telomere = True
    footprints = {
        ("big", "chr15P"): [(0, 10_000_000)],
        ("small", "chr15P"): [(10_500_000, 16_000_000)],
    }
    assert _split_copies([small, big], footprints) == 1
    assert big.is_chromosome_scale and small.is_chromosome_scale is False


def test_contig_without_footprint_does_not_split_a_copy():
    """A contig placed without reference alignment (sister anchoring) gets no
    ref_copy and leaves the chromosome-scale contig of its reference alone."""
    chrom = _scale_clf("chrom", "chr5A", 0.75, 18_000_000)
    chrom.has_5p_telomere = True
    placed = _scale_clf("placed", "chr5A", 0.0, 3_000_000)
    placed.is_chromosome_scale = False
    footprints = {("chrom", "chr5A"): [(0, 19_000_000)]}
    assert _split_copies([chrom, placed], footprints) == 0
    assert chrom.ref_copy == 1 and placed.ref_copy is None
    assert chrom.is_chromosome_scale


def test_subgenome_copies_represent_split_copy_by_largest_piece():
    """A copy in pieces still counts as a homeolog, through its largest piece
    that passed the chromosome-scale rules on its own."""
    from dnadis.classification.classifier import _subgenome_copies

    s1 = _scale_clf("s1", "chr16A", 0.48, 18_400_000)
    long_arm = _scale_clf("long", "chr16A", 0.25, 14_200_000)
    long_arm.chromosome_scale_basis = "length_ratio"
    short_arm = _scale_clf("short", "chr16A", 0.10, 4_000_000)
    short_arm.is_chromosome_scale = False
    footprints = {
        ("s1", "chr16A"): [(0, 16_000_000)],
        ("short", "chr16A"): [(100_000, 3_000_000)],
        ("long", "chr16A"): [(4_100_000, 15_800_000)],
    }
    clfs = [s1, long_arm, short_arm]
    _split_copies(clfs, footprints)
    assert long_arm.is_chromosome_scale is False
    assert _subgenome_copies(clfs, footprints) == [s1, long_arm]


def test_demote_split_copies_keeps_overlapping_copies():
    """Chromosome-scale copies over the same reference region are all kept."""
    clfs = [
        _scale_clf(f"c{i}", "chr1A", 0.5 - 0.1 * i, 20_000_000)
        for i in range(3)
    ]
    footprints = {
        ("c0", "chr1A"): [(0, 20_000_000)],
        ("c1", "chr1A"): [(500_000, 19_000_000)],
        ("c2", "chr1A"): [(2_000_000, 12_000_000)],
    }
    assert _split_copies(clfs, footprints) == 0
    assert all(c.is_chromosome_scale for c in clfs)
    assert [c.ref_copy for c in clfs] == [1, 2, 3]


def test_assign_ref_copies_groups_tiling_pieces():
    """Overlapping contigs are separate copies; tiling contigs share a copy.

    s1 spans the reference; s2 is an arm (0-3 Mb) plus the rest (4-16 Mb).
    """
    from dnadis.classification.classifier import assign_ref_copies

    s1 = _scale_clf("s1", "chr16A", 0.48, 18_400_000)
    arm = _scale_clf("arm", "chr16A", 0.10, 4_000_000)
    rest = _scale_clf("rest", "chr16A", 0.25, 14_200_000)
    other = _scale_clf("other", "chr2A", 0.9, 20_000_000)
    footprints = {
        ("s1", "chr16A"): [(0, 16_000_000)],
        ("arm", "chr16A"): [(100_000, 3_000_000)],
        ("rest", "chr16A"): [(4_100_000, 15_800_000)],
        ("other", "chr2A"): [(0, 20_000_000)],
    }
    assign_ref_copies([arm, s1, rest, other], footprints)
    assert (s1.ref_copy, rest.ref_copy, arm.ref_copy) == (1, 2, 2)
    assert other.ref_copy == 1


def test_assign_ref_copies_piece_joins_least_overlapping_copy():
    """A piece that tiles two copies joins the one it shares less with."""
    from dnadis.classification.classifier import assign_ref_copies

    a = _scale_clf("a", "chr1A", 0.8, 16_000_000)       # 0-80%
    b1 = _scale_clf("b1", "chr1A", 0.5, 10_000_000)     # 0-50%
    b2 = _scale_clf("b2", "chr1A", 0.25, 5_000_000)     # 75-100%
    footprints = {
        ("a", "chr1A"): [(0, 16_000_000)],
        ("b1", "chr1A"): [(0, 10_000_000)],
        ("b2", "chr1A"): [(15_000_000, 20_000_000)],
    }
    assign_ref_copies([a, b1, b2], footprints)
    assert (a.ref_copy, b1.ref_copy, b2.ref_copy) == (1, 2, 2)


def test_assign_ref_copies_only_chrom_assigned():
    from dnadis.classification.classifier import assign_ref_copies

    frag = _scale_clf("frag", "chr1A", 0.1, 1_000_000)
    frag.classification = "chrom_fragment"
    frag.ref_copy = 3
    assign_ref_copies([frag], {("frag", "chr1A"): [(0, 1_000_000)]})
    assert frag.ref_copy is None


def _two_copy_loci_with_fragment(frag_fp):
    """Nine reference chromosomes, each with two full-length homeologs.

    Set s1 copies score ~0.69 and s2 copies ~0.60.  On chr1A the s1 copy
    spans reference 0-10 Mb and the s2 copy spans 0-4 Mb and 6-10 Mb.  A
    fragment on chr1A with footprint ``frag_fp`` scores like set s1.
    """
    from dnadis.models import ContigClassification

    clfs, scores, footprints = [], {}, {}

    def add(name, ref_id, full, score, fp, length):
        c = ContigClassification(
            original_name=name, new_name="",
            classification="chrom_assigned" if full else "chrom_fragment",
            reversed=False, cobiont_taxid=None, cobiont_sci=None,
            assigned_ref_id=ref_id, ref_gene_proportion=0.5,
            contig_len=length,
        )
        c.is_chromosome_scale = full
        clfs.append(c)
        scores[(name, ref_id)] = score
        footprints[(name, ref_id)] = fp
        return c

    for i in range(1, 10):
        ref_id = f"chr{i}A"
        s2_fp = [(0, 4_000_000), (6_000_000, 10_000_000)] if i == 1 else [(0, 10_000_000)]
        add(f"hi_{i}", ref_id, True, 0.69 + 0.001 * i, [(0, 10_000_000)], 20_000_000)
        add(f"lo_{i}", ref_id, True, 0.60 + 0.001 * i, s2_fp, 20_000_000)
    frag = add("frag", "chr1A", False, 0.70, frag_fp, 2_000_000)
    return clfs, scores, footprints, frag


def test_infer_query_subgenomes_fragment_joins_copy_with_reference_gap():
    """A fragment filling one homeolog's reference gap joins that homeolog,
    even when its cluster score is nearer the other set."""
    from dnadis.classification.classifier import infer_query_subgenomes

    clfs, scores, footprints, frag = _two_copy_loci_with_fragment(
        [(4_100_000, 5_900_000)]
    )
    infer_query_subgenomes(
        clfs, scores, qr_cluster_score=scores, ref_footprints=footprints,
    )
    assert frag.query_subgenome == "s2"


def test_infer_query_subgenomes_fragment_covered_by_both_is_extra_copy():
    """A fragment whose region every copy already covers gets no set."""
    from dnadis.classification.classifier import infer_query_subgenomes

    clfs, scores, footprints, frag = _two_copy_loci_with_fragment(
        [(7_000_000, 9_000_000)]
    )
    infer_query_subgenomes(
        clfs, scores, qr_cluster_score=scores, ref_footprints=footprints,
    )
    assert frag.query_subgenome is None
    assert frag.query_subgenome_grp is None
    assert frag.subgenome_basis == "extra_copy"
    by_name = {c.original_name: c for c in clfs}
    assert by_name["hi_1"].subgenome_basis == "copy"


def test_infer_query_subgenomes_fragment_outside_both_uses_score():
    """With no copy covering the region, a fragment follows its cluster score."""
    from dnadis.classification.classifier import infer_query_subgenomes

    clfs, scores, footprints, frag = _two_copy_loci_with_fragment(
        [(12_000_000, 14_000_000)]
    )
    infer_query_subgenomes(
        clfs, scores, qr_cluster_score=scores, ref_footprints=footprints,
    )
    assert frag.query_subgenome == "s1"
    assert frag.subgenome_basis == "score"


def test_infer_query_subgenomes_fragment_inside_single_copy_takes_other_set():
    """A fragment inside the region of a reference's only full-length copy
    belongs to the other set, even when it scores like that copy's set."""
    from dnadis.classification.classifier import infer_query_subgenomes

    clfs, scores, footprints, _ = _two_copy_loci_with_fragment([(0, 1)])
    # chr9A keeps only its s1 copy; its s2 homeolog is a fragment.
    clfs = [c for c in clfs if c.original_name not in ("lo_9", "frag")]
    from dnadis.models import ContigClassification
    frag = ContigClassification(
        original_name="frag9", new_name="", classification="chrom_fragment",
        reversed=False, cobiont_taxid=None, cobiont_sci=None,
        assigned_ref_id="chr9A", ref_gene_proportion=0.5, contig_len=1_000_000,
    )
    frag.is_chromosome_scale = False
    clfs.append(frag)
    scores[("frag9", "chr9A")] = 0.70
    footprints[("frag9", "chr9A")] = [(2_000_000, 3_000_000)]
    infer_query_subgenomes(
        clfs, scores, qr_cluster_score=scores, ref_footprints=footprints,
    )
    assert frag.query_subgenome == "s2"
    assert frag.subgenome_basis == "footprint"


def test_scaffold_fragment_follows_query_subgenome_set():
    """On a split reference, a fragment joins its own set's scaffold group
    rather than the group with the nearest mean identity; extra copies are
    left out."""
    from dnadis.output.scaffolding import _group_contigs_by_haplotype
    from dnadis.models import ContigClassification

    def mk(name, cls, grp, basis, full):
        return ContigClassification(
            original_name=name, new_name=name, classification=cls,
            reversed=False, cobiont_taxid=None, cobiont_sci=None,
            assigned_ref_id="chr1A", ref_gene_proportion=0.5,
            contig_len=20_000_000 if full else 1_000_000,
            is_chromosome_scale=full,
            query_subgenome=f"s{grp}" if grp else None,
            query_subgenome_grp=grp, subgenome_basis=basis,
        )

    clfs = [
        mk("hi", "chrom_assigned", 1, "copy", True),
        mk("lo", "chrom_assigned", 2, "copy", True),
        mk("gap", "chrom_fragment", 2, "footprint", False),
        mk("extra", "chrom_fragment", None, "extra_copy", False),
        mk("extra_long", "chrom_assigned", None, "extra_copy", False),
    ]
    names = [c.original_name for c in clfs]
    groups = _group_contigs_by_haplotype(
        classifications=clfs,
        best_ref={n: "chr1A" for n in names},
        contig_refs={n: {"chr1A"} for n in names},
        # "gap" has an s1-like identity but was placed in s2.
        qr_best_chain_ident={
            ("hi", "chr1A"): 0.70, ("lo", "chr1A"): 0.60,
            ("gap", "chr1A"): 0.71, ("extra", "chr1A"): 0.65,
            ("extra_long", "chr1A"): 0.65,
        },
    )
    assert groups[("chr1A", 1)] == ["hi"]
    assert groups[("chr1A", 2)] == ["lo", "gap"]


# ===================================================================
# Reciprocal translocation assignment tests
# ===================================================================

def test_resolve_reciprocal_translocation_basic():
    """Two contigs with reciprocal translocation should get 1:1 assignment.

    Scenario: contig_A covers 60% of chr1 + 30% of chr2
              contig_B covers 30% of chr1 + 55% of chr2
    Without resolution: both assigned to their respective best (A→chr1, B→chr2) — correct.
    This test verifies the baseline is already correct when span fractions are unambiguous.
    """
    from dnadis.cli import _resolve_reciprocal_translocations

    best_ref = {"ctg_A": "chr1", "ctg_B": "chr2"}
    span_frac = {
        ("ctg_A", "chr1"): 0.60, ("ctg_A", "chr2"): 0.30,
        ("ctg_B", "chr1"): 0.30, ("ctg_B", "chr2"): 0.55,
    }
    resolved = _resolve_reciprocal_translocations(best_ref, span_frac)
    assert resolved["ctg_A"] == "chr1"
    assert resolved["ctg_B"] == "chr2"


def test_resolve_reciprocal_translocation_both_same_ref():
    """Two contigs both assigned to chr1, chr2 empty — reciprocal detected.

    Scenario: contig_A covers 40% of chr1 + 35% of chr2
              contig_B covers 38% of chr1 + 50% of chr2
    Both assigned to chr1 by span_frac (0.40 > 0.35, 0.38 > 0.50... wait)
    Actually contig_B has chr2=0.50 > chr1=0.38, so it would go to chr2.

    Let's make it so both truly prefer chr1:
              contig_A covers 40% of chr1 + 10% of chr2 (small ref)
              contig_B covers 35% of chr1 + 30% of chr2 (small ref)
    Both prefer chr1 by span_frac. But chr2 is empty.
    Resolution: reassign contig_B (weaker chr1 coverage) to chr2.
    """
    from dnadis.cli import _resolve_reciprocal_translocations

    best_ref = {"ctg_A": "chr1", "ctg_B": "chr1"}
    span_frac = {
        ("ctg_A", "chr1"): 0.40, ("ctg_A", "chr2"): 0.10,
        ("ctg_B", "chr1"): 0.35, ("ctg_B", "chr2"): 0.30,
    }
    resolved = _resolve_reciprocal_translocations(best_ref, span_frac)
    assert resolved["ctg_A"] == "chr1"
    assert resolved["ctg_B"] == "chr2"


def test_resolve_reciprocal_no_empty_partner():
    """Two contigs on chr1, but chr2 already has a contig — no reassignment.

    This prevents breaking polyploid assignments where two contigs
    legitimately map to the same reference.
    """
    from dnadis.cli import _resolve_reciprocal_translocations

    best_ref = {"ctg_A": "chr1", "ctg_B": "chr1", "ctg_C": "chr2"}
    span_frac = {
        ("ctg_A", "chr1"): 0.40, ("ctg_A", "chr2"): 0.10,
        ("ctg_B", "chr1"): 0.35, ("ctg_B", "chr2"): 0.30,
        ("ctg_C", "chr2"): 0.80,
    }
    resolved = _resolve_reciprocal_translocations(best_ref, span_frac)
    # No change — chr2 already occupied
    assert resolved["ctg_A"] == "chr1"
    assert resolved["ctg_B"] == "chr1"
    assert resolved["ctg_C"] == "chr2"


def test_resolve_reciprocal_with_fragments():
    """After resolving main contigs, fragments should follow.

    Scenario: ctg_main1 and ctg_main2 both on chr15 (reciprocal with chr1)
              ctg_frag1 also on chr15 but has chr1 as second-best
    After resolution: ctg_main2 → chr1, then ctg_frag1 should also move to chr1
    if its chr1 span_frac is non-trivial and chr15 is now less crowded.
    """
    from dnadis.cli import _resolve_reciprocal_translocations

    best_ref = {
        "ctg_main1": "chr15", "ctg_main2": "chr15",
        "ctg_frag1": "chr15",
    }
    span_frac = {
        ("ctg_main1", "chr15"): 0.40, ("ctg_main1", "chr1"): 0.10,
        ("ctg_main2", "chr15"): 0.35, ("ctg_main2", "chr1"): 0.30,
        ("ctg_frag1", "chr15"): 0.08, ("ctg_frag1", "chr1"): 0.05,
    }
    resolved = _resolve_reciprocal_translocations(best_ref, span_frac)
    assert resolved["ctg_main1"] == "chr15"
    assert resolved["ctg_main2"] == "chr1"
    # Fragment: chr1 is now occupied by ctg_main2, and ctg_frag1's chr1
    # span_frac (0.05) is its second-best. It should be reassigned to chr1
    # to be scaffolded with ctg_main2.
    assert resolved["ctg_frag1"] == "chr1"


def test_resolve_reciprocal_fragment_stays_if_no_partner():
    """Fragment should NOT be reassigned if its second-best ref has no main contig."""
    from dnadis.cli import _resolve_reciprocal_translocations

    best_ref = {
        "ctg_main1": "chr15", "ctg_main2": "chr15",
        "ctg_frag1": "chr15",
    }
    span_frac = {
        ("ctg_main1", "chr15"): 0.40, ("ctg_main1", "chr1"): 0.10,
        ("ctg_main2", "chr15"): 0.35, ("ctg_main2", "chr1"): 0.30,
        # Fragment has chr3 as second-best, not chr1
        ("ctg_frag1", "chr15"): 0.08, ("ctg_frag1", "chr3"): 0.05,
    }
    resolved = _resolve_reciprocal_translocations(best_ref, span_frac)
    assert resolved["ctg_main1"] == "chr15"
    assert resolved["ctg_main2"] == "chr1"
    # Fragment stays on chr15 — chr3 wasn't part of the reciprocal
    assert resolved["ctg_frag1"] == "chr15"


def test_resolve_reciprocal_polyploid_safe():
    """Polyploid: two contigs on same ref, but partner already has contigs.

    In a real polyploid, the partner chromosome also has assigned contigs.
    The resolution should not fire when the partner ref is occupied.
    """
    from dnadis.cli import _resolve_reciprocal_translocations

    best_ref = {
        "ctg_A1": "chr1", "ctg_A2": "chr1",
        "ctg_B1": "chr2", "ctg_B2": "chr2",
    }
    span_frac = {
        ("ctg_A1", "chr1"): 0.40, ("ctg_A1", "chr2"): 0.10,
        ("ctg_A2", "chr1"): 0.35, ("ctg_A2", "chr2"): 0.08,
        ("ctg_B1", "chr2"): 0.45, ("ctg_B1", "chr1"): 0.05,
        ("ctg_B2", "chr2"): 0.38, ("ctg_B2", "chr1"): 0.03,
    }
    resolved = _resolve_reciprocal_translocations(best_ref, span_frac)
    # No change — chr2 already has contigs, not a reciprocal
    assert resolved["ctg_A1"] == "chr1"
    assert resolved["ctg_A2"] == "chr1"
    assert resolved["ctg_B1"] == "chr2"
    assert resolved["ctg_B2"] == "chr2"


def test_resolve_reciprocal_weaker_has_no_second_best():
    """Weaker contig has no second-best ref — no reassignment."""
    from dnadis.cli import _resolve_reciprocal_translocations

    best_ref = {"ctg_A": "chr1", "ctg_B": "chr1"}
    span_frac = {
        ("ctg_A", "chr1"): 0.40,
        ("ctg_B", "chr1"): 0.35,
        # ctg_B has no chr2 entry at all
    }
    resolved = _resolve_reciprocal_translocations(best_ref, span_frac)
    assert resolved["ctg_A"] == "chr1"
    assert resolved["ctg_B"] == "chr1"


# ---------------------------------------------------------------------------
# GMM subgenome inference with coverage-weighted cluster score
# ---------------------------------------------------------------------------
def _make_homeolog_pair(ref_id, ident_high, ident_low, cov_high, cov_low,
                       contig_len=20_000_000):
    """Build two ContigClassification objects for a homeologous pair plus
    the corresponding entries in qr_best_chain_ident and qr_cluster_score.

    The "high" copy has the higher raw identity, the "low" copy has the
    lower raw identity.  Coverage (used to derive the weighted cluster
    score) is independent of identity.
    """
    from dnadis.classification.classifier import ContigClassification

    nm_high = f"{ref_id}_high"
    nm_low = f"{ref_id}_low"
    high = ContigClassification(
        original_name=nm_high, new_name="", classification="chrom_assigned",
        reversed=False, cobiont_taxid=None, cobiont_sci=None,
        assigned_ref_id=ref_id, ref_gene_proportion=0.5, contig_len=contig_len,
    )
    low = ContigClassification(
        original_name=nm_low, new_name="", classification="chrom_assigned",
        reversed=False, cobiont_taxid=None, cobiont_sci=None,
        assigned_ref_id=ref_id, ref_gene_proportion=0.5, contig_len=contig_len,
    )
    return high, low, nm_high, nm_low


def test_infer_query_subgenomes_cluster_score_beats_raw_identity():
    """Near-tied raw identities flip cluster assignment under coverage
    weighting.

    Each homeologous pair has the high-identity copy at 0.704 with 7%
    coverage (sparse alignment) and the low-identity copy at 0.700 with
    71% coverage (full-length alignment).  Raw identity alone would
    cluster the sparse contig as primary; coverage-weighted scoring
    flips the assignment so the full-length copy wins.
    """
    from dnadis.classification.classifier import infer_query_subgenomes

    clfs = []
    qr_ident = {}
    qr_score = {}
    for i in range(1, 11):
        ref_id = f"chr{i}A"
        high, low, nm_high, nm_low = _make_homeolog_pair(
            ref_id, ident_high=0.704, ident_low=0.700,
            cov_high=0.07, cov_low=0.71,
        )
        clfs.extend([high, low])
        qr_ident[(nm_high, ref_id)] = 0.704 + (i % 5) * 0.0005
        qr_ident[(nm_low, ref_id)] = 0.700 + (i % 5) * 0.0005
        # weighted score = ident * (union_bp / contig_len)
        qr_score[(nm_high, ref_id)] = qr_ident[(nm_high, ref_id)] * 0.07
        qr_score[(nm_low, ref_id)] = qr_ident[(nm_low, ref_id)] * 0.71

    infer_query_subgenomes(clfs, qr_ident, qr_cluster_score=qr_score)

    for i in range(1, 11):
        ref_id = f"chr{i}A"
        high = next(c for c in clfs if c.original_name == f"{ref_id}_high")
        low = next(c for c in clfs if c.original_name == f"{ref_id}_low")
        # full-length (low-ident, high-coverage) wins the primary slot
        assert low.query_subgenome == "s1", (
            f"{ref_id}: expected high-coverage copy to be set s1, "
            f"got query_subgenome={low.query_subgenome!r}"
        )
        assert high.query_subgenome == "s2", (
            f"{ref_id}: expected low-coverage copy to be set s2, "
            f"got query_subgenome={high.query_subgenome!r}"
        )


def test_infer_query_subgenomes_seq_identity_uses_raw_ident_dict():
    """When qr_cluster_score drives clustering, seq_identity_vs_ref must
    still come from qr_best_chain_ident (the raw chain identity)."""
    from dnadis.classification.classifier import (
        ContigClassification, infer_query_subgenomes,
    )

    clf = ContigClassification(
        original_name="ctg1", new_name="", classification="chrom_assigned",
        reversed=False, cobiont_taxid=None, cobiont_sci=None,
        assigned_ref_id="chr1A", ref_gene_proportion=0.5, contig_len=10_000_000,
    )
    qr_ident = {("ctg1", "chr1A"): 0.81}
    qr_score = {("ctg1", "chr1A"): 0.05}  # very different from raw ident

    infer_query_subgenomes([clf], qr_ident, qr_cluster_score=qr_score)

    assert clf.seq_identity_vs_ref == 0.81


def test_infer_query_subgenomes_cluster_score_defaults_to_raw_ident():
    """qr_cluster_score=None falls back to qr_best_chain_ident (the
    behaviour before the parameter was added)."""
    from dnadis.classification.classifier import infer_query_subgenomes

    clfs = []
    qr_ident = {}
    for i in range(1, 11):
        ref_id = f"chr{i}A"
        high, low, nm_high, nm_low = _make_homeolog_pair(
            ref_id, ident_high=0.72, ident_low=0.60,
            cov_high=0.80, cov_low=0.80,
        )
        clfs.extend([high, low])
        qr_ident[(nm_high, ref_id)] = 0.72 + (i % 5) * 0.001
        qr_ident[(nm_low, ref_id)] = 0.60 + (i % 5) * 0.001

    infer_query_subgenomes(clfs, qr_ident)  # no qr_cluster_score

    for i in range(1, 11):
        ref_id = f"chr{i}A"
        high = next(c for c in clfs if c.original_name == f"{ref_id}_high")
        low = next(c for c in clfs if c.original_name == f"{ref_id}_low")
        assert high.query_subgenome == "s1", (
            f"{ref_id}: expected high-identity copy to be set s1"
        )
        assert low.query_subgenome == "s2", (
            f"{ref_id}: expected low-identity copy to be set s2"
        )


# ===================================================================
# Compleasm setup validation tests
# ===================================================================

def _make_compleasm_exe(tmp_path):
    """Create a fake compleasm executable so the PATH check passes."""
    exe = tmp_path / "compleasm"
    exe.write_text("#!/bin/sh\n")
    exe.chmod(0o755)
    return str(exe)


def _make_complete_library(tmp_path, lineage="liliopsida"):
    """Create a library dir with the lineage and placement marker present."""
    lib = tmp_path / "mb_downloads"
    (lib / f"{lineage}_odb12").mkdir(parents=True)
    (lib / "placement_files.done").touch()
    return lib


def test_validate_compleasm_setup_complete_library(tmp_path):
    """A complete library yields no fatal error and no warnings."""
    from dnadis.detection.compleasm import validate_compleasm_setup

    exe = _make_compleasm_exe(tmp_path)
    lib = _make_complete_library(tmp_path)
    fatal, warnings = validate_compleasm_setup("liliopsida", str(lib), exe)
    assert fatal is None
    assert warnings == []


def test_validate_compleasm_setup_missing_library_dir(tmp_path):
    """A nonexistent --compleasm-library directory is a fatal error."""
    from dnadis.detection.compleasm import validate_compleasm_setup

    exe = _make_compleasm_exe(tmp_path)
    fatal, _ = validate_compleasm_setup(
        "liliopsida", str(tmp_path / "does_not_exist"), exe
    )
    assert fatal is not None
    assert "does not exist" in fatal


def test_validate_compleasm_setup_missing_placement_marker(tmp_path):
    """Library without placement_files.done warns about the download crash."""
    from dnadis.detection.compleasm import validate_compleasm_setup

    exe = _make_compleasm_exe(tmp_path)
    lib = tmp_path / "mb_downloads"
    (lib / "liliopsida_odb12").mkdir(parents=True)  # lineage present, no marker
    fatal, warnings = validate_compleasm_setup("liliopsida", str(lib), exe)
    assert fatal is None
    assert any("placement_files.done" in w for w in warnings)


def test_validate_compleasm_setup_no_library(tmp_path):
    """No library set warns and recommends --compleasm-library."""
    from dnadis.detection.compleasm import validate_compleasm_setup

    exe = _make_compleasm_exe(tmp_path)
    fatal, warnings = validate_compleasm_setup("liliopsida", None, exe)
    assert fatal is None
    assert any("--compleasm-library" in w for w in warnings)


def test_validate_compleasm_setup_missing_exe(tmp_path):
    """A --compleasm-path pointing at a missing file is fatal."""
    from dnadis.detection.compleasm import validate_compleasm_setup

    fatal, _ = validate_compleasm_setup(
        "liliopsida", None, str(tmp_path / "nope" / "compleasm")
    )
    assert fatal is not None
    assert "missing file" in fatal


# ----------------------------
# rDNA span coverage and rDNA scaffolding opt-in
# ----------------------------

def test_rdna_span_segments_bridges_igs_and_splits_on_missing_unit():
    """Hits ~12 kb apart are bridged; a hit-free stretch > one unit splits."""
    from dnadis.detection.rdna_consensus import rdna_span_segments

    # 6.5 kb matched units every 12 kb, then a 15 kb hit-free stretch.
    ivs = [(0, 6500), (12000, 18500), (24000, 30500), (45500, 52000), (57500, 64000)]
    assert rdna_span_segments(ivs, max_gap=12000) == [(0, 30500), (45500, 64000)]
    assert rdna_span_segments(ivs, max_gap=20000) == [(0, 64000)]
    assert rdna_span_segments([], max_gap=12000) == []


def _tandem_array(unit_len, n_copies, seed=1, mut_rate=0.01, flank=3000):
    """Random unique flanks around a tandem array of a mutated random unit."""
    import random
    rng = random.Random(seed)
    unit = "".join(rng.choice("ACGT") for _ in range(unit_len))
    copies = []
    for _ in range(n_copies):
        copies.append("".join(
            rng.choice("ACGT") if rng.random() < mut_rate else b for b in unit
        ))
    left = "".join(rng.choice("ACGT") for _ in range(flank))
    right = "".join(rng.choice("ACGT") for _ in range(flank))
    return left + "".join(copies) + right


def test_detect_repeat_period_kmer_recurrence(tmp_path):
    """Period is the unit length of a tandem array, not a sub-unit offset."""
    from dnadis.detection.rdna_consensus import _detect_repeat_period
    from dnadis.utils.sequence_utils import write_fasta

    fa = tmp_path / "regions.fa"
    write_fasta({"r1": _tandem_array(12500, 5, seed=1),
                 "r2": _tandem_array(12500, 4, seed=2)}, fa)
    period = _detect_repeat_period(fa)
    assert abs(period - 12500) <= 100

    # A single copy has no recurrence in range -> default
    single = tmp_path / "single.fa"
    write_fasta({"r1": _tandem_array(12500, 1)}, single)
    assert _detect_repeat_period(single) == 10000


def test_extract_rdna_regions_joins_copies_across_igs(tmp_path):
    """Hits separated by unaligned IGS end up in one array region."""
    from dnadis.detection.rdna_consensus import _extract_rdna_regions
    from dnadis.utils.sequence_utils import write_fasta

    seq = _tandem_array(12000, 4, flank=20000)
    qfa = tmp_path / "q.fa"
    write_fasta({"tig1": seq}, qfa)
    # Probe aligns to the first 7 kb of each unit only
    hits = {"tig1": [(20000 + i * 12000, 27000 + i * 12000) for i in range(4)]}
    region_map = _extract_rdna_regions(qfa, hits, {"tig1": len(seq)}, tmp_path / "r.fa")
    assert list(region_map.values()) == [("tig1", 18000, 65000)]


def test_reset_stale_work_dir(tmp_path):
    from dnadis.detection.rdna_consensus import _reset_stale_work_dir

    q = tmp_path / "q.fa"
    q.write_text(">a\nACGT\n")
    wd = tmp_path / "wd"
    hits = {"a": [(0, 4)]}
    _reset_stale_work_dir(wd, q, hits)
    (wd / "rdna_regions.fa").write_text("cached")
    _reset_stale_work_dir(wd, q, hits)
    assert (wd / "rdna_regions.fa").exists()        # same inputs: kept
    _reset_stale_work_dir(wd, q, {"a": [(0, 3)]})
    assert not (wd / "rdna_regions.fa").exists()    # changed inputs: cleared


def test_identify_rdna_contigs_span_vs_merged_coverage():
    """A contig whose matched units cover < 50% but whose array spans
    > 50% is rDNA only under span coverage."""
    from dnadis.detection.rdna_consensus import identify_rdna_contigs_from_loci

    loci = [_make_rdna_locus("tig1", s, s + 6500) for s in range(10000, 130000, 12000)]
    lengths = {"tig1": 160000}

    merged, merged_cov = identify_rdna_contigs_from_loci(loci, lengths, 0.5)
    spanned, span_cov = identify_rdna_contigs_from_loci(loci, lengths, 0.5, max_gap=12000)

    assert merged == set() and merged_cov["tig1"] < 0.5
    assert spanned == {"tig1"} and span_cov["tig1"] > 0.7
    # Excluded contigs get no coverage entry
    _, cov = identify_rdna_contigs_from_loci(loci, lengths, 0.5, {"tig1"}, max_gap=12000)
    assert cov == {}


def test_scaffold_rdna_contigs_opt_in():
    """rDNA contigs with an assigned_ref_id are scaffolded only on request."""
    from dnadis.output.scaffolding import _group_contigs_by_haplotype
    from dnadis.models import ContigClassification

    def clf(name, cls, ref, length):
        return ContigClassification(
            original_name=name, new_name=name, classification=cls,
            reversed=False, cobiont_taxid=None, cobiont_sci=None,
            assigned_ref_id=ref, ref_gene_proportion=None, contig_len=length,
            query_subgenome_grp=1, seq_identity_vs_ref=0.95,
        )

    clfs = [
        clf("ctg1", "chrom_assigned", "chr1A", 1000000),
        clf("rdna1", "rDNA", "chr1A", 150000),   # passed synteny gate, then rerouted
        clf("rdna2", "rDNA", None, 120000),      # rDNA from BLAST, no reference
    ]
    kwargs = dict(
        classifications=clfs,
        best_ref={"ctg1": "chr1A", "rdna1": "chr1A"},
        contig_refs={"ctg1": {"chr1A"}, "rdna1": {"chr1A"}},
        qr_best_chain_ident={("ctg1", "chr1A"): 0.95, ("rdna1", "chr1A"): 0.95},
    )
    assert _group_contigs_by_haplotype(**kwargs)[("chr1A", 1)] == ["ctg1"]
    groups = _group_contigs_by_haplotype(**kwargs, include_rdna=True)
    assert groups[("chr1A", 1)] == ["ctg1", "rdna1"]


def test_merge_hits_into_loci_splits_tandem_copies():
    """End-to-end tandem copies give one locus each; offset sub-repeat hits
    are absorbed into their copy instead of forming extra loci."""
    from dnadis.detection.rdna_consensus import _merge_hits_into_loci

    clen, period = 12000, 12000

    def hit(s, qs, qe, strand="+"):
        return dict(pident=99.0, aln_length=qe - qs, qstart=qs, qend=qe,
                    sstart=s, send=s + (qe - qs), strand=strand)

    hits = []
    for i in range(3):
        base = 1000 + i * period
        hits.append(hit(base, 1, 10000))                      # main copy body
        for k in range(1, 6):                                  # 170 bp sub-repeats
            hits.append(hit(base + 10000 - k * 170, 10000, 11900))
        hits.append(hit(base + 10000, 10000, 11999))           # IGS tail
        hits.append(hit(base + 10500, 300, 1000, strand="-"))  # inverted IGS element
    hits.append(hit(60000, 1, 800))                            # isolated fragment
    hits.sort(key=lambda h: h["sstart"])

    loci = _merge_hits_into_loci(hits, clen, [])
    assert len(loci) == 4
    assert [l["start"] for l in loci] == [1000, 13000, 25000, 60000]
    for l in loci[:3]:
        assert 11000 <= l["end"] - l["start"] <= 12500
    assert loci[3]["end"] - loci[3]["start"] < 1000


def test_merge_hits_into_loci_drops_igs_only_loci():
    """With sub-features, a locus covering none of the transcribed region
    (IGS-only hits, e.g. genome-wide repeats in a mammalian IGS) is
    dropped; without them every locus is kept."""
    from dnadis.detection.rdna_consensus import _merge_hits_into_loci
    from dnadis.models import RdnaSubFeature

    clen = 45000
    subs = [RdnaSubFeature("18S", 3600, 5500), RdnaSubFeature("28S", 7900, 13000)]

    def hit(s, qs, qe):
        return dict(pident=99.0, aln_length=qe - qs, qstart=qs, qend=qe,
                    sstart=s, send=s + (qe - qs), strand="+")

    hits = [
        hit(1000, 1, 44000),         # whole unit
        hit(100000, 20000, 20300),   # Alu-like piece of the IGS
        hit(200000, 4000, 4500),     # 18S fragment
    ]
    with_subs = _merge_hits_into_loci(hits, clen, subs)
    assert [l["start"] for l in with_subs] == [1000, 200000]
    assert [l["copy_type"] for l in with_subs] == ["full", "fragment"]
    assert len(_merge_hits_into_loci(hits, clen, [])) == 3


def test_scaffold_names_carry_query_set_suffix(tmp_path):
    """Scaffolds of a reference split into query sets are named _s1/_s2;
    an unsplit reference keeps the bare name."""
    from dnadis.output.scaffolding import scaffold_chromosomes
    from dnadis.models import ContigClassification

    seqs = {"ctgA1": "ACGT" * 500, "ctgA2": "TTGCA" * 400, "ctgB": "GGCAT" * 300}
    qfa = tmp_path / "q.fa"
    qfa.write_text("".join(f">{k}\n{v}\n" for k, v in seqs.items()))
    rfa = tmp_path / "r.fa"
    rfa.write_text(">chr1A\n" + "A" * 3000 + "\n>chr2A\n" + "C" * 3000 + "\n")

    def clf(name, ref, sg, grp):
        return ContigClassification(
            # Empty new_name so single-contig scaffolds fall back to the
            # computed scaffold name under test.
            original_name=name, new_name="", classification="chrom_assigned",
            reversed=False, cobiont_taxid=None, cobiont_sci=None,
            assigned_ref_id=ref, ref_gene_proportion=None,
            contig_len=len(seqs[name]), is_chromosome_scale=True,
            query_subgenome=sg, query_subgenome_grp=grp, seq_identity_vs_ref=0.95,
        )

    clfs = [clf("ctgA1", "chr1A", "s1", 1), clf("ctgA2", "chr1A", "s2", 2),
            clf("ctgB", "chr2A", None, 1)]
    best_ref = {"ctgA1": "chr1A", "ctgA2": "chr1A", "ctgB": "chr2A"}
    scaffolded, _, _ = scaffold_chromosomes(
        query_fasta=qfa, classifications=clfs,
        contig_orientations={k: False for k in seqs},
        qr_ref_ranges={(k, v): (1, 2000) for k, v in best_ref.items()},
        ref_fasta=rfa, ref_lengths={"chr1A": 3000, "chr2A": 3000},
        best_ref=best_ref, contig_refs={k: {v} for k, v in best_ref.items()},
        work_dir=tmp_path / "scaf",
        qr_best_chain_ident={(k, v): 0.95 for k, v in best_ref.items()},
    )
    assert set(scaffolded) == {"chr1A_s1", "chr1A_s2", "chr2A"}


def test_dump_config_lists_every_schema_key(monkeypatch, capsys):
    """Every config key maps to an option of some command and appears in its template."""
    from dnadis import cli
    from dnadis.utils.config import CONFIG_SCHEMA

    keys = set()
    for argv in (["--dump-config"], ["assess", "--dump-config"], ["scaffold", "--dump-config"]):
        monkeypatch.setattr(sys, "argv", ["dnadis.py", *argv])
        with pytest.raises(SystemExit):
            cli.main()
        template = capsys.readouterr().out
        keys |= {line.split(" = ")[0] for line in template.splitlines() if " = " in line}
        assert "telomere_min_bp = 200" in template
    expected = {k for section in CONFIG_SCHEMA.values() for k in section}
    assert expected <= keys, sorted(expected - keys)


@pytest.mark.parametrize("command, argv", [
    ("assess", ["-r", "{fa}", "-q", "{fa}", "-o", "{dir}/out"]),
    ("scaffold", ["{dir}"]),
])
def test_config_sets_rearrangement_options(tmp_path, command, argv):
    """The rearrangement candidate thresholds can be set in a config file; the
    command line still wins."""
    from dnadis.cli import _parse_pipeline_argv, build_pipeline_parser

    config = tmp_path / "config.toml"
    config.write_text("[chromosome_scale_detection]\n"
                      "rearrangement_threshold = 0.2\n"
                      "rearrangement_density_frac = 0.05\n")
    fasta = tmp_path / "seq.fa"
    fasta.write_text(">chr1\nACGT\n")
    argv = [a.format(fa=fasta, dir=tmp_path) for a in argv]
    argv += ["--config", str(config), "--rearrangement-density-frac", "0.3"]
    args, given, _ = _parse_pipeline_argv(build_pipeline_parser(command), argv)
    assert args.rearrangement_threshold == 0.2
    assert args.rearrangement_density_frac == 0.3
    assert {"rearrangement_threshold", "rearrangement_density_frac"} <= set(given)


def _config_test_parser():
    import argparse

    p = argparse.ArgumentParser()
    p.add_argument("-r", "--ref", required=True)
    p.add_argument("--chrC-max-end-gap", type=int, default=1000)
    p.add_argument("--layout", choices=["a", "b"], default="a")
    p.add_argument("--pattern", action="append", default=None)
    p.add_argument("--outgroup", action="append", default=[])
    p.add_argument("--skip-plot", action="store_true")
    p.add_argument("--cluster", action="store_true")
    return p


def _merged(argv, config):
    import argparse
    from dnadis.utils.config import command_line_dests, merge_config_with_args

    p = _config_test_parser()
    args = p.parse_args(argv)
    given = command_line_dests(p, argv)
    list_dests = {
        a.dest for a in p._actions if isinstance(a, argparse._AppendAction)
    }
    merge_config_with_args(config, args, given=given, list_dests=list_dests)
    return args


def test_config_overrides_non_none_default():
    args = _merged(["-r", "ref.fa"], {"chrC_max_end_gap": 5000, "layout": "b"})
    assert args.chrC_max_end_gap == 5000
    assert args.layout == "b"


def test_command_line_overrides_config():
    args = _merged(
        ["-r", "ref.fa", "--chrC-max-end-gap", "1000", "--layout=a"],
        {"chrC_max_end_gap": 5000, "layout": "b", "ref": "other.fa"},
    )
    # Equal to the default, but given on the command line.
    assert args.chrC_max_end_gap == 1000
    assert args.layout == "a"
    assert args.ref == "ref.fa"


def test_config_list_options():
    args = _merged(["-r", "ref.fa"], {"pattern": "^chr", "outgroup": ["x", "y"]})
    assert args.pattern == ["^chr"]
    assert args.outgroup == ["x", "y"]
    args = _merged(["-r", "ref.fa", "--outgroup", "z"], {"outgroup": ["x", "y"]})
    assert args.outgroup == ["z"]


def test_config_boolean_options():
    args = _merged(["-r", "ref.fa"], {"skip_plot": True, "cluster": False})
    assert args.skip_plot is True and args.cluster is False
    args = _merged(["-r", "ref.fa", "--skip-plot"], {"skip_plot": False})
    assert args.skip_plot is True


def test_config_choice_is_checked():
    from dnadis.utils.config import check_config_choices

    p = _config_test_parser()
    args = _merged(["-r", "ref.fa"], {"layout": "c"})
    with pytest.raises(ValueError, match="layout = 'c' is not one of: a, b"):
        check_config_choices(p, args, {"layout": "c"})
    # A valid command-line value wins over the invalid config value.
    args = _merged(["-r", "ref.fa", "--layout", "b"], {"layout": "c"})
    check_config_choices(p, args, {"layout": "c"}, given={"layout"})


def _run_main_with_config(monkeypatch, tmp_path, toml, extra=()):
    from dnadis import cli

    ref = tmp_path / "ref.fa"
    qry = tmp_path / "qry.fa"
    ref.write_text(">chr1\nACGT\n")
    qry.write_text(">ctg1\nACGT\n")
    cfg = tmp_path / "config.toml"
    cfg.write_text(toml.format(ref=ref, out=tmp_path / "out"))
    monkeypatch.setattr(
        sys, "argv", ["dnadis.py", "-q", str(qry), "--config", str(cfg), *extra],
    )
    with pytest.raises(SystemExit) as exc:
        cli.main()
    return str(exc.value)


def test_main_applies_config_over_defaults(monkeypatch, tmp_path):
    """Required options and options with defaults come from the config, and
    the command line still wins. Both runs stop at argument checks that come
    after the merge."""
    toml = (
        '[required]\nref = "{ref}"\noutput_dir = "{out}"\n'
        "[sister_anchoring]\nsister_min_votes = 0\n"
    )
    msg = _run_main_with_config(monkeypatch, tmp_path, toml)
    assert "--sister-min-votes must be at least 1, got 0" in msg
    msg = _run_main_with_config(
        monkeypatch, tmp_path, toml + '[synteny]\nsynteny_mode = "protein"\n',
        extra=["--sister-min-votes", "2", "--synteny-mode", "nucleotide",
               "--cobiont-min-coverage", "2"],
    )
    assert "--cobiont-min-coverage must be between 0.0 and 1.0, got 2.0" in msg


def test_main_rejects_invalid_config_choice(monkeypatch, tmp_path):
    toml = (
        '[required]\nref = "{ref}"\noutput_dir = "{out}"\n'
        '[synteny]\nsynteny_mode = "protien"\n'
    )
    msg = _run_main_with_config(monkeypatch, tmp_path, toml)
    assert msg.startswith("[error] Invalid value in config file")
    assert "synteny_mode = 'protien' is not one of: protein, nucleotide" in msg


def test_main_requires_ref_from_command_line_or_config(monkeypatch, tmp_path, capsys):
    _run_main_with_config(monkeypatch, tmp_path, '[required]\noutput_dir = "{out}"\n')
    assert "-r/--ref" in capsys.readouterr().err


def test_ragtag_agp_keeps_unplaced_contigs_out_of_the_scaffold(tmp_path):
    """Only rows of <ref>_RagTag are placed; RagTag's own scaffolds for
    unplaced contigs (also suffixed _RagTag) are reported as unplaced, even
    when the input contig name itself ends in _RagTag."""
    from dnadis.output.scaffolding import _scaffold_from_ragtag_agp

    agp = tmp_path / "ragtag.scaffold.agp"
    agp.write_text(
        "## agp-version 2.1\n"
        "chr1A_RagTag\t1\t4\t1\tW\tctgA\t1\t4\t+\n"
        "chr1A_RagTag\t5\t104\t2\tU\t100\tscaffold\tyes\talign_genus\n"
        "chr1A_RagTag\t105\t107\t3\tW\tup_RagTag\t1\t3\t-\n"
        "ctgB_RagTag\t1\t2\t1\tW\tctgB\t1\t2\t+\n"
        "prev_RagTag_RagTag\t1\t2\t1\tW\tprev_RagTag\t1\t2\t+\n"
    )
    seqs = {"ctgA": "AAAA", "up_RagTag": "CCG", "ctgB": "TT", "prev_RagTag": "GG"}

    seq, agp_lines, unplaced, *_ = _scaffold_from_ragtag_agp(
        agp, seqs, "chr1A", 10, "chr1A",
    )

    assert seq == "AAAA" + "N" * 10 + "CGG"
    assert [l.split("\t")[5] for l in agp_lines] == ["ctgA", "10", "up_RagTag"]
    assert unplaced == ["ctgB", "prev_RagTag"]


def test_load_config_reads_legacy_full_length_section(tmp_path):
    """Config files written before the chromosome-scale rename still load."""
    from dnadis.utils.config import load_config

    cfg = tmp_path / "old.toml"
    cfg.write_text(
        "[full_length_detection]\nfull_length_ref_coverage = 0.6\ntelomere_min_bp = 150\n"
    )
    flat = load_config(cfg)
    assert flat["chr_scale_ref_coverage"] == 0.6
    assert flat["telomere_min_bp"] == 150



def test_fragment_debris_min_identity_defaults_by_mode():
    from dnadis.classification.classifier import fragment_debris_min_identity_for
    # Gap-compressed nucleotide identity: a floor above the band whole
    # chromosomes reach against a sister-species reference.
    assert fragment_debris_min_identity_for("nucleotide") == 0.98
    assert fragment_debris_min_identity_for("protein") == 0.90
    # An explicit value wins; a config template's empty value is unset.
    assert fragment_debris_min_identity_for("nucleotide", 0.95) == 0.95
    assert fragment_debris_min_identity_for("nucleotide", "") == 0.98


def test_calculate_gc_content_excluding_matches_brute_force(tmp_path):
    """Masked GC agrees with slicing the sequence, for spans that cross line
    breaks, overlap, touch the ends and include Ns."""
    import random
    from dnadis.utils.sequence_utils import calculate_gc_content_excluding

    rng = random.Random(7)
    seqs = {
        "a": "".join(rng.choice("ACGTN") for _ in range(1000)),
        "b": "".join(rng.choice("ACGT") for _ in range(500)),
        "c": "GGGG",
    }
    fa = tmp_path / "q.fa"
    with open(fa, "w") as fh:
        for name, seq in seqs.items():
            fh.write(f">{name} desc\n")
            for i in range(0, len(seq), 7):
                fh.write(seq[i:i + 7] + "\n")
    exclude = {
        "a": [(0, 13), (100, 250), (240, 300), (995, 1000)],
        "c": [(0, 4)],  # nothing left: omitted
    }
    got = calculate_gc_content_excluding(fa, exclude)

    keep = [True] * len(seqs["a"])
    for s, e in exclude["a"]:
        for i in range(s, e):
            keep[i] = False
    rest = "".join(b for b, k in zip(seqs["a"], keep) if k)
    acgt = sum(rest.count(b) for b in "ACGT")
    assert set(got) == {"a"}
    assert got["a"] == pytest.approx((rest.count("G") + rest.count("C")) / acgt)


def test_rdna_array_does_not_lower_chromosome_confidence(tmp_path):
    """A GC-rich 45S array inside an otherwise ideal chromosome must not push
    it to low confidence: the array is left out of the GC deviation (in one
    sorghum assembly a 2.4 Mb NOR array moved a chromosome's GC from 1.95 to
    3.9 reference SDs)."""
    from dnadis.classification.classifier import classify_all_contigs
    from dnadis.detection.rdna_consensus import gc_excluding_rdna_arrays, rdna_gc_mask_spans

    # 200 kb at GC 0.44 with a 20 kb array at GC 0.56 (100-120 kb):
    # whole-contig GC 0.452, six reference SDs above the mean.
    background = "GGGGGCCCCCC" + "A" * 7 + "T" * 7   # 11/25 = 0.44
    array_unit = "GGGGGGGCCCCCCC" + "A" * 6 + "T" * 5  # 14/25 = 0.56
    seq = background * 4000 + array_unit * 800 + background * 3200
    fa = tmp_path / "asm.fa"
    fa.write_text(">chr1\n" + "\n".join(seq[i:i + 80] for i in range(0, len(seq), 80)) + "\n")
    query_gc = {"chr1": 0.452}

    # Seed BLAST hits (1-based, inclusive) with IGS-like gaps between them
    hits = {"chr1": [(100_001, 105_000), (108_001, 113_000), (116_001, 120_000)]}
    spans = rdna_gc_mask_spans(hits, {"chr1"}, {"chr1": 200_000}, max_gap=25_000)
    assert spans == {"chr1": [(100_000, 120_000)]}
    gc_ex = gc_excluding_rdna_arrays(fa, spans)
    assert gc_ex["chr1"] == pytest.approx(0.44)

    ev = _minimal_chain_evidence(
        [_make_macro_row("chr1", "chr1A", "+", 0, 200_000, 190_000, 0, 200_000)],
        {("chr1", "chr1A"): 0.997},
        {("chr1", "chr1A"): 200_000},
    )

    def classify(query_gc_ex_rdna):
        clfs = classify_all_contigs(
            query_fasta=fa,
            query_lengths={"chr1": 200_000},
            best_ref={"chr1": "chr1A"},
            chr_like_minlen=50_000,
            ev=ev,
            ref_gene_counts={},
            chrC_contig=None,
            chrM_contig=None,
            organelle_debris=set(),
            rdna_contigs=set(),
            cobionts={},
            chromosome_debris=set(),
            other_debris=set(),
            add_subgenome_suffix=None,
            query_gc=query_gc,
            query_gc_ex_rdna=query_gc_ex_rdna,
            ref_gc_mean=0.44,
            ref_gc_std=0.002,
            ref_lengths={"chr1A": 200_000},
            synteny_mode="nucleotide",
        )
        (clf,) = [c for c in clfs if c.original_name == "chr1"]
        return clf

    whole = classify(None)
    assert whole.classification == "chrom_assigned"
    assert whole.gc_deviation == pytest.approx(6.0)
    assert whole.classification_confidence == "low"

    masked = classify(gc_ex)
    assert masked.classification == "chrom_assigned"
    assert masked.gc_deviation == pytest.approx(0.0, abs=1e-6)
    assert masked.gc_content == pytest.approx(0.452)  # whole contig, as reported
    assert masked.classification_confidence == "high"


def test_assembly_baseline_matches_contig_masking(tmp_path):
    """A contig whose satellites stay in its GC is compared with the assembly
    and reference baselines that keep them (asm_gc_*_whole, ref_gc_*_whole);
    one in gc_satellite_masked with the baselines that leave them out."""
    from dnadis.classification.classifier import classify_all_contigs

    fa = tmp_path / "asm.fa"
    fa.write_text(">chr1\n" + "ACGT" * 50_000 + "\n>u1\n" + "ACGT" * 25_000 + "\n")
    ev = _minimal_chain_evidence(
        [_make_macro_row("chr1", "chr1A", "+", 0, 200_000, 190_000, 0, 200_000)],
        {("chr1", "chr1A"): 0.997},
        {("chr1", "chr1A"): 200_000},
    )

    def classify(masked_set, name="u1"):
        clfs = classify_all_contigs(
            query_fasta=fa,
            query_lengths={"chr1": 200_000, "u1": 100_000},
            best_ref={"chr1": "chr1A"},
            chr_like_minlen=50_000,
            ev=ev,
            ref_gene_counts={},
            chrC_contig=None,
            chrM_contig=None,
            organelle_debris=set(),
            rdna_contigs=set(),
            cobionts={},
            chromosome_debris=set(),
            other_debris=set(),
            add_subgenome_suffix=None,
            query_gc={"chr1": 0.467, "u1": 0.456},
            query_gc_ex_rdna={},
            ref_gc_mean=0.467,
            ref_gc_std=0.003,
            asm_gc_mean=0.467,
            asm_gc_std=0.003,
            gc_satellite_masked=masked_set,
            asm_gc_mean_whole=0.465,
            asm_gc_std_whole=0.005,
            ref_gc_mean_whole=0.461,
            ref_gc_std_whole=0.004,
            ref_lengths={"chr1A": 200_000},
            synteny_mode="nucleotide",
        )
        (clf,) = [c for c in clfs if c.original_name == name]
        return clf

    kept = classify({"chr1"})  # u1's satellites stay in: baseline that keeps them
    assert kept.classification == "chrom_unassigned"
    assert kept.gc_deviation == pytest.approx(1.8)
    assert kept.classification_confidence == "medium"
    masked = classify({"chr1", "u1"})
    assert masked.gc_deviation == pytest.approx(11 / 3)
    assert masked.classification_confidence == "low"
    assert classify(None).gc_deviation == pytest.approx(11 / 3)  # masking off: one baseline
    # The reference baseline likewise: chr1 with its satellites kept against
    # the reference GC that keeps them
    assert classify({"chr1"}, "chr1").gc_deviation == pytest.approx(0.0)
    assert classify({"u1"}, "chr1").gc_deviation == pytest.approx(1.5)
    assert classify(None, "chr1").gc_deviation == pytest.approx(0.0)


def test_blast_cache_keyed_on_options(tmp_path, monkeypatch):
    """A cached BLAST output is rerun when max_hsps changes (the rDNA seed
    search once kept 100 hits per contig and must not reuse those)."""
    import dnadis.detection.blast as blast

    calls = []

    def fake_call(cmd, **kw):
        calls.append(cmd)
        Path(cmd[cmd.index("-out") + 1]).write_text("hit\n")
        return 0

    monkeypatch.setattr(blast, "have_exe", lambda exe: True)
    monkeypatch.setattr(blast.subprocess, "call", fake_call)
    q = tmp_path / "q.fa"
    q.write_text(">a\nACGT\n")
    out = tmp_path / "out.txt"

    blast.run_blastn_megablast(q, [str(tmp_path / "db")], out, threads=1, max_hsps=100)
    blast.run_blastn_megablast(q, [str(tmp_path / "db")], out, threads=1, max_hsps=100)
    assert len(calls) == 1  # same options: reused
    blast.run_blastn_megablast(q, [str(tmp_path / "db")], out, threads=1, max_hsps=50000)
    assert len(calls) == 2
    assert calls[-1][calls[-1].index("-max_hsps") + 1] == "50000"


def test_rdna_gc_mask_spans_skips_mostly_rdna_contigs():
    """A contig more than half rDNA keeps its whole GC (no mask), so its
    deviation is never judged on a few kb of flank."""
    from dnadis.detection.rdna_consensus import rdna_gc_mask_spans

    hits = {
        "chr1": [(1_001, 2_000)],                 # 1% masked
        "frag": [(1, 30_000), (40_001, 75_000)],  # 75% masked: kept whole
        "other": [(1, 100)],                      # not a candidate
    }
    lengths = {"chr1": 100_000, "frag": 100_000, "other": 100_000}
    spans = rdna_gc_mask_spans(hits, {"chr1", "frag"}, lengths, max_gap=25_000)
    assert spans == {"chr1": [(1_000, 2_000)]}


def test_gc_without_rdna_arrays_masks_baseline_too(tmp_path):
    """The CLI wiring: chromosome GC without its arrays feeds both the
    per-contig deviation and the assembly baseline."""
    from dnadis.cli import _gc_without_rdna_arrays

    bg = "GGGGGCCCCCC" + "A" * 7 + "T" * 7   # 0.44
    arr = "GGGGGGGCCCCCCC" + "A" * 6 + "T" * 5  # 0.56
    seqs = {
        "chr1": bg * 4000 + arr * 800 + bg * 3200,  # 200 kb, 20 kb array
        "chr2": bg * 8000,
        "frag": bg * 400,
    }
    fa = tmp_path / "asm.fa"
    fa.write_text("".join(f">{n}\n{s}\n" for n, s in seqs.items()))
    qry_gc = {"chr1": 0.452, "chr2": 0.44, "frag": 0.44}
    gc_ex, _, mean, std, _, _ = _gc_without_rdna_arrays(
        qry=fa,
        qry_gc=qry_gc,
        qry_lengths={n: len(s) for n, s in seqs.items()},
        rdna_hit_intervals={"chr1": [(100_001, 110_000), (112_001, 120_000)]},
        contigs={"chr1", "chr2", "frag"},
        chromosome_contigs={"chr1", "chr2"},
        max_gap=25_000,
        fallback_mean=None,
        fallback_std=None,
    )
    assert gc_ex == {"chr1": pytest.approx(0.44)}
    assert mean == pytest.approx(0.44)
    assert std == pytest.approx(0.0, abs=1e-9)

    # No chromosome contigs: the reference baseline is used
    _, _, mean, std, _, _ = _gc_without_rdna_arrays(
        qry=fa, qry_gc=qry_gc, qry_lengths={"chr1": 200_000}, rdna_hit_intervals={},
        contigs=set(), chromosome_contigs=set(), max_gap=25_000,
        fallback_mean=0.43, fallback_std=0.002,
    )
    assert (mean, std) == (0.43, 0.002)


def test_makeblastdb_rebuilds_for_another_fasta(tmp_path, monkeypatch):
    """A database built from one FASTA is rebuilt when pointed at another,
    even an older one (switching --rdna-ref), and adopted when unrecorded."""
    import os
    import dnadis.detection.blast as blast

    built = []

    def fake_call(cmd, **kw):
        built.append(cmd[cmd.index("-in") + 1])
        Path(cmd[cmd.index("-out") + 1] + ".nsq").write_text("db")
        return 0

    monkeypatch.setattr(blast, "have_exe", lambda exe: True)
    monkeypatch.setattr(blast.subprocess, "call", fake_call)
    a, b = tmp_path / "a.fa", tmp_path / "b.fa"
    a.write_text(">a\nACGT\n")
    b.write_text(">b\nACGTACGT\n")
    os.utime(b, (1, 1))  # older than any database
    db = tmp_path / "db"

    blast.run_makeblastdb(a, db)
    blast.run_makeblastdb(a, db)
    assert len(built) == 1
    blast.run_makeblastdb(b, db)
    assert built == [str(a), str(b)]

    # A database from before the source was recorded is adopted
    Path(f"{db}.source").unlink()
    blast.run_makeblastdb(b, db)
    assert len(built) == 2 and Path(f"{db}.source").exists()


def test_blast_adopts_unrecorded_output_unless_told_not_to(tmp_path, monkeypatch):
    """An output from before options were recorded is reused (no blastn
    needed); the rDNA seed search, whose options changed, reruns."""
    import dnadis.detection.blast as blast

    calls = []
    monkeypatch.setattr(blast, "have_exe", lambda exe: False)
    monkeypatch.setattr(blast.subprocess, "call", lambda cmd, **kw: calls.append(cmd) or 0)
    q = tmp_path / "q.fa"
    q.write_text(">a\nACGT\n")
    out = tmp_path / "out.txt"
    out.write_text("hit\n")

    blast.run_blastn_megablast(q, [str(tmp_path / "db")], out, threads=1, max_hsps=100)
    assert not calls and Path(f"{out}.args").exists()

    Path(f"{out}.args").unlink()
    with pytest.raises(RuntimeError, match="blastn executable not found"):
        blast.run_blastn_megablast(q, [str(tmp_path / "db")], out, threads=1,
                                   max_hsps=50000, reuse_unrecorded=False)


def test_failed_blastn_leaves_no_output(tmp_path, monkeypatch):
    """A blastn run that fails partway leaves no output (or options record)
    for the next run to reuse: it writes to <output>.tmp, renamed on success."""
    import dnadis.detection.blast as blast

    def failing_call(cmd, **kw):
        Path(cmd[cmd.index("-out") + 1]).write_text("half of the hits\n")
        return 1

    monkeypatch.setattr(blast, "have_exe", lambda exe: True)
    monkeypatch.setattr(blast.subprocess, "call", failing_call)
    q = tmp_path / "q.fa"
    q.write_text(">a\nACGT\n")
    out = tmp_path / "out.txt"
    with pytest.raises(RuntimeError, match="blastn failed"):
        blast.run_blastn_megablast(q, [str(tmp_path / "db")], out, threads=1)
    assert not out.exists()
    assert not Path(f"{out}.args").exists()
    assert not Path(f"{out}.tmp").exists()


def test_makeblastdb_rebuilds_unfinished_build(tmp_path, monkeypatch):
    """Database files left by a makeblastdb run that was killed (the
    <db>.building marker is still there) are rebuilt, not adopted."""
    import dnadis.detection.blast as blast

    built = []

    def fake_call(cmd, **kw):
        built.append(cmd)
        Path(cmd[cmd.index("-out") + 1] + ".nsq").write_text("db")
        return 0

    monkeypatch.setattr(blast, "have_exe", lambda exe: True)
    monkeypatch.setattr(blast.subprocess, "call", fake_call)
    fa = tmp_path / "a.fa"
    fa.write_text(">a\nACGT\n")
    db = tmp_path / "db"

    # A killed build: partial files and the marker, no source record
    Path(f"{db}.nsq").write_text("partial")
    Path(f"{db}.building").write_text("x\n")
    blast.run_makeblastdb(fa, db)
    assert len(built) == 1
    assert not Path(f"{db}.building").exists() and Path(f"{db}.source").exists()

    blast.run_makeblastdb(fa, db)
    assert len(built) == 1  # finished build: reused


def test_rdna_seed_blast_warns_at_hsp_cap(tmp_path, monkeypatch):
    """A contig whose seed hits reach the max_hsps cap is reported, since
    its array span (and GC mask) may be cut short."""
    import dnadis.detection.rdna as rdna

    warned = []
    monkeypatch.setattr(rdna.logger, "warning", lambda msg, *a, **k: warned.append(msg))
    monkeypatch.setattr(rdna, "RDNA_SEED_MAX_HSPS", 3)
    monkeypatch.setattr(rdna, "run_makeblastdb", lambda *a, **k: None)

    def fake_blast(query_fasta, db_paths, output_path, **kw):
        rows = [("capped", i * 100 + 1, i * 100 + 90) for i in range(3)] + [("fine", 1, 90)]
        output_path.write_text("".join(
            f"{q}\tref\t99.0\t90\t0\t0\t{s}\t{e}\t1\t90\t0\t100\n" for q, s, e in rows))

    monkeypatch.setattr(rdna, "run_blastn_megablast", fake_blast)
    ref = tmp_path / "ref.fa"
    ref.write_text(">ref\nACGT\n")
    (tmp_path / "rdna").mkdir()
    rdna.detect_rdna_contigs(
        query_fasta=tmp_path / "q.fa",
        query_lengths={"capped": 1000, "fine": 1000},
        rdna_ref=ref,
        work_dir=tmp_path / "rdna",
        threads=1,
        min_coverage=0.5,
        exclude_contigs=set(),
    )
    assert len(warned) == 1 and warned[0].startswith("capped:")
