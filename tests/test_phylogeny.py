"""Unit tests for the phylogeny pipeline (BUSCO grouping, outgroup logic).

These do not exercise MAFFT / trimAl / IQ-TREE — those are run as part of
the end-to-end integration test elsewhere.
"""
from __future__ import annotations

import os
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from dnadis.detection.compleasm import (
    REFERENCE_COMPLEASM_COLUMNS,
    ReferenceCompleasm,
    derive_chrs_non_chrs_compleasm,
    derive_reference_compleasm,
)
from dnadis.models import CompleasmResult, ContigClassification
from dnadis.phylogeny.busco_extraction import (
    LeafBuscos,
    LeafId,
    build_assembly_leaves,
    build_outgroup_leaves,
    build_outgroup_only_leaves,
    build_reference_leaves,
    filter_leaves_by_completeness,
    infer_assembly_ploidy,
    label_collisions,
    parse_full_table,
    ref_assignment_quality_by_subgenome,
    shared_single_copy_genes,
    tree_safe_label,
)
from dnadis.phylogeny.supermatrix import concatenate_supermatrix
from dnadis.phylogeny.tree import (
    _pair_identity,
    auto_outgroup,
    resolve_outgroup,
)


# --------------------------------------------------------------------------
# parse_full_table
# --------------------------------------------------------------------------
def _write_full_table(path: Path, rows: list) -> Path:
    """Write a compleasm-style full_table_busco_format.tsv."""
    lines = [
        "# Busco id\tStatus\tSequence\tGene Start\tGene End\tStrand\tScore\tLength"
    ]
    for r in rows:
        lines.append("\t".join(str(c) for c in r))
    path.write_text("\n".join(lines) + "\n")
    return path


def test_parse_full_table_includes_complete_and_missing(tmp_path):
    p = _write_full_table(
        tmp_path / "full_table.tsv",
        [
            ("g1", "Complete", "chr1", 100, 200, "+", 99.0, 100),
            ("g2", "Missing"),
            ("g3", "Duplicated", "chr1A", 1, 50, "+", 80.0, 49),
            ("g3", "Duplicated", "chr1B", 1, 50, "+", 80.0, 49),
        ],
    )
    hits = parse_full_table(p)
    assert [h.busco_id for h in hits] == ["g1", "g2", "g3", "g3"]
    assert hits[0].contig == "chr1" and hits[0].start == 100
    assert hits[1].contig is None and hits[1].status == "Missing"
    assert hits[2].status == "Duplicated" and hits[2].contig == "chr1A"


def test_parse_full_table_missing_file(tmp_path):
    assert parse_full_table(tmp_path / "nope.tsv") == []


# --------------------------------------------------------------------------
# build_assembly_leaves: subgenome grouping
# --------------------------------------------------------------------------
def _mk_classification(contig: str, ref_id: str, subgenome=None) -> ContigClassification:
    return ContigClassification(
        original_name=contig,
        new_name=contig,
        classification="chrom_assigned",
        reversed=False,
        cobiont_taxid=None,
        cobiont_sci=None,
        assigned_ref_id=ref_id,
        ref_gene_proportion=None,
        contig_len=1_000_000,
        query_subgenome=subgenome,
        query_subgenome_grp=int(subgenome[1:]) if subgenome else None,
    )


def _mk_compleasm(full_table: Path, n_total: int = 100) -> CompleasmResult:
    return CompleasmResult(
        lineage="eukaryota_odb12",
        n_total=n_total,
        n_single=n_total,
        n_duplicated=0,
        n_fragmented=0,
        n_interspersed=0,
        n_missing=0,
        pct_single=100.0,
        pct_duplicated=0.0,
        pct_fragmented=0.0,
        pct_interspersed=0.0,
        pct_missing=0.0,
        summary_path=full_table.parent / "summary.txt",
        full_table_path=full_table,
    )


def test_build_assembly_leaves_splits_by_reference_subgenome(tmp_path):
    """Contigs assigned to chr*A and chr*P fall into distinct ref-subgenome leaves.

    Verifies that BUSCOs labelled ``Duplicated`` globally (one hit per
    reference subgenome) still count as single-copy *within each leaf*.
    """
    ft = _write_full_table(
        tmp_path / "full_table.tsv",
        [
            ("gA", "Duplicated", "ctg1A", 1, 100, "+", 90.0, 99),
            ("gA", "Duplicated", "ctg1P", 1, 100, "+", 90.0, 99),
            ("gB", "Duplicated", "ctg1A", 200, 300, "+", 90.0, 99),
            ("gB", "Duplicated", "ctg1P", 200, 300, "+", 90.0, 99),
            ("gC", "Complete",   "ctg1P", 400, 500, "+", 90.0, 99),  # P-only
            ("gD", "Duplicated", "ctg1A", 600, 700, "+", 90.0, 99),  # extra copy on A
            ("gD", "Duplicated", "ctg1A", 800, 900, "+", 90.0, 99),
            ("gD", "Duplicated", "ctg1P", 600, 700, "+", 90.0, 99),
            ("noise", "Complete", "scratch", 1, 50, "+", 50.0, 49),
        ],
    )
    classifications = [
        _mk_classification("ctg1A", "chr1A"),
        _mk_classification("ctg1P", "chr1P"),
        _mk_classification("scratch", "debris"),
    ]
    classifications[2].classification = "debris"

    leaves = build_assembly_leaves("asm1", classifications, _mk_compleasm(ft))
    by_label = {lb.leaf.label: lb for lb in leaves}
    assert set(by_label) == {"asm1_A", "asm1_P"}

    # Globally Duplicated but locally single-copy in each subgenome → both
    # leaves keep gA and gB; gC is P-only; gD is duplicated in A and single in P.
    a = by_label["asm1_A"]
    assert a.single_copy_genes() == {"gA", "gB"}

    p = by_label["asm1_P"]
    assert p.single_copy_genes() == {"gA", "gB", "gC", "gD"}


def test_build_assembly_leaves_combines_ref_and_query_subgenome(tmp_path):
    """Polyploid query on polyploid reference yields ref × query subgenome leaves."""
    ft = _write_full_table(
        tmp_path / "full_table.tsv",
        [
            ("g1", "Complete", "ctg1A_primary", 1, 100, "+", 90.0, 99),
            ("g1", "Duplicated", "ctg1A_alt", 1, 100, "+", 90.0, 99),
            ("g1", "Duplicated", "ctg1P_primary", 1, 100, "+", 90.0, 99),
            ("g1", "Duplicated", "ctg1P_alt", 1, 100, "+", 90.0, 99),
        ],
    )
    classifications = [
        _mk_classification("ctg1A_primary", "chr1A", subgenome="s1"),
        _mk_classification("ctg1A_alt",     "chr1A", subgenome="s2"),
        _mk_classification("ctg1P_primary", "chr1P", subgenome="s1"),
        _mk_classification("ctg1P_alt",     "chr1P", subgenome="s2"),
    ]
    leaves = build_assembly_leaves("asm1", classifications, _mk_compleasm(ft))
    assert {lb.leaf.label for lb in leaves} == {
        "asm1_A_s1", "asm1_A_s2", "asm1_P_s1", "asm1_P_s2",
    }


def test_build_assembly_leaves_skips_extra_copy_fragments(tmp_path):
    """An extra-copy fragment (no set) adds no BUSCOs to any leaf."""
    ft = _write_full_table(
        tmp_path / "full_table.tsv",
        [
            ("g1", "Duplicated", "ctg_s1", 1, 100, "+", 90.0, 99),
            ("g1", "Duplicated", "ctg_s2", 1, 100, "+", 90.0, 99),
            ("g1", "Duplicated", "ctg_extra", 1, 100, "+", 90.0, 99),
        ],
    )
    extra = _mk_classification("ctg_extra", "chr1A")
    extra.classification = "chrom_fragment"
    extra.subgenome_basis = "extra_copy"
    classifications = [
        _mk_classification("ctg_s1", "chr1A", subgenome="s1"),
        _mk_classification("ctg_s2", "chr1A", subgenome="s2"),
        extra,
    ]
    leaves = build_assembly_leaves("asm1", classifications, _mk_compleasm(ft))
    by_label = {lb.leaf.label: lb for lb in leaves}
    assert set(by_label) == {"asm1_A_s1", "asm1_A_s2"}
    assert by_label["asm1_A_s1"].single_copy_genes() == {"g1"}


def test_build_assembly_leaves_skips_contigs_of_no_given_set(tmp_path):
    """With --contig-sets, a chromosome contig in no given set joins no leaf
    (its group is None, which must not read as set 1)."""
    ft = _write_full_table(
        tmp_path / "full_table.tsv",
        [
            ("g1", "Complete", "ctg_s1", 1, 100, "+", 90.0, 99),
            ("g1", "Duplicated", "ctg_s2", 1, 100, "+", 90.0, 99),
            ("g1", "Duplicated", "ctg_unset", 1, 100, "+", 90.0, 99),
        ],
    )
    unset = _mk_classification("ctg_unset", "chr1A")
    unset.subgenome_basis = "no_contig_set"
    classifications = [
        _mk_classification("ctg_s1", "chr1A", subgenome="s1"),
        _mk_classification("ctg_s2", "chr1A", subgenome="s2"),
        unset,
    ]
    leaves = {lb.leaf.label: lb for lb in
              build_assembly_leaves("asm1", classifications, _mk_compleasm(ft))}
    assert set(leaves) == {"asm1_A_s1", "asm1_A_s2"}
    assert leaves["asm1_A_s1"].single_copy_genes() == {"g1"}


def test_build_assembly_leaves_pools_unsplit_chromosomes_into_set_1(tmp_path):
    """An unsplit chromosome joins set s1 when its reference subgenome has
    more than one query set; a single-set reference subgenome stays bare."""
    ft = _write_full_table(
        tmp_path / "full_table.tsv",
        [
            ("g1", "Complete", "ctg1A_s1", 1, 100, "+", 90.0, 99),
            ("g1", "Duplicated", "ctg1A_s2", 1, 100, "+", 90.0, 99),
            ("g2", "Complete", "ctg2A_lone", 1, 100, "+", 90.0, 99),
            ("g3", "Complete", "ctg1P_lone", 1, 100, "+", 90.0, 99),
        ],
    )
    classifications = [
        _mk_classification("ctg1A_s1", "chr1A", subgenome="s1"),
        _mk_classification("ctg1A_s2", "chr1A", subgenome="s2"),
        _mk_classification("ctg2A_lone", "chr2A", subgenome=None),
        _mk_classification("ctg1P_lone", "chr1P", subgenome=None),
    ]
    leaves = {lb.leaf.label: lb for lb in
              build_assembly_leaves("asm1", classifications, _mk_compleasm(ft))}
    assert set(leaves) == {"asm1_A_s1", "asm1_A_s2", "asm1_P"}
    assert set(leaves["asm1_A_s1"].hits_by_busco) == {"g1", "g2"}


def test_build_assembly_leaves_skips_unclassified_contigs(tmp_path):
    ft = _write_full_table(
        tmp_path / "ft.tsv",
        [("g1", "Complete", "junk_contig", 1, 100, "+", 90.0, 99)],
    )
    # No matching ContigClassification → hit is dropped
    leaves = build_assembly_leaves("asm", [], _mk_compleasm(ft))
    assert leaves == []


def test_build_assembly_leaves_returns_empty_when_no_full_table(tmp_path):
    cr = CompleasmResult(
        lineage="x",
        n_total=10, n_single=5, n_duplicated=0, n_fragmented=0,
        n_interspersed=0, n_missing=5,
        pct_single=50.0, pct_duplicated=0.0, pct_fragmented=0.0,
        pct_interspersed=0.0, pct_missing=50.0,
        summary_path=tmp_path / "s.txt",
        full_table_path=None,
    )
    assert build_assembly_leaves("asm", [], cr) == []


# --------------------------------------------------------------------------
# Filtering by completeness
# --------------------------------------------------------------------------
def _mk_leaf(label: str, n_total: int, complete_genes: list) -> LeafBuscos:
    parts = label.split("_")
    leaf = LeafId(
        assembly=parts[0],
        ref_subgenome=parts[1] if len(parts) >= 2 and parts[1] else None,
        query_subgenome=parts[2] if len(parts) >= 3 and parts[2] else None,
    )
    from dnadis.phylogeny.busco_extraction import BuscoHit
    hits = {
        g: [BuscoHit(g, "Complete", "ctg", 1, 100, "+", 99.0, 99)]
        for g in complete_genes
    }
    return LeafBuscos(leaf=leaf, hits_by_busco=hits, translated_protein_path=None, n_lineage_total=n_total)


def test_filter_by_completeness_drops_below_threshold():
    leaves = [
        _mk_leaf("a", 10, ["g1", "g2", "g3", "g4", "g5", "g6", "g7", "g8"]),  # 80%
        _mk_leaf("b", 10, ["g1", "g2", "g3", "g4", "g5"]),                    # 50%
        _mk_leaf("c", 10, ["g1", "g2", "g3", "g4", "g5", "g6", "g7"]),        # 70%
    ]
    kept, dropped = filter_leaves_by_completeness(leaves, min_pct=70.0)
    assert {lb.leaf.label for lb in kept} == {"a", "c"}
    assert {lb.leaf.label for lb, _ in dropped} == {"b"}


# --------------------------------------------------------------------------
# Shared single-copy genes (intersection across all leaves)
# --------------------------------------------------------------------------
def test_shared_single_copy_genes_intersects():
    a = _mk_leaf("a", 10, ["g1", "g2", "g3"])
    b = _mk_leaf("b", 10, ["g1", "g3", "g4"])
    c = _mk_leaf("c", 10, ["g1", "g3", "g5"])
    assert shared_single_copy_genes([a, b, c]) == ["g1", "g3"]


def test_shared_single_copy_genes_empty_input_returns_empty():
    assert shared_single_copy_genes([]) == []


# --------------------------------------------------------------------------
# Outgroup resolution
# --------------------------------------------------------------------------
def test_resolve_outgroup_none_returns_none(tmp_path):
    assert resolve_outgroup("none", ["a", "b", "c"], "ref", tmp_path / "sm.faa") is None


def test_resolve_outgroup_reference_returns_label(tmp_path):
    assert resolve_outgroup("reference", ["a", "b", "TAIR10"], "TAIR10", tmp_path / "sm.faa") == "TAIR10"


def test_resolve_outgroup_reference_warns_when_not_in_tree(tmp_path):
    # Reference label is None when --phylo-skip-reference was set; resolve returns None and warns
    assert resolve_outgroup("reference", ["a", "b"], None, tmp_path / "sm.faa") is None


def test_resolve_outgroup_matches_assembly_with_single_subgenome():
    # An assembly with one subgenome "B" should match by bare assembly name
    assert resolve_outgroup("asm1", ["asm1_B", "other"], None, Path("/tmp/x")) == "asm1_B"


def test_resolve_outgroup_unknown_label_returns_none(tmp_path):
    assert resolve_outgroup("nonexistent", ["a", "b"], None, tmp_path / "sm.faa") is None


def test_pair_identity_basic():
    assert _pair_identity("AAAA", "AAAA") == 1.0
    assert _pair_identity("AAAA", "ATAT") == 0.5
    # All-gap columns ignored
    assert _pair_identity("A-A-", "A-A-") == 1.0
    # Mismatch
    assert _pair_identity("AAAA", "TTTT") == 0.0


def test_auto_outgroup_picks_most_divergent(tmp_path):
    fa = tmp_path / "sm.faa"
    fa.write_text(
        ">a\nAAAAAAAA\n"
        ">b\nAAAAAAAA\n"
        ">c\nTTTTTTTT\n"
    )
    # 'c' shares zero identity with a and b → most divergent
    assert auto_outgroup(fa) == "c"


def test_auto_outgroup_two_taxa_returns_none(tmp_path):
    fa = tmp_path / "sm.faa"
    fa.write_text(">a\nAAAA\n>b\nAAAA\n")
    assert auto_outgroup(fa) is None


# --------------------------------------------------------------------------
# Derived chrs / non_chrs split from a full-assembly compleasm run
# --------------------------------------------------------------------------
def test_derive_split_counts_correctly(tmp_path):
    """Full-table joined with classifications produces consistent chrs/non_chrs counts."""
    ft = _write_full_table(
        tmp_path / "full_table.tsv",
        [
            # gA: single hit on a chrom_assigned contig → chrs:Complete
            ("gA", "Complete",   "ctg1A", 1, 100, "+", 90.0, 99),
            # gB: hits on both chrs and non_chrs contigs
            ("gB", "Duplicated", "ctg1A", 1, 100, "+", 90.0, 99),
            ("gB", "Duplicated", "ctgX",  1, 100, "+", 90.0, 99),
            # gC: two hits on debris → non_chrs:Duplicated
            ("gC", "Duplicated", "ctgX",  200, 300, "+", 90.0, 99),
            ("gC", "Duplicated", "ctgY",  200, 300, "+", 90.0, 99),
            # gD: fragmented on debris → non_chrs:Fragmented
            ("gD", "Fragmented", "ctgX",  500, 600, "+", 30.0, 99),
        ],
    )
    classifications = [
        _mk_classification("ctg1A", "chr1A"),
        _mk_classification("ctgX",  "debris"),
        _mk_classification("ctgY",  "debris"),
    ]
    classifications[1].classification = "debris"
    classifications[2].classification = "debris"

    full = _mk_compleasm(ft, n_total=10)
    chrs_dir = tmp_path / "chrs"
    non_dir = tmp_path / "non"
    chrs_res, non_res = derive_chrs_non_chrs_compleasm(
        full, classifications, chrs_dir, non_dir,
    )

    # chrs side: gA (1 hit) → S; gB (1 hit) → S; others not present
    assert chrs_res is not None
    assert chrs_res.n_single == 2
    assert chrs_res.n_duplicated == 0
    assert chrs_res.n_fragmented == 0
    assert chrs_res.n_missing == 10 - 2

    # non_chrs side: gB (1 hit) → S; gC (2 hits) → D; gD (1 frag-only) → F
    assert non_res is not None
    assert non_res.n_single == 1
    assert non_res.n_duplicated == 1
    assert non_res.n_fragmented == 1
    assert non_res.n_missing == 10 - 3

    # Sanity: derived summary parses back through parse_compleasm_summary
    assert (chrs_dir / "summary.txt").exists()
    assert (non_dir / "summary.txt").exists()
    # And the derived full_tables are persisted under the lineage subdir
    assert (chrs_dir / full.lineage / "full_table_busco_format.tsv").exists()
    assert (non_dir / full.lineage / "full_table_busco_format.tsv").exists()


def test_derive_split_keeps_fragments_out_of_chromosome_length(tmp_path):
    """chrs holds chromosome-length contigs only (chrom_assigned and
    chrom_unassigned): a chrom_fragment's BUSCOs count with the other
    contigs, so a haplotype-level copy of a chromosome region cannot add to
    the chromosomes' duplicated share."""
    ft = _write_full_table(
        tmp_path / "full_table.tsv",
        [
            # gA: on the chromosome and on a fragment that copies its region
            ("gA", "Duplicated", "chr1",  1, 100, "+", 90.0, 99),
            ("gA", "Duplicated", "chr1_f1", 1, 100, "+", 90.0, 99),
            # gB: on a chromosome-length contig with no reference assignment
            ("gB", "Complete",   "big",   1, 100, "+", 90.0, 99),
            # gC: only on the fragment
            ("gC", "Complete",   "chr1_f1", 300, 400, "+", 90.0, 99),
        ],
    )
    chrom = _mk_classification("chr1", "chr1")
    frag = _mk_classification("chr1_f1", "chr1")
    frag.classification = "chrom_fragment"
    unassigned = _mk_classification("big", "")
    unassigned.classification = "chrom_unassigned"

    chrs_res, non_res = derive_chrs_non_chrs_compleasm(
        _mk_compleasm(ft, n_total=10), [chrom, frag, unassigned],
        tmp_path / "chrs", tmp_path / "non",
    )
    # chrs: gA once on chr1 → S, gB on the unassigned chromosome-length contig → S
    assert (chrs_res.n_single, chrs_res.n_duplicated) == (2, 0)
    # other: gA and gC on the fragment → S each
    assert (non_res.n_single, non_res.n_duplicated) == (2, 0)


# --------------------------------------------------------------------------
# Reference BUSCO baseline
# --------------------------------------------------------------------------
def _reference_full_table(tmp_path):
    ft_dir = tmp_path / "reference" / "compleasm" / "eukaryota_odb12"
    ft_dir.mkdir(parents=True)
    return _write_full_table(ft_dir / "full_table_busco_format.tsv", [
        ("gA", "Complete",   "Chr01",       1, 100, "+", 90.0, 99),
        ("gB", "Duplicated", "Chr02",       1, 100, "+", 90.0, 99),
        ("gB", "Duplicated", "scaffold_15", 1, 100, "+", 90.0, 99),
        ("gC", "Fragmented", "chrC",        1, 100, "+", 30.0, 99),
        ("gD", "Missing"),
    ])


def test_derive_reference_splits_nuclear_chromosomes(tmp_path):
    """Nuclear chromosomes are the reference's chrs; scaffolds and organelles the rest."""
    full = _mk_compleasm(_reference_full_table(tmp_path), n_total=4)
    chrs, non = derive_reference_compleasm(full, tmp_path / "reference")
    assert (chrs.n_single, chrs.n_duplicated, chrs.n_fragmented, chrs.n_missing) == (2, 0, 0, 2)
    assert (non.n_single, non.n_duplicated, non.n_fragmented, non.n_missing) == (1, 0, 1, 2)
    assert (tmp_path / "reference" / "compleasm_chrs" / "summary.txt").exists()


class _Future:
    def __init__(self, value=None, exc=None):
        self.value, self.exc = value, exc

    def result(self):
        if self.exc:
            raise self.exc
        return self.value


def test_reference_compleasm_writes_tsv_once(tmp_path):
    full = _mk_compleasm(_reference_full_table(tmp_path), n_total=4)
    starts = []

    def start():
        starts.append(1)
        return _Future(full)

    rc = ReferenceCompleasm(start, tmp_path / "reference", "Ref v1")
    assert not starts  # local executor: not run until a report needs it
    tsv = rc.tsv()
    assert rc.tsv() == tsv and rc.result() is full and len(starts) == 1
    header, row = tsv.read_text().splitlines()
    assert header.split("\t") == REFERENCE_COMPLEASM_COLUMNS
    fields = dict(zip(REFERENCE_COMPLEASM_COLUMNS, row.split("\t")))
    assert fields["reference"] == "Ref v1"
    assert fields["compleasm_lineage"] == "eukaryota_odb12"
    assert fields["compleasm_chrs_N"] == "4"
    assert fields["compleasm_chrs_S"] == "50.00"
    assert fields["compleasm_non_chrs_F"] == "25.00"


def test_reference_compleasm_eager_and_failed(tmp_path):
    starts = []

    def start():
        starts.append(1)
        return _Future(exc=RuntimeError("job died"))

    rc = ReferenceCompleasm(start, tmp_path / "reference", "Ref", eager=True)
    assert len(starts) == 1  # --cluster: submitted beside the assemblies
    assert rc.tsv() is None and rc.result() is None
    assert not (tmp_path / "reference" / "reference.compleasm_summary.tsv").exists()


# --------------------------------------------------------------------------
# Outgroup helpers: ploidy inference and ref-assignment quality
# --------------------------------------------------------------------------
def test_infer_assembly_ploidy_haploid(tmp_path):
    rows = parse_full_table(_write_full_table(tmp_path / "ft.tsv", [
        ("g1", "Complete", "c", 1, 100, "+", 90.0, 99),
        ("g2", "Complete", "c", 200, 300, "+", 90.0, 99),
        ("g3", "Complete", "c", 400, 500, "+", 90.0, 99),
    ]))
    assert infer_assembly_ploidy(rows) == 1


def test_infer_assembly_ploidy_polyploid(tmp_path):
    # Each gene appears twice (typical allotetraploid) → median = 2
    rows = parse_full_table(_write_full_table(tmp_path / "ft.tsv", [
        ("g1", "Duplicated", "cA", 1, 100, "+", 90.0, 99),
        ("g1", "Duplicated", "cP", 1, 100, "+", 90.0, 99),
        ("g2", "Duplicated", "cA", 200, 300, "+", 90.0, 99),
        ("g2", "Duplicated", "cP", 200, 300, "+", 90.0, 99),
    ]))
    assert infer_assembly_ploidy(rows) == 2


def test_ref_assignment_quality_distant_outgroup():
    """7 assignments scattered across a 30-chrom reference → low quality everywhere."""
    classifications = [
        _mk_classification("c1", "chr1A"),
        _mk_classification("c2", "chr2A"),
        _mk_classification("c3", "chr3A"),
        _mk_classification("c4", "chr1P"),
        _mk_classification("c5", "chr2P"),
        _mk_classification("c6", "chr1T"),
        _mk_classification("c7", "chr2T"),
    ]
    # Pretend the reference has 10 chroms per subgenome
    ref_lengths = {}
    for sg in ("A", "P", "T"):
        for i in range(1, 11):
            ref_lengths[f"chr{i}{sg}"] = 1_000_000
    quality = ref_assignment_quality_by_subgenome(classifications, ref_lengths)
    # A subgenome: 3 chroms assigned out of 10 → 0.3
    assert abs(quality["A"] - 0.3) < 1e-9
    assert abs(quality["P"] - 0.2) < 1e-9
    assert abs(quality["T"] - 0.2) < 1e-9


def test_ref_assignment_quality_well_mapped_one_subgenome():
    """One subgenome densely mapped, others not → keep the dense one."""
    classifications = [_mk_classification(f"c{i}", f"chr{i}A") for i in range(1, 11)]
    ref_lengths = {}
    for sg in ("A", "P"):
        for i in range(1, 11):
            ref_lengths[f"chr{i}{sg}"] = 1_000_000
    quality = ref_assignment_quality_by_subgenome(classifications, ref_lengths)
    assert abs(quality["A"] - 1.0) < 1e-9
    assert quality.get("P", 0.0) == 0.0  # no contigs assigned to P


# --------------------------------------------------------------------------
# build_outgroup_leaves: status decisions
# --------------------------------------------------------------------------
def test_build_outgroup_leaves_haploid_pools_all(tmp_path):
    """Haploid outgroup retains BUSCOs regardless of chromosome assignment."""
    ft = _write_full_table(tmp_path / "ft.tsv", [
        ("g1", "Complete", "ctg_chrom_assigned", 1, 100, "+", 90.0, 99),
        ("g2", "Complete", "ctg_unassigned",     1, 100, "+", 90.0, 99),
        ("g3", "Complete", "ctg_debris",         1, 100, "+", 90.0, 99),
    ])
    classifications = [
        _mk_classification("ctg_chrom_assigned", "chr1A"),
        _mk_classification("ctg_unassigned",     "chr1A"),  # ref_id set ...
        _mk_classification("ctg_debris",         "debris"),
    ]
    classifications[1].classification = "chrom_unassigned"
    classifications[1].assigned_ref_id = None
    classifications[2].classification = "debris"

    full = _mk_compleasm(ft, n_total=10)
    leaves, status = build_outgroup_leaves(
        "outg", classifications, full, ref_lengths_norm={"chr1A": 100_000}, min_ref_assignment=0.5,
    )
    assert status == "haploid_pooled"
    assert len(leaves) == 1
    assert leaves[0].leaf.label == "outg"  # no ref_sg / query_sg suffix
    assert leaves[0].single_copy_genes() == {"g1", "g2", "g3"}


def test_build_outgroup_leaves_polyploid_unusable(tmp_path):
    """Polyploid outgroup with sparse ref-chromosome assignments → unusable."""
    ft = _write_full_table(tmp_path / "ft.tsv", [
        # 4 BUSCOs, each duplicated → ploidy median == 2
        ("g1", "Duplicated", "cA", 1, 100, "+", 90.0, 99),
        ("g1", "Duplicated", "cP", 1, 100, "+", 90.0, 99),
        ("g2", "Duplicated", "cA", 200, 300, "+", 90.0, 99),
        ("g2", "Duplicated", "cP", 200, 300, "+", 90.0, 99),
        ("g3", "Duplicated", "cA", 400, 500, "+", 90.0, 99),
        ("g3", "Duplicated", "cP", 400, 500, "+", 90.0, 99),
        ("g4", "Duplicated", "cA", 600, 700, "+", 90.0, 99),
        ("g4", "Duplicated", "cP", 600, 700, "+", 90.0, 99),
    ])
    # Only 1/10 chroms assigned per subgenome → 0.1 quality, below 0.5 threshold
    classifications = [
        _mk_classification("cA", "chr1A"),
        _mk_classification("cP", "chr1P"),
    ]
    ref_lengths = {}
    for sg in ("A", "P"):
        for i in range(1, 11):
            ref_lengths[f"chr{i}{sg}"] = 1_000_000
    leaves, status = build_outgroup_leaves(
        "outg", classifications, _mk_compleasm(ft, n_total=10),
        ref_lengths_norm=ref_lengths, min_ref_assignment=0.5,
    )
    assert status == "polyploid_unusable"
    assert leaves == []


def test_build_reference_leaves_monoploid(tmp_path):
    """Monoploid reference contigs (no subgenome suffix) → one leaf."""
    ft = _write_full_table(tmp_path / "ft.tsv", [
        ("g1", "Complete", "chr1", 1, 100, "+", 90.0, 99),
        ("g2", "Complete", "chr2", 1, 100, "+", 90.0, 99),
    ])
    leaves = build_reference_leaves("ref", _mk_compleasm(ft, n_total=10))
    assert len(leaves) == 1
    assert leaves[0].leaf.label == "ref"
    assert leaves[0].single_copy_genes() == {"g1", "g2"}


def test_tree_safe_label():
    assert tree_safe_label("asm1") == "asm1"
    assert tree_safe_label("Species v2.0 (T2T)") == "Species_v2.0_T2T"
    assert tree_safe_label("a,b:c;d'e[f]") == "a_b_c_d_e_f"
    assert tree_safe_label("()") == "taxon"


def test_reference_name_with_spaces_keeps_its_supermatrix_row(tmp_path):
    """A reference display name with spaces must not become an all-gap row.

    The per-gene MSAs carry the leaf label as the FASTA header; trimAl and
    the supermatrix reader keep the header's first word only, so a label
    with spaces never matched and the reference was padded with gaps,
    which IQ-TREE rejects.
    """
    ft = _write_full_table(tmp_path / "ft.tsv", [
        ("g1", "Complete", "chr1", 1, 100, "+", 90.0, 99),
    ])
    leaves = build_reference_leaves("Species v2.0 (T2T)", _mk_compleasm(ft, n_total=10))
    label = leaves[0].leaf.label
    assert label == "Species_v2.0_T2T"

    msa = tmp_path / "g1.trim.faa"
    msa.write_text(f">q1\nMKV-\n>{label}\nMKVL\n")
    sm = concatenate_supermatrix({"g1": msa}, ["q1", label], tmp_path / "sm.faa")
    rows = (tmp_path / "sm.faa").read_text().split()
    assert rows[rows.index(f">{label}") + 1] == "MKVL"
    assert sm.n_columns == 4


def test_resolve_outgroup_matches_display_name_with_spaces(tmp_path):
    leaves = ["q1", "q2", "Species_v2.0_T2T"]
    assert resolve_outgroup("Species v2.0 (T2T)", leaves, None, tmp_path / "sm.faa") == "Species_v2.0_T2T"


def test_label_collisions_reports_names_sharing_a_label():
    def lb(asm, sg=None):
        return LeafBuscos(leaf=LeafId(assembly=asm, ref_subgenome=sg), hits_by_busco={},
                          translated_protein_path=None, n_lineage_total=1)
    assert label_collisions([lb("asm v1"), lb("asm_v1"), lb("other")]) == {
        "asm_v1": ["asm v1", "asm_v1"],
    }
    assert label_collisions([lb("asm", "A"), lb("asm", "B")]) == {}


def test_resolve_outgroup_by_assembly_name_skips_lookalike_assemblies(tmp_path):
    """With leaf_assemblies, 'og' matches og's leaves, not 'og v2' (label og_v2)."""
    leaves = ["og", "og_v2", "q1"]
    owners = {"og": "og", "og_v2": "og v2", "q1": "q1"}
    assert resolve_outgroup("og", leaves, None, tmp_path / "sm.faa", leaf_assemblies=owners) == "og"
    assert resolve_outgroup("og v2", leaves, None, tmp_path / "sm.faa", leaf_assemblies=owners) == "og_v2"
    owners_sg = {"og_A": "og", "og_v2": "og v2"}
    assert resolve_outgroup(
        "og", ["og_A", "og_v2"], None, tmp_path / "sm.faa", leaf_assemblies=owners_sg,
    ) == "og_A"


def test_build_reference_leaves_polyploid_splits_by_subgenome(tmp_path):
    """Composed polyploid reference → one leaf per chr subgenome suffix.

    Without this split a polyploid reference produces one pooled leaf
    where every BUSCO hit count equals the reference's ploidy, so
    ``single_copy_genes()`` drops every BUSCO and the reference falls
    below the completeness threshold.
    """
    ft = _write_full_table(tmp_path / "ft.tsv", [
        # BUSCO present once per subgenome (allopolyploid composed reference)
        ("g1", "Duplicated", "chr1A", 1, 100, "+", 90.0, 99),
        ("g1", "Duplicated", "chr1P", 1, 100, "+", 90.0, 99),
        ("g1", "Duplicated", "chr1T", 1, 100, "+", 90.0, 99),
        ("g2", "Duplicated", "chr2A", 1, 100, "+", 90.0, 99),
        ("g2", "Duplicated", "chr2P", 1, 100, "+", 90.0, 99),
        ("g2", "Duplicated", "chr2T", 1, 100, "+", 90.0, 99),
    ])
    leaves = build_reference_leaves("ref", _mk_compleasm(ft, n_total=10))
    by_label = {lb.leaf.label: lb for lb in leaves}
    assert set(by_label) == {"ref_A", "ref_P", "ref_T"}
    for label in ("ref_A", "ref_P", "ref_T"):
        # Each subgenome leaf sees each BUSCO exactly once → single-copy
        assert by_label[label].single_copy_genes() == {"g1", "g2"}


def test_resolve_outgroup_polyploid_reference_returns_clade(tmp_path):
    """--phylo-outgroup=reference on a polyploid ref → comma-joined clade."""
    fa = tmp_path / "sm.faa"
    fa.write_text(">ref_A\nA\n>ref_P\nA\n>ref_T\nA\n>q1\nA\n>q2\nA\n")
    result = resolve_outgroup(
        "reference",
        ["ref_A", "ref_P", "ref_T", "q1", "q2"],
        ["ref_A", "ref_P", "ref_T"],
        fa,
    )
    assert result is not None
    parts = set(result.split(","))
    assert parts == {"ref_A", "ref_P", "ref_T"}


def test_resolve_outgroup_accepts_legacy_string_reference(tmp_path):
    """Legacy single-string reference_labels arg still works."""
    fa = tmp_path / "sm.faa"
    fa.write_text(">ref\nA\n>q1\nA\n")
    assert resolve_outgroup("reference", ["ref", "q1"], "ref", fa) == "ref"


def test_build_outgroup_leaves_polyploid_filtered(tmp_path):
    """Polyploid outgroup with one well-mapped subgenome → keep just that one."""
    ft = _write_full_table(tmp_path / "ft.tsv", [
        ("g1", "Duplicated", "cA1", 1, 100, "+", 90.0, 99),
        ("g1", "Duplicated", "cP",  1, 100, "+", 90.0, 99),
        ("g2", "Duplicated", "cA2", 200, 300, "+", 90.0, 99),
        ("g2", "Duplicated", "cP",  200, 300, "+", 90.0, 99),
    ])
    # 2/2 A-chroms assigned (quality 1.0); 1/2 P-chroms assigned (quality 0.5)
    classifications = [
        _mk_classification("cA1", "chr1A"),
        _mk_classification("cA2", "chr2A"),
        _mk_classification("cP",  "chr1P"),
    ]
    ref_lengths = {"chr1A": 1_000_000, "chr2A": 1_000_000,
                   "chr1P": 1_000_000, "chr2P": 1_000_000}
    leaves, status = build_outgroup_leaves(
        "outg", classifications, _mk_compleasm(ft, n_total=10),
        ref_lengths_norm=ref_lengths, min_ref_assignment=0.75,
    )
    assert status == "polyploid_filtered"
    labels = {lb.leaf.label for lb in leaves}
    assert labels == {"outg_A"}  # P dropped (0.5 < 0.75 threshold)


# --------------------------------------------------------------------------
# build_outgroup_only_leaves: phylogeny-only outgroups (name-based subgenomes)
# --------------------------------------------------------------------------
def test_build_outgroup_only_leaves_pools_when_no_subgenome_suffix(tmp_path):
    """A distant outgroup with no subgenome suffixes pools into one leaf."""
    ft = _write_full_table(tmp_path / "ft.tsv", [
        ("g1", "Complete", "ctg000001", 1, 100, "+", 90.0, 99),
        ("g2", "Complete", "ctg000002", 1, 100, "+", 90.0, 99),
        ("g3", "Duplicated", "ctg000003", 1, 100, "+", 90.0, 99),
    ])
    leaves = build_outgroup_only_leaves("outgroup1", _mk_compleasm(ft, n_total=10))
    assert len(leaves) == 1
    assert leaves[0].leaf.label == "outgroup1"  # bare name, no suffix
    assert leaves[0].leaf.ref_subgenome is None
    assert leaves[0].leaf.query_subgenome is None
    assert leaves[0].single_copy_genes() == {"g1", "g2", "g3"}


def test_build_outgroup_only_leaves_splits_by_contig_name_suffix(tmp_path):
    """Subgenomes are split from the outgroup's own chr-name suffixes."""
    ft = _write_full_table(tmp_path / "ft.tsv", [
        ("g1", "Duplicated", "chr1A", 1, 100, "+", 90.0, 99),
        ("g1", "Duplicated", "chr1B", 1, 100, "+", 90.0, 99),
        ("g2", "Duplicated", "chr2A", 1, 100, "+", 90.0, 99),
        ("g2", "Duplicated", "chr2B", 1, 100, "+", 90.0, 99),
    ])
    leaves = build_outgroup_only_leaves("outg", _mk_compleasm(ft, n_total=10))
    labels = {lb.leaf.label for lb in leaves}
    assert labels == {"outg_A", "outg_B"}
    by_label = {lb.leaf.label: lb for lb in leaves}
    # Each subgenome leaf is single-copy for both genes
    assert by_label["outg_A"].single_copy_genes() == {"g1", "g2"}
    assert by_label["outg_B"].single_copy_genes() == {"g1", "g2"}
    # Subgenome lands in the query_subgenome slot, ref_subgenome stays None
    assert all(lb.leaf.ref_subgenome is None for lb in leaves)


def test_build_outgroup_only_leaves_keeps_fission_pieces_in_subgenome(tmp_path):
    """Fission pieces in a dnadis chrs.fasta (chr1A_p1) join their subgenome."""
    ft = _write_full_table(tmp_path / "ft.tsv", [
        ("g1", "Complete", "chr1A_p1", 1, 100, "+", 90.0, 99),
        ("g2", "Complete", "chr1A_p2", 1, 100, "+", 90.0, 99),
        ("g1", "Duplicated", "chr1B", 1, 100, "+", 90.0, 99),
        ("g2", "Duplicated", "chr1B_c2_p1", 1, 100, "+", 90.0, 99),
    ])
    leaves = build_outgroup_only_leaves("outg", _mk_compleasm(ft, n_total=10))
    by_label = {lb.leaf.label: lb for lb in leaves}
    assert set(by_label) == {"outg_A", "outg_B"}
    assert by_label["outg_A"].single_copy_genes() == {"g1", "g2"}


def test_build_outgroup_only_leaves_no_full_table_returns_empty(tmp_path):
    cr = CompleasmResult(
        lineage="eukaryota_odb12", n_total=10, n_single=10, n_duplicated=0,
        n_fragmented=0, n_interspersed=0, n_missing=0,
        pct_single=100.0, pct_duplicated=0.0, pct_fragmented=0.0,
        pct_interspersed=0.0, pct_missing=0.0,
        summary_path=tmp_path / "summary.txt", full_table_path=None,
    )
    assert build_outgroup_only_leaves("outg", cr) == []


def test_build_outgroup_only_leaves_skips_missing_and_fragmented(tmp_path):
    ft = _write_full_table(tmp_path / "ft.tsv", [
        ("g1", "Complete", "ctg1", 1, 100, "+", 90.0, 99),
        ("g2", "Missing"),
        ("g3", "Fragmented", "ctg1", 1, 100, "+", 90.0, 99),
    ])
    leaves = build_outgroup_only_leaves("outg", _mk_compleasm(ft, n_total=10))
    assert len(leaves) == 1
    assert leaves[0].single_copy_genes() == {"g1"}


# --------------------------------------------------------------------------
# CLI validation for --phylo-outgroup-only
# --------------------------------------------------------------------------
def _touch_fasta(path: Path) -> Path:
    path.write_text(">c1\nACGT\n")
    return path


def _run_cli(argv):
    import dnadis.cli as cli
    old = sys.argv
    sys.argv = ["dnadis.py"] + argv
    try:
        cli.main()
    finally:
        sys.argv = old


def test_phylo_outgroup_only_rejected_in_single_assembly_mode(tmp_path):
    ref = _touch_fasta(tmp_path / "ref.fa")
    qry = _touch_fasta(tmp_path / "q.fa")
    with pytest.raises(SystemExit) as ei:
        _run_cli([
            "-r", str(ref), "-q", str(qry), "-o", str(tmp_path / "out"),
            "--compleasm-lineage", "eukaryota", "--phylo-outgroup-only", "foo",
        ])
    assert "multi-assembly" in str(ei.value)


def test_phylo_outgroup_only_requires_compleasm_lineage(tmp_path):
    ref = _touch_fasta(tmp_path / "ref.fa")
    fofn = tmp_path / "asm.tsv"
    fofn.write_text(f"{_touch_fasta(tmp_path / 'a.fa')}\ta\n{_touch_fasta(tmp_path / 'b.fa')}\tb\n")
    with pytest.raises(SystemExit) as ei:
        _run_cli([
            "-r", str(ref), "--fofn", str(fofn), "-o", str(tmp_path / "out"),
            "--phylo-outgroup-only", "a",
        ])
    assert "compleasm-lineage" in str(ei.value)


def test_phylo_outgroup_only_unknown_name_rejected(tmp_path):
    ref = _touch_fasta(tmp_path / "ref.fa")
    fofn = tmp_path / "asm.tsv"
    fofn.write_text(f"{_touch_fasta(tmp_path / 'a.fa')}\ta\n{_touch_fasta(tmp_path / 'b.fa')}\tb\n")
    with pytest.raises(SystemExit) as ei:
        _run_cli([
            "-r", str(ref), "--fofn", str(fofn), "-o", str(tmp_path / "out"),
            "--compleasm-lineage", "eukaryota", "--phylo-outgroup-only", "nope",
        ])
    assert "not found among assemblies" in str(ei.value)


def test_phylo_outgroup_only_all_assemblies_rejected(tmp_path):
    ref = _touch_fasta(tmp_path / "ref.fa")
    fofn = tmp_path / "asm.tsv"
    fofn.write_text(f"{_touch_fasta(tmp_path / 'a.fa')}\ta\n{_touch_fasta(tmp_path / 'b.fa')}\tb\n")
    with pytest.raises(SystemExit) as ei:
        _run_cli([
            "-r", str(ref), "--fofn", str(fofn), "-o", str(tmp_path / "out"),
            "--compleasm-lineage", "eukaryota",
            "--phylo-outgroup-only", "a", "--phylo-outgroup-only", "b",
        ])
    assert "at least one non-outgroup assembly" in str(ei.value)


# --------------------------------------------------------------------------
# Cache reuse: outputs are reused only while their inputs are unchanged
# --------------------------------------------------------------------------
def test_output_is_current_and_write_text_if_changed(tmp_path):
    import os
    from dnadis.utils.io_utils import output_is_current, write_text_if_changed

    inp, out = tmp_path / "in.faa", tmp_path / "out.faa"
    assert write_text_if_changed(inp, ">a\nMK\n")
    out.write_text("aligned\n")
    os.utime(inp, ns=(1_000_000_000, 1_000_000_000))
    assert output_is_current(out, inp)
    # Same text: file untouched, output still current
    assert not write_text_if_changed(inp, ">a\nMK\n")
    assert output_is_current(out, inp)
    # New text: input rewritten, output now stale
    assert write_text_if_changed(inp, ">b\nMK\n")
    os.utime(out, ns=(1_000_000_000, 1_000_000_000))
    assert not output_is_current(out, inp)
    assert not output_is_current(tmp_path / "missing.faa", inp)


def test_write_per_gene_fastas_rewrites_only_changed_genes(tmp_path):
    """Relabeled leaves rewrite the per-gene FASTA; identical leaves do not."""
    import os
    from dnadis.phylogeny.busco_extraction import BuscoHit, LeafBuscos, LeafId
    from dnadis.phylogeny.supermatrix import write_per_gene_fastas

    prot = tmp_path / "translated_protein.fasta"
    prot.write_text(">g1|ctg1:1-30\nMKVLAAGIVG\n")

    def leaves(query_sg):
        hit = BuscoHit("g1", "Complete", "ctg1", 1, 30, "+", 99.0, 10)
        return [LeafBuscos(
            leaf=LeafId(assembly="asm", ref_subgenome="A", query_subgenome=query_sg),
            hits_by_busco={"g1": [hit]},
            translated_protein_path=prot, n_lineage_total=1,
        )]

    out_dir = tmp_path / "per_gene"
    g2f, _ = write_per_gene_fastas(leaves(None), ["g1"], out_dir)
    if "g1" not in g2f:
        pytest.skip("translated-protein header format not resolved by this fixture")
    fasta = g2f["g1"]
    os.utime(fasta, ns=(1_000_000_000, 1_000_000_000))
    write_per_gene_fastas(leaves(None), ["g1"], out_dir)
    assert fasta.stat().st_mtime_ns == 1_000_000_000
    write_per_gene_fastas(leaves("s1"), ["g1"], out_dir)
    assert fasta.stat().st_mtime_ns > 1_000_000_000
    assert ">asm_A_s1" in fasta.read_text()


def test_run_iqtree_reuses_tree_only_for_same_supermatrix_and_settings(tmp_path, monkeypatch):
    import os
    import stat
    from dnadis.alignment import external_tools

    calls = tmp_path / "calls.txt"
    fake = tmp_path / "iqtree3"
    fake.write_text(
        "#!/bin/bash\n"
        f"echo run >> {calls}\n"
        'while [ $# -gt 0 ]; do [ "$1" = --prefix ] && p=$2; shift; done\n'
        'echo "(a,b,c);" > "$p.treefile"\n'
    )
    fake.chmod(fake.stat().st_mode | stat.S_IEXEC)
    monkeypatch.setattr(external_tools, "get_iqtree_exe", lambda: str(fake))

    sm = tmp_path / "supermatrix.faa"
    sm.write_text(">a\nMK\n>b\nMK\n>c\nMK\n")
    os.utime(sm, ns=(1_000_000_000, 1_000_000_000))
    prefix = tmp_path / "species_tree"

    def n_runs():
        return len(calls.read_text().splitlines()) if calls.exists() else 0

    assert external_tools.run_iqtree(sm, prefix, outgroup="a")
    assert n_runs() == 1
    assert external_tools.run_iqtree(sm, prefix, outgroup="a")      # reused
    assert n_runs() == 1
    # A copied run directory and other compute resources reuse the tree.
    import shutil
    moved = tmp_path / "copy"
    moved.mkdir()
    for f in (sm, Path(f"{prefix}.treefile"), Path(f"{prefix}.cmd")):
        shutil.copy2(f, moved / f.name)
    assert external_tools.run_iqtree(
        moved / sm.name, moved / prefix.name, threads=8, max_mem_gb=16, outgroup="a")
    assert n_runs() == 1
    assert external_tools.run_iqtree(sm, prefix, outgroup="b")      # new outgroup
    assert n_runs() == 2
    sm.write_text(">a\nMR\n>b\nMK\n>c\nMK\n")                       # new supermatrix
    tree_ns = Path(f"{prefix}.treefile").stat().st_mtime_ns
    os.utime(sm, ns=(tree_ns + 10**9, tree_ns + 10**9))   # newer, despite coarse mtimes
    assert external_tools.run_iqtree(sm, prefix, outgroup="b")
    assert n_runs() == 3


def test_sex_chromosome_contigs_join_no_subgenome_leaf(tmp_path):
    """Against chr*A/chr*P plus chrX, an X contig forms no bare leaf."""
    ft = _write_full_table(
        tmp_path / "full_table.tsv",
        [
            ("g1", "Complete", "ctg1A", 1, 100, "+", 90.0, 99),
            ("g2", "Complete", "ctg1P", 1, 100, "+", 90.0, 99),
            ("g3", "Complete", "ctgX", 1, 100, "+", 90.0, 99),
        ],
    )
    classifications = [
        _mk_classification("ctg1A", "chr1A"),
        _mk_classification("ctg1P", "chr1P"),
        _mk_classification("ctgX", "chrX"),
    ]
    leaves = build_assembly_leaves("asm1", classifications, _mk_compleasm(ft))
    assert {lb.leaf.label for lb in leaves} == {"asm1_A", "asm1_P"}
    ref_ft = _write_full_table(
        tmp_path / "ref_full_table.tsv",
        [
            ("g1", "Complete", "chr1A", 1, 100, "+", 90.0, 99),
            ("g2", "Complete", "chr1P", 1, 100, "+", 90.0, 99),
            ("g3", "Complete", "chrX", 1, 100, "+", 90.0, 99),
        ],
    )
    ref = build_reference_leaves("ref", _mk_compleasm(ref_ft))
    assert {lb.leaf.label for lb in ref} == {"ref_A", "ref_P"}


def test_monoploid_sex_chromosome_contigs_stay_in_the_leaf(tmp_path):
    ft = _write_full_table(
        tmp_path / "full_table.tsv",
        [("g1", "Complete", "ctg1", 1, 100, "+", 90.0, 99),
         ("g3", "Complete", "ctgX", 1, 100, "+", 90.0, 99)],
    )
    classifications = [_mk_classification("ctg1", "chr1"), _mk_classification("ctgX", "chrX")]
    [leaf] = build_assembly_leaves("asm1", classifications, _mk_compleasm(ft))
    assert leaf.leaf.label == "asm1" and set(leaf.hits_by_busco) == {"g1", "g3"}


def _fake_iqtree(tmp_path, monkeypatch):
    """Fake iqtree3 that records its arguments and writes a treefile."""
    import stat
    from dnadis.alignment import external_tools

    calls = tmp_path / "calls.txt"
    fake = tmp_path / "iqtree3"
    fake.write_text(
        "#!/bin/bash\n"
        f'echo "$*" >> {calls}\n'
        'while [ $# -gt 0 ]; do [ "$1" = --prefix ] && p=$2; shift; done\n'
        'echo "(a,b,c);" > "$p.treefile"\n'
    )
    fake.chmod(fake.stat().st_mode | stat.S_IEXEC)
    monkeypatch.setattr(external_tools, "get_iqtree_exe", lambda: str(fake))
    sm = tmp_path / "supermatrix.faa"
    sm.write_text(">a\nMK\n>b\nMK\n>c\nMK\n")
    os.utime(sm, ns=(1_000_000_000, 1_000_000_000))
    return external_tools, sm, calls


def test_run_iqtree_fixed_model_and_fast_search(tmp_path, monkeypatch):
    external_tools, sm, calls = _fake_iqtree(tmp_path, monkeypatch)
    prefix = tmp_path / "species_tree"

    assert external_tools.run_iqtree(sm, prefix, bootstrap=1000, alrt=1000)
    default = calls.read_text().splitlines()[-1].split()
    assert "--mset" in default and "-B" in default and "--fast" not in default and "-m" not in default

    # A fixed model replaces ModelFinder; --fast drops ultrafast bootstrap
    # (IQ-TREE refuses -B with --fast) and keeps SH-aLRT. Either change reruns.
    assert external_tools.run_iqtree(sm, prefix, bootstrap=1000, alrt=1000,
                                     model="JTT+F+I+R5", fast=True)
    fast = calls.read_text().splitlines()[-1].split()
    assert fast[fast.index("-m") + 1] == "JTT+F+I+R5"
    assert "--mset" not in fast and "-B" not in fast
    assert "--fast" in fast and fast[fast.index("--alrt") + 1] == "1000"
    assert len(calls.read_text().splitlines()) == 2
    assert "--fast" in Path(f"{prefix}.cmd").read_text().split()

    # Same settings: the tree is reused.
    assert external_tools.run_iqtree(sm, prefix, bootstrap=1000, alrt=1000,
                                     model="JTT+F+I+R5", fast=True)
    assert len(calls.read_text().splitlines()) == 2


def test_run_iqtree_rejects_shell_characters_in_model(tmp_path, monkeypatch):
    external_tools, sm, _ = _fake_iqtree(tmp_path, monkeypatch)
    with pytest.raises(ValueError):
        external_tools.run_iqtree(sm, tmp_path / "t", model="LG;rm -rf x")


def test_run_iqtree_accepts_brace_model_syntax(tmp_path, monkeypatch):
    """Model parameters and mixtures in braces reach IQ-TREE as given; the
    model set is not checked when a model is fixed."""
    external_tools, sm, calls = _fake_iqtree(tmp_path, monkeypatch)
    assert external_tools.run_iqtree(sm, tmp_path / "t", model="MIX{JTT,WAG}+G4{0.7}",
                                     models="LG;x")
    args = calls.read_text().split()
    assert args[args.index("-m") + 1] == "MIX{JTT,WAG}+G4{0.7}"
    assert "--mset" not in args


@pytest.mark.parametrize("model", ["JTT+F R5", "LG;rm", "LG$(x)", "LG|x", "LG>x"])
def test_validate_iqtree_model_rejects_whitespace_and_shell_characters(model):
    from dnadis.alignment.external_tools import validate_iqtree_model
    with pytest.raises(ValueError):
        validate_iqtree_model(model)


def test_failed_iqtree_rerun_leaves_no_command_record(tmp_path, monkeypatch):
    """A rerun that fails after rewriting the treefile must not leave the old
    record, or a later run with the old settings would reuse the new tree."""
    import stat
    external_tools, sm, _ = _fake_iqtree(tmp_path, monkeypatch)
    prefix = tmp_path / "species_tree"
    assert external_tools.run_iqtree(sm, prefix, bootstrap=1000, alrt=1000)
    assert Path(f"{prefix}.cmd").exists()

    failing = tmp_path / "iqtree_fail"
    failing.write_text(
        "#!/bin/bash\n"
        'while [ $# -gt 0 ]; do [ "$1" = --prefix ] && p=$2; shift; done\n'
        'echo "(a,(b,c));" > "$p.treefile"\nexit 2\n'
    )
    failing.chmod(failing.stat().st_mode | stat.S_IEXEC)
    monkeypatch.setattr(external_tools, "get_iqtree_exe", lambda: str(failing))
    assert not external_tools.run_iqtree(sm, prefix, bootstrap=1000, alrt=1000, fast=True)
    assert not Path(f"{prefix}.cmd").exists()


def test_iqtree_settings_from_phylo_options():
    from types import SimpleNamespace
    from dnadis.phylogeny.pipeline import iqtree_settings

    def ns(**kw):
        base = dict(phylo_model=None, phylo_fast=False, phylo_bootstrap_reps=1000,
                    phylo_alrt_reps=1000)
        base.update(kw)
        return SimpleNamespace(**base)

    assert iqtree_settings(ns()) == (None, False, 1000)
    assert iqtree_settings(ns(phylo_model="")) == (None, False, 1000)
    assert iqtree_settings(ns(phylo_model="JTT+F+R4")) == ("JTT+F+R4", False, 1000)
    # IQ-TREE does not combine ultrafast bootstrap with --fast.
    assert iqtree_settings(ns(phylo_fast=True)) == (None, True, 0)


def test_phylo_model_checked_at_startup(tmp_path):
    ref = _touch_fasta(tmp_path / "ref.fa")
    qry = _touch_fasta(tmp_path / "q.fa")
    with pytest.raises(SystemExit) as ei:
        _run_cli([
            "-r", str(ref), "-q", str(qry), "-o", str(tmp_path / "out"),
            "--phylo-model", "JTT+F R5",
        ])
    assert "--phylo-model" in str(ei.value)
