"""Tests for --contig-sets: given lineage sets or haplotypes of one FASTA."""
from __future__ import annotations

import random
import sys
from pathlib import Path

import pytest

from dnadis.classification.classifier import (
    apply_contig_sets,
    assign_ref_copies,
    classify_all_contigs,
)
from dnadis.models import ChainEvidenceResult, ContigClassification
from dnadis.output import scaffolding
from dnadis.output.scaffolding import (
    _group_contigs_by_haplotype,
    orientations_from_agp,
    scaffold_chromosomes,
)
from dnadis.utils import contig_sets as cs

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))


def _row(contig, ref, qstart, qend, ref_start, ref_end, strand="+"):
    """A 19-field macro block tuple as chain parsing writes it."""
    span = qend - qstart
    return (contig, 0, ref, ref[:-1], ref[-1], strand, 1, qstart, qend, span,
            span, 0, 0, 0.95, 0.0, 1, 0, ref_start, ref_end)


def _clf(name, cls, ref="chr1A", **kw):
    kw.setdefault("contig_len", 1_000_000)
    return ContigClassification(
        original_name=name, new_name=kw.pop("new_name", name), classification=cls,
        reversed=False, cobiont_taxid=None, cobiont_sci=None,
        assigned_ref_id=ref, ref_gene_proportion=None, **kw,
    )


# --- Option and file ---------------------------------------------------------

def test_split_option_bare_and_per_name():
    assert cs.split_option(["sets.tsv", "b=haplotypes"]) == ("sets.tsv", {"b": "haplotypes"})
    assert cs.spec_for(["sets.tsv", "b=haplotypes"], "a") == "sets.tsv"
    assert cs.spec_for(["sets.tsv", "b=haplotypes"], "b") == "haplotypes"
    assert cs.spec_for([], "a") is None
    with pytest.raises(ValueError, match="every assembly"):
        cs.split_option(["x.tsv", "y.tsv"])
    with pytest.raises(ValueError, match="twice"):
        cs.split_option(["a=x.tsv", "a=y.tsv"])


def test_check_option_names_and_files(tmp_path):
    tsv = tmp_path / "s.tsv"
    tsv.write_text("c1\tA\n")
    cs.check_option([f"a={tsv}", "b=haplotypes"], ["a", "b"])
    with pytest.raises(ValueError, match="no assembly c"):
        cs.check_option([f"c={tsv}"], ["a", "b"])
    with pytest.raises(ValueError, match="no such file"):
        cs.check_option([str(tmp_path / "missing.tsv")])


def test_read_tsv_header_comments_and_no_set(tmp_path):
    tsv = tmp_path / "sets.tsv"
    tsv.write_text(
        "# lineage sets\n"
        "contig\thap\tlength\tset\n"
        "c1\thap1\t10\ty\n"
        "c2\thap2\t10\tx\n"
        "\n"
        "c3\thap1\t10\t.\n"
        "c4\thap1\t10\ty\n"
        "c5\thap2\t10\tunassigned\n"
        "c6\thap2\t10\tNA\n"
    )
    of, labels = cs.read_tsv(tsv)
    assert of == {"c1": "y", "c2": "x", "c4": "y"}
    assert labels == ["y", "x"]      # order of first appearance

    plain = tmp_path / "plain.tsv"
    plain.write_text("c1\tx\nc2\ty\n")
    assert cs.read_tsv(plain) == ({"c1": "x", "c2": "y"}, ["x", "y"])

    bad = tmp_path / "bad.tsv"
    bad.write_text("c1\tx\nc1\ty\n")
    with pytest.raises(ValueError, match="in sets x and y"):
        cs.read_tsv(bad)


def test_resolve_file_drops_missing_and_needs_two_sets(tmp_path):
    tsv = tmp_path / "sets.tsv"
    tsv.write_text("c1\tx\nc2\ty\ngone\ty\n")
    sets = cs.resolve(str(tsv), {"c1": 5, "c2": 5, "c3": 5}, cs.HAPLOTYPES)
    assert sets.of == {"c1": "x", "c2": "y"}
    assert sets.labels == ["x", "y"] and sets.missing == ["gone"]
    # one set on the assembly's sequences separates nothing
    assert cs.resolve(str(tsv), {"c1": 5, "c3": 5}, cs.HAPLOTYPES) is None


def test_resolve_haplotypes_from_names():
    lengths = {"h1tg000001l": 50, "h2tg000001l": 40, "h2tg000002l": 10, "ptg000009l": 5}
    sets = cs.resolve(cs.HAPLOTYPES, lengths, r"^h(\d+)tg")
    assert sets.of == {"h1tg000001l": "h1", "h2tg000001l": "h2", "h2tg000002l": "h2"}
    assert sets.labels == ["h1", "h2"]
    # names of one haplotype only: no sets
    assert cs.resolve(cs.HAPLOTYPES, {"h1tg000001l": 5, "ptg1": 5}, r"^h(\d+)tg") is None


def test_resolve_through_break_agp(tmp_path):
    """Pieces of a broken contig take its set; a sequence joining contigs of
    two sets gets none."""
    tsv = tmp_path / "sets.tsv"
    tsv.write_text("c1\tx\nc2\ty\nc3\tx\n")
    agp = tmp_path / "b.agp"
    agp.write_text(
        "c1_b1\t1\t40\t1\tW\tc1\t1\t40\t+\n"
        "c1_b2\t1\t60\t1\tW\tc1\t41\t100\t+\n"
        "c2\t1\t50\t1\tW\tc2\t1\t50\t+\n"
        "j\t1\t30\t1\tW\tc3\t1\t30\t+\n"
        "j\t31\t40\t2\tN\t10\tscaffold\tyes\tna\n"
        "j\t41\t60\t3\tW\tc2\t51\t70\t+\n"
    )
    lengths = {"c1_b1": 40, "c1_b2": 60, "c2": 50, "j": 60}
    sets = cs.resolve(str(tsv), lengths, cs.HAPLOTYPES, agp=agp)
    assert sets.of == {"c1_b1": "x", "c1_b2": "x", "c2": "y"}


# --- Classification ----------------------------------------------------------

def test_apply_contig_sets_numbers_sets_per_reference_subgenome():
    """Two sets on the A chromosomes are s1/s2 in the given order; the P
    chromosomes hold one set and stay unsuffixed; a contig of no set gets no
    group; a fragment a copy of its own set covers is an extra copy."""
    fps = {
        ("a1", "chr1A"): [(0, 10_000_000)],
        ("a2", "chr1A"): [(0, 10_000_000)],
        ("a2_dup", "chr1A"): [(2_000_000, 3_000_000)],
        ("a1_arm", "chr1A"): [(12_000_000, 13_000_000)],
        ("p", "chr1P"): [(0, 9_000_000)],
        ("u", "chr1A"): [(0, 10_000_000)],
    }
    clfs = [
        _clf("a1", "chrom_assigned", is_chromosome_scale=True),
        _clf("a2", "chrom_assigned", is_chromosome_scale=True),
        _clf("a2_dup", "chrom_fragment", is_chromosome_scale=False),
        _clf("a1_arm", "chrom_fragment", is_chromosome_scale=False),
        _clf("p", "chrom_assigned", ref="chr1P", is_chromosome_scale=True),
        _clf("u", "chrom_assigned", is_chromosome_scale=True),
        _clf("org", "organelle_complete", ref=None),
    ]
    sets = {"a1": "x", "a1_arm": "x", "a2": "y", "a2_dup": "y", "p": "z", "org": "x"}
    apply_contig_sets(clfs, sets, ["y", "x", "z"], {("a1", "chr1A"): 0.95},
                      ref_footprints=fps)
    by = {c.original_name: c for c in clfs}
    assert (by["a2"].query_subgenome, by["a2"].query_subgenome_grp) == ("s1", 1)
    assert (by["a1"].query_subgenome, by["a1"].query_subgenome_grp) == ("s2", 2)
    assert (by["a1_arm"].query_subgenome, by["a1_arm"].subgenome_basis) == ("s2", "contig_set")
    assert (by["a2_dup"].query_subgenome, by["a2_dup"].subgenome_basis) == ("s1", "extra_copy")
    assert (by["p"].query_subgenome, by["p"].query_subgenome_grp) == (None, 1)
    assert (by["u"].query_subgenome_grp, by["u"].subgenome_basis, by["u"].contig_set) == (
        None, "no_contig_set", None)
    assert by["org"].contig_set == "x" and by["org"].subgenome_basis is None
    assert by["a1"].seq_identity_vs_ref == pytest.approx(0.95)


def _set_contigs(spec):
    """Chromosome contigs from ``{set: [ref, ...]}``, none chromosome-scale
    (a broken or fragmented input), one per set and reference."""
    clfs, sets = [], {}
    for label, refs in spec.items():
        for ref in refs:
            name = f"{label}_{ref}"
            clfs.append(_clf(name, "chrom_fragment", ref=ref, is_chromosome_scale=False))
            sets[name] = label
    return clfs, sets


def _names(clfs):
    """(query_subgenome, query_subgenome_grp) per set and reference subgenome."""
    got = {}
    for c in clfs:
        sg = c.assigned_ref_id[-1]
        assert got.setdefault((c.contig_set, sg), (c.query_subgenome, c.query_subgenome_grp)) == (
            c.query_subgenome, c.query_subgenome_grp)
    return got


_A = [f"chr{i}A" for i in range(1, 5)]
_P = [f"chr{i}P" for i in range(1, 5)]
_REFS = _A + _P + ["chrC", "scaffold_9"]


def test_sets_covering_a_subgenome_are_suffixed_without_chromosome_scale_contigs():
    """Two sets each on every A chromosome, in pieces only (no contig is
    chromosome-scale): both count, so they are s1 and s2 in the given order."""
    clfs, sets = _set_contigs({"x": _A, "y": _A})
    apply_contig_sets(clfs, sets, ["y", "x"], {}, ref_ids=_REFS)
    assert _names(clfs) == {("y", "A"): ("s1", 1), ("x", "A"): ("s2", 2)}


def test_stray_contigs_of_another_set_do_not_suffix_a_subgenome():
    """The P chromosomes hold set z on all four and a few contigs of set y,
    assigned to one P homeolog: z stays unsuffixed (group 1, numbered before
    y whatever the given order) and y is s2.  On A both sets count."""
    clfs, sets = _set_contigs({"y": _A + ["chr2P"], "z": _P, "x": _A})
    apply_contig_sets(clfs, sets, ["x", "y", "z"], {}, ref_ids=_REFS)
    assert _names(clfs) == {
        ("x", "A"): ("s1", 1), ("y", "A"): ("s2", 2),
        ("z", "P"): (None, 1), ("y", "P"): ("s2", 2),
    }


@pytest.mark.parametrize("h2_refs, h1_name", [(_A[:2], "s1"), (_A[:1], None)])
def test_two_haplotypes_count_from_half_the_chromosomes(h2_refs, h1_name):
    """Haplotype 2 assembled on half the A chromosomes still counts, so both
    haplotypes are suffixed; on one of four it does not, and haplotype 1
    keeps the unsuffixed name.  Organelles and unplaced reference sequences
    are not chromosomes of the subgenome."""
    clfs, sets = _set_contigs({"h1": _A, "h2": h2_refs})
    apply_contig_sets(clfs, sets, ["h1", "h2"], {}, ref_ids=_REFS)
    assert _names(clfs) == {("h1", "A"): (h1_name, 1), ("h2", "A"): ("s2", 2)}


def test_reference_chromosomes_without_contigs_count_toward_the_subgenome():
    """Both sets lie on one of four A chromosomes: neither covers the
    subgenome, so set 1 stays unsuffixed.  Without the reference list only
    the chromosomes contigs are assigned to are known, and both count."""
    clfs, sets = _set_contigs({"x": _A[:1], "y": _A[:1]})
    apply_contig_sets(clfs, sets, ["x", "y"], {}, ref_ids=_REFS)
    assert _names(clfs) == {("x", "A"): (None, 1), ("y", "A"): ("s2", 2)}
    apply_contig_sets(clfs, sets, ["x", "y"], {})
    assert _names(clfs) == {("x", "A"): ("s1", 1), ("y", "A"): ("s2", 2)}


def test_scaffold_names_follow_each_sets_suffix(tmp_path, monkeypatch):
    """An unsuffixed set and a suffixed set on one reference: the scaffold
    of each carries its own contigs' name, chr1P and chr1P_s2."""
    monkeypatch.setattr(scaffolding, "have_exe", lambda exe: False)
    names = ["za", "zb", "ya", "yb"]
    seqs = {n: _seq(300 + 10 * i, i + 20) for i, n in enumerate(names)}
    qfa = tmp_path / "q.fa"
    qfa.write_text("".join(f">{k}\n{v}\n" for k, v in seqs.items()))
    rfa = tmp_path / "r.fa"
    rfa.write_text(">chr1P\n" + "A" * 3000 + "\n")
    halves = {"a": (0, 6_000_000), "b": (6_000_000, 12_000_000)}
    rows, ranges, clfs = [], {}, []
    for n in names:
        rs, re_ = halves[n[-1]]
        rows.append(_row(n, "chr1P", 0, len(seqs[n]), rs, re_))
        ranges[(n, "chr1P")] = (rs, re_)
        sub, grp = (None, 1) if n[0] == "z" else ("s2", 2)
        stem = "chr1P" if sub is None else "chr1P_s2"
        clfs.append(_clf(n, "chrom_assigned", ref="chr1P", new_name=f"{stem}_f{n[-1]}",
                         contig_set=n[0], query_subgenome=sub,
                         query_subgenome_grp=grp, seq_identity_vs_ref=0.95))
    scaffolded, _, _ = scaffold_chromosomes(
        query_fasta=qfa, classifications=clfs, contig_orientations={},
        qr_ref_ranges=ranges, ref_fasta=rfa, ref_lengths={"chr1P": 12_000_000},
        best_ref={n: "chr1P" for n in names}, contig_refs={n: {"chr1P"} for n in names},
        work_dir=tmp_path / "s", qr_best_chain_ident={}, gap_size=5,
        macro_block_rows=rows,
    )
    assert scaffolded["chr1P"] == seqs["za"] + "N" * 5 + seqs["zb"]
    assert scaffolded["chr1P_s2"] == seqs["ya"] + "N" * 5 + seqs["yb"]


def test_ref_copies_form_within_a_set():
    """Pieces of two sets that tile a reference are two copies, not one."""
    fps = {("h1a", "chr1A"): [(0, 6_000_000)], ("h2b", "chr1A"): [(6_000_000, 12_000_000)]}
    clfs = [_clf("h1a", "chrom_assigned"), _clf("h2b", "chrom_assigned")]
    assign_ref_copies(clfs, fps)
    assert [c.ref_copy for c in clfs] == [1, 1]
    assign_ref_copies(clfs, fps, contig_sets={"h1a": "h1", "h2b": "h2"})
    assert sorted(c.ref_copy for c in clfs) == [1, 2]


def _ev(rows, ident, span):
    return ChainEvidenceResult(
        qlens_from_paf={}, qr_union_bp={}, qr_matches={}, qr_alnlen={},
        qr_gene_count={}, contig_total={}, contig_refs={}, qr_score_topk={},
        qr_weight_all={}, qr_nchains_kept={}, best_ref={}, best_score={},
        best_bp={}, second_ref={}, second_score={}, second_bp={},
        chain_segments_rows=[], macro_block_rows=rows, chain_summary_rows=[],
        qr_ref_span_bp=span, qr_best_chain_ident=ident,
    )


def _classify(contig_sets=None):
    """A 10 Mb chr1A copy in set h1 and a 1 Mb piece of set h2 at 99.5%
    identity inside its footprint."""
    rows = [_row("h1chr", "chr1A", 0, 10_000_000, 0, 10_000_000),
            _row("h2frag", "chr1A", 0, 1_000_000, 1_000_000, 2_000_000)]
    ident = {("h1chr", "chr1A"): 0.995, ("h2frag", "chr1A"): 0.995}
    span = {("h1chr", "chr1A"): 10_000_000, ("h2frag", "chr1A"): 1_000_000}
    clfs = classify_all_contigs(
        query_fasta=Path("/nonexistent.fa"),
        query_lengths={"h1chr": 10_000_000, "h2frag": 1_000_000},
        best_ref={"h1chr": "chr1A", "h2frag": "chr1A"}, chr_like_minlen=5_000_000,
        ev=_ev(rows, ident, span), ref_gene_counts={}, chrC_contig=None,
        chrM_contig=None, organelle_debris=set(), rdna_contigs=set(), cobionts={},
        chromosome_debris=set(), other_debris=set(), add_subgenome_suffix=None,
        ref_lengths={"chr1A": 12_000_000}, synteny_mode="nucleotide",
        contig_sets=contig_sets, contig_set_labels=["h1", "h2"] if contig_sets else None,
    )
    return {c.original_name: c for c in clfs}


def test_fragment_is_redundant_only_with_its_own_set():
    """Without sets, a near-identical piece inside a longer contig's
    footprint is chromosome debris; in another set it is that set's fragment,
    and both sets lie on the reference's one chromosome, so both are
    suffixed."""
    assert _classify()["h2frag"].classification == "chrom_debris"
    by = _classify({"h1chr": "h1", "h2frag": "h2"})
    assert by["h2frag"].classification == "chrom_fragment"
    assert by["h2frag"].query_subgenome == "s2"
    assert by["h2frag"].new_name == "chr1A_s2_f1"
    assert by["h1chr"].new_name == "chr1A_s1"


def test_copy_test_partitions():
    from dnadis.cli import _copy_test_partitions

    sets = cs.ContigSets(of={"c1": "x", "c2": "y", "f1": "x", "f2": "y", "f3": "y"},
                         labels=["x", "y"])
    chrs, cands = {"c1", "c2", "c3"}, {"f1", "f2", "f3", "f4"}
    assert _copy_test_partitions(None, chrs, cands) == [("", chrs, cands)]
    assert _copy_test_partitions(sets, chrs, cands) == [
        ("set_1", {"c1"}, {"f1"}),
        ("set_2", {"c2"}, {"f2", "f3"}),
        ("no_set", chrs, {"f4"}),
    ]
    # A set holding no chromosome contig: its candidates are tested against all.
    sets = cs.ContigSets(of={"c1": "x", "f1": "x", "f2": "y"}, labels=["x", "y"])
    assert _copy_test_partitions(sets, chrs, cands) == [
        ("set_1", {"c1"}, {"f1"}),
        ("no_set", chrs, {"f2", "f3", "f4"}),
    ]


def test_run_record_makes_contig_set_files_absolute(tmp_path, monkeypatch):
    from dnadis.utils.run_record import absolute_contig_sets_value

    monkeypatch.chdir(tmp_path)
    assert absolute_contig_sets_value(["s.tsv", "a=t.tsv", "b=haplotypes", "haplotypes"]) == [
        str(tmp_path / "s.tsv"), f"a={tmp_path / 't.tsv'}", "b=haplotypes", "haplotypes"]


# --- Scaffolding -------------------------------------------------------------

def test_groups_follow_sets_and_leave_out_contigs_of_no_set():
    """Each set gets its own group; a fragment joins its own set's group,
    seeding it when the set has no chrom_assigned contig there; contigs of
    no set join none."""
    clfs = [
        _clf("a", "chrom_assigned", contig_set="h1", query_subgenome="s1", query_subgenome_grp=1),
        _clf("b", "chrom_assigned", contig_set="h2", query_subgenome="s2", query_subgenome_grp=2),
        _clf("fa", "chrom_fragment", contig_set="h1", query_subgenome="s1", query_subgenome_grp=1),
        _clf("fb", "chrom_fragment", contig_set="h2", query_subgenome="s2", query_subgenome_grp=2),
        _clf("g", "chrom_fragment", ref="chr2A", contig_set="h2", query_subgenome="s2",
             query_subgenome_grp=2),
        _clf("u", "chrom_assigned", subgenome_basis="no_contig_set"),
        _clf("uf", "chrom_fragment", subgenome_basis="no_contig_set"),
    ]
    best_ref = {c.original_name: c.assigned_ref_id for c in clfs}
    groups = _group_contigs_by_haplotype(clfs, best_ref, {}, {})
    assert groups == {("chr1A", 1): ["a", "fa"], ("chr1A", 2): ["b", "fb"], ("chr2A", 2): ["g"]}


def _seq(n, seed):
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


def test_scaffolds_per_set(tmp_path, monkeypatch):
    """Two haplotypes, each in two pieces along chr1A: one scaffold per
    haplotype, never a piece of the other; a contig in no set stays alone."""
    monkeypatch.setattr(scaffolding, "have_exe", lambda exe: False)
    names = ["h1a", "h1b", "h2a", "h2b", "u"]
    seqs = {n: _seq(300 + 10 * i, i) for i, n in enumerate(names)}
    qfa = tmp_path / "q.fa"
    qfa.write_text("".join(f">{k}\n{v}\n" for k, v in seqs.items()))
    rfa = tmp_path / "r.fa"
    rfa.write_text(">chr1A\n" + "A" * 3000 + "\n")
    halves = {"a": (0, 6_000_000), "b": (6_000_000, 12_000_000)}
    rows, ranges, clfs = [], {}, []
    for n in names[:4]:
        rs, re_ = halves[n[-1]]
        rows.append(_row(n, "chr1A", 0, len(seqs[n]), rs, re_))
        ranges[(n, "chr1A")] = (rs, re_)
        grp = int(n[1])
        clfs.append(_clf(n, "chrom_assigned", new_name=f"chr1A_s{grp}_f{n[-1]}",
                         contig_set=f"h{grp}", query_subgenome=f"s{grp}",
                         query_subgenome_grp=grp, seq_identity_vs_ref=0.95))
    rows.append(_row("u", "chr1A", 0, len(seqs["u"]), 3_000_000, 4_000_000))
    ranges[("u", "chr1A")] = (3_000_000, 4_000_000)
    clfs.append(_clf("u", "chrom_fragment", new_name="chr1A_f1",
                     subgenome_basis="no_contig_set"))
    best_ref = {n: "chr1A" for n in names}
    scaffolded, agp, _ = scaffold_chromosomes(
        query_fasta=qfa, classifications=clfs, contig_orientations={},
        qr_ref_ranges=ranges, ref_fasta=rfa, ref_lengths={"chr1A": 12_000_000},
        best_ref=best_ref, contig_refs={n: {"chr1A"} for n in names},
        work_dir=tmp_path / "s", qr_best_chain_ident={}, gap_size=5,
        macro_block_rows=rows,
    )
    assert scaffolded["chr1A_s1"] == seqs["h1a"] + "N" * 5 + seqs["h1b"]
    assert scaffolded["chr1A_s2"] == seqs["h2a"] + "N" * 5 + seqs["h2b"]
    assert scaffolded["chr1A_f1"] == seqs["u"]
    assert set(orientations_from_agp(agp)) == set(names)
    by = {c.original_name: c for c in clfs}
    assert by["u"].scaffold_exclusion == "no_contig_set"
    assert all(by[n].scaffold_exclusion is None for n in names[:4])


def test_resolve_contig_sets_in_a_scaffold_run(tmp_path):
    """dnadis scaffold of a broken FASTA: the recorded per-assembly option
    applies, through the assembly's break AGP."""
    import argparse

    from dnadis.cli import _resolve_contig_sets

    tsv = tmp_path / "sets.tsv"
    tsv.write_text("c1\tx\nc2\ty\n")
    agp = tmp_path / "b.agp"
    agp.write_text("c1_b1\t1\t40\t1\tW\tc1\t1\t40\t+\n"
                   "c1_b2\t1\t60\t1\tW\tc1\t41\t100\t+\n"
                   "c2\t1\t50\t1\tW\tc2\t1\t50\t+\n")
    args = argparse.Namespace(contig_sets=[f"asm={tsv}"], haplotype_pattern=r"^h(\d+)tg",
                              scaffold_break_agps={"asm": str(agp)})
    lengths = {"c1_b1": 40, "c1_b2": 60, "c2": 50}
    sets = _resolve_contig_sets(args, "asm", lengths)
    assert sets.of == {"c1_b1": "x", "c1_b2": "x", "c2": "y"}
    assert _resolve_contig_sets(args, "other", lengths) is None
