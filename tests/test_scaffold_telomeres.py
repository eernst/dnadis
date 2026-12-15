"""Tests for keeping telomeres at scaffold ends."""
from __future__ import annotations

import random
import sys
from pathlib import Path

from dnadis.models import ContigClassification
from dnadis.output import scaffolding
from dnadis.output.scaffolding import (
    _guard_layout,
    _scaffold_from_ragtag_agp,
    _telomere_conflicts,
    orientations_from_agp,
    scaffold_chromosomes,
)
from dnadis.utils.sequence_utils import reverse_complement

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from tests.scaffold_helpers import fake_ragtag  # noqa: E402

REF = "chr1A"
T5, T3, BOTH, NONE = (True, False), (False, True), (True, True), (False, False)


def _seq(n, seed):
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


def _row(contig, strand, qstart, qend, ref_start, ref_end, bp=100_000):
    """A 19-field macro block tuple as chain parsing writes it."""
    return (contig, 0, REF, REF[:-1], REF[-1], strand, 1, qstart, qend, qend - qstart,
            bp, 0, 0, 0.9, 0.0, 1, 0, ref_start, ref_end)


def _clf(name, new_name, cls, telo=NONE, **kw):
    return ContigClassification(
        original_name=name, new_name=new_name, classification=cls,
        reversed=False, cobiont_taxid=None, cobiont_sci=None,
        assigned_ref_id=REF, ref_gene_proportion=None, contig_len=0,
        query_subgenome_grp=1, seq_identity_vs_ref=0.9,
        has_5p_telomere=telo[0], has_3p_telomere=telo[1], **kw,
    )


# --- Layout rule -------------------------------------------------------------

def test_end_component_is_reversed_to_put_its_telomere_outward():
    telo = {"a": T5, "z": T3}
    # Telomeres already outward: 5' end leading at the start, 3' end
    # trailing at the end, or either reversed at the other end.
    assert _telomere_conflicts([("a", "+"), ("m", "+"), ("z", "+")], telo) == ({}, {})
    assert _telomere_conflicts([("z", "-"), ("m", "+"), ("a", "-")], telo) == ({}, {})
    # Facing inward at either end: reversed.
    assert _telomere_conflicts([("a", "-"), ("m", "+"), ("z", "-")], telo) == ({}, {"a": True, "z": False})
    assert _telomere_conflicts([("m", "+"), ("a", "+")], telo) == ({}, {"a": False})
    assert _telomere_conflicts([("z", "+"), ("m", "-")], telo) == ({}, {"z": True})


def test_reference_decides_whether_an_end_component_is_reversed():
    """An end component whose telomere faces inward is reversed when the
    reference puts its other end beside its neighbor, and left out when the
    reference puts its telomere end there: then the neighbor is misplaced,
    not the component."""
    telo = {"a": T5, "c": T3}
    # a: 5' end at the reference start, 3' end at 5 Mb; b from 7 Mb on.
    fps = {"b": (7_000_000, 20_000_000)}
    ends = {"a": (0, 5_000_000)}
    assert _telomere_conflicts([("a", "-"), ("b", "+")], telo, fps, ends) == ({}, {"a": True})
    # The 5' end aligns at 5 Mb, beside b: the telomere faces b on the reference too.
    ends = {"a": (5_000_000, 0)}
    assert _telomere_conflicts([("a", "-"), ("b", "+")], telo, fps, ends) == ({"a": None}, {})
    # c spans the chromosome with its 3' telomere at the reference end; d
    # aligns within c's stretch of reference, next to that end.  Of c and
    # d, beyond c's telomere, the shorter one is left out.
    fps = {"d": (16_000_000, 20_500_000)}
    ends = {"c": (50_000, 20_800_000)}
    lay = [("c", "+"), ("d", "+")]
    assert _telomere_conflicts(lay, telo, fps, ends, {"c": 16, "d": 4}) == ({"d": "c"}, {})
    assert _telomere_conflicts(lay, telo, fps, ends, {"c": 4, "d": 16}) == ({"c": None}, {})
    assert _telomere_conflicts(lay, telo, fps, ends) == ({"c": None}, {})
    # Without reference positions the telomere decides.
    assert _telomere_conflicts([("c", "+"), ("d", "+")], telo, fps, {}) == ({}, {"c": True})


def test_middle_or_two_telomere_component_is_left_out():
    telo = {"a": T5, "t": BOTH}
    assert _telomere_conflicts([("m", "+"), ("a", "+"), ("n", "+")], telo) == ({"a": None}, {})
    assert _telomere_conflicts([("t", "+"), ("m", "+")], telo) == ({"t": None}, {})
    # A component on its own is not joined to anything.
    assert _telomere_conflicts([("t", "+")], telo) == ({}, {})
    assert _telomere_conflicts([("a", "-")], telo) == ({}, {})


def test_components_beyond_a_middle_telomere_are_left_out_when_shorter():
    """A component between two others ends the scaffold at its telomere:
    the components joined beyond the telomere are left out when they hold
    fewer bp than the component, else the component is."""
    telo = {"a": T5}
    lay = [("m", "+"), ("n", "+"), ("a", "-"), ("x", "+")]
    # a's 5' telomere faces x (a reversed).
    assert _telomere_conflicts(lay, telo, lengths={"m": 9, "n": 9, "a": 5, "x": 1}) == ({"x": "a"}, {})
    assert _telomere_conflicts(lay, telo, lengths={"m": 9, "n": 9, "a": 5, "x": 6}) == ({"a": None}, {})
    # Facing m and n instead (a forward): together they hold more bp.
    lay = [("m", "+"), ("n", "+"), ("a", "+"), ("x", "+")]
    assert _telomere_conflicts(lay, telo, lengths={"m": 3, "n": 3, "a": 5, "x": 1}) == ({"a": None}, {})
    assert _telomere_conflicts(lay, telo, lengths={"m": 2, "n": 2, "a": 5, "x": 1}) == ({"m": "a", "n": "a"}, {})


def test_fragment_left_out_first_brings_telomere_component_to_the_end():
    """A fragment joined out of reference order before a telomere-capped
    contig is left out first; the contig is then at the scaffold start, and
    is reversed rather than left out."""
    fps = {"a": (0, 6_000_000), "f": (2_000_000, 2_100_000), "b": (6_000_000, 20_000_000)}
    flip, ooo, inward = _guard_layout(
        [("f", "+"), ("a", "-"), ("b", "+")], {"f"}, fps, {"a": T5},
    )
    assert (flip, ooo, inward) == ({"a": True}, {"f": "a"}, {})


def test_neighbors_of_a_telomere_component_left_out_are_compared():
    """Leaving out a telomere-capped contig between two others makes its
    neighbors adjacent; a fragment lying within its new neighbor is then
    left out of reference order."""
    fps = {"a": (0, 6_000_000), "c": (8_000_000, 20_000_000), "f": (2_000_000, 2_100_000)}
    flip, ooo, inward = _guard_layout(
        [("a", "+"), ("t", "+"), ("f", "+"), ("c", "+")], {"f"}, fps, {"t": T3},
    )
    assert (flip, ooo, inward) == ({}, {"f": "a"}, {"t": None})



def test_fragment_beside_a_telomere_component_left_out_is_compared_again():
    """A fragment lying within a telomere-capped contig that is then left out
    for its telomere is compared with its new neighbors, and joined when it
    lies within neither."""
    fps = {
        "x": (0, 4_000_000), "f": (5_000_000, 5_200_000),
        "t": (4_500_000, 6_000_000), "b": (7_000_000, 20_000_000),
    }
    flip, ooo, inward = _guard_layout(
        [("x", "+"), ("f", "+"), ("t", "+"), ("b", "+")], {"f"}, fps, {"t": T3},
    )
    assert (flip, ooo, inward) == ({}, {}, {"t": None})

# --- RagTag AGP translation --------------------------------------------------

def test_ragtag_agp_reverses_terminal_piece_and_leaves_out_middle_piece(tmp_path):
    """RagTag reversed a terminal piece whose 5' telomere then faced into the
    scaffold, and put a telomere-capped piece between two others."""
    seqs = {"a": _seq(60, 1), "b": _seq(50, 2), "t": _seq(30, 3), "c": _seq(40, 4)}
    agp = tmp_path / "ragtag.scaffold.agp"
    agp.write_text(
        "chr1A_RagTag\t1\t60\t1\tW\ta\t1\t60\t-\n"
        "chr1A_RagTag\t61\t160\t2\tU\t100\tscaffold\tyes\talign_genus\n"
        "chr1A_RagTag\t161\t210\t3\tW\tb\t1\t50\t+\n"
        "chr1A_RagTag\t211\t310\t4\tU\t100\tscaffold\tyes\talign_genus\n"
        "chr1A_RagTag\t311\t340\t5\tW\tt\t1\t30\t+\n"
        "chr1A_RagTag\t341\t440\t6\tU\t100\tscaffold\tyes\talign_genus\n"
        "chr1A_RagTag\t441\t480\t7\tW\tc\t1\t40\t+\n"
    )
    seq, lines, unplaced, ooo, inward, flipped = _scaffold_from_ragtag_agp(
        agp, seqs, "chr1A", 5, "chr1A", telomeres={"a": T5, "t": T3},
    )
    assert (unplaced, ooo, inward, flipped) == ([], {}, {"t": None}, {"a": True})
    assert seq == seqs["a"] + "N" * 5 + seqs["b"] + "N" * 5 + seqs["c"]
    assert [(f[5], f[8]) for f in (l.split("\t") for l in lines) if f[4] == "W"] == [
        ("a", "+"), ("b", "+"), ("c", "+"),
    ]


def test_ragtag_agp_reverses_composite_with_its_telomere(tmp_path):
    """A contig with a fragment in its input gap is reversed as a whole."""
    seqs = {"a": _seq(100, 5), "f": _seq(30, 6), "b": _seq(40, 7)}
    composites = {"a": [
        ("W", "a", 1, 50, "+"), ("N", "", 0, 0, ""), ("W", "f", 1, 30, "-"),
        ("N", "", 0, 0, ""), ("W", "a", 61, 100, "+"),
    ]}
    agp = tmp_path / "ragtag.scaffold.agp"
    agp.write_text(
        "chr1A_RagTag\t1\t40\t1\tW\tb\t1\t40\t+\n"
        "chr1A_RagTag\t41\t140\t2\tU\t100\tscaffold\tyes\talign_genus\n"
        "chr1A_RagTag\t141\t230\t3\tW\ta\t1\t90\t+\n"
    )
    # a's 5' telomere faces into the scaffold at its end: reversed.
    seq, lines, _, _, inward, flipped = _scaffold_from_ragtag_agp(
        agp, seqs, "chr1A", 5, "chr1A", composites=composites, telomeres={"a": T5},
    )
    assert (inward, flipped) == ({}, {"a": False})
    assert seq == (seqs["b"] + "N" * 5 + reverse_complement(seqs["a"][60:]) + "N" * 5
                   + seqs["f"] + "N" * 5 + reverse_complement(seqs["a"][:50]))
    assert orientations_from_agp(lines) == {"b": False, "a": True, "f": False}


# --- Scaffolds ---------------------------------------------------------------

def _split_chromosome(tmp_path):
    """One chromosome in two pieces: ``a`` holds the chromosome start, with
    a 5' telomere, but mostly aligns to the reference on the minus strand
    (its first 1 Mb aligns forward from the reference start, the rest is
    inverted against the reference); ``b`` holds the chromosome from 2 Mb
    further on."""
    seqs = {"a": _seq(600, 11), "b": _seq(900, 12), "t": _seq(300, 13)}
    qfa = tmp_path / "q.fa"
    qfa.write_text("".join(f">{k}\n{v}\n" for k, v in seqs.items()))
    rfa = tmp_path / "r.fa"
    rfa.write_text(f">{REF}\n" + "A" * 3000 + "\n")
    clfs = [
        _clf("a", "chr1A_f1", "chrom_assigned", telo=T5),
        _clf("b", "chr1A_f2", "chrom_assigned"),
    ]
    rows = [
        _row("a", "+", 0, 200, 0, 1_000_000, bp=1_000_000),
        _row("a", "-", 200, 600, 1_000_000, 5_000_000, bp=4_000_000),
        _row("b", "+", 0, 900, 7_000_000, 20_000_000),
    ]
    ranges = {("a", REF): (0, 5_000_000), ("b", REF): (7_000_000, 20_000_000)}
    best_ref = {"a": REF, "b": REF}
    kwargs = dict(
        query_fasta=qfa, classifications=clfs, qr_ref_ranges=ranges,
        ref_fasta=rfa, ref_lengths={REF: 20_000_000}, best_ref=best_ref,
        contig_refs={k: {v} for k, v in best_ref.items()},
        qr_best_chain_ident={(k, v): 0.9 for k, v in best_ref.items()},
        gap_size=5, macro_block_rows=rows,
    )
    return seqs, clfs, kwargs


def test_builtin_scaffold_keeps_telomere_at_the_start(tmp_path, monkeypatch):
    monkeypatch.setattr(scaffolding, "have_exe", lambda exe: False)
    seqs, clfs, kwargs = _split_chromosome(tmp_path)
    scaffolded, agp, _ = scaffold_chromosomes(
        contig_orientations={"a": True, "b": False}, work_dir=tmp_path / "s", **kwargs,
    )
    assert scaffolded == {"chr1A": seqs["a"] + "N" * 5 + seqs["b"]}
    assert orientations_from_agp(agp) == {"a": False, "b": False}
    assert all(c.scaffold_exclusion is None for c in clfs)


def test_ragtag_reversed_terminal_piece_is_turned_back(tmp_path, monkeypatch):
    monkeypatch.setattr(scaffolding, "have_exe", lambda exe: True)
    monkeypatch.setattr(scaffolding, "_run_ragtag_scaffold", fake_ragtag(
        ["a", "b"], {"a": (0.4, 0.8), "b": (0.6, 0.9)}, orients={"a": "-"},
    ))
    seqs, clfs, kwargs = _split_chromosome(tmp_path)
    scaffolded, agp, conf = scaffold_chromosomes(
        contig_orientations={"a": True, "b": False}, work_dir=tmp_path / "s", **kwargs,
    )
    assert scaffolded == {"chr1A": seqs["a"] + "N" * 5 + seqs["b"]}
    assert orientations_from_agp(agp) == {"a": False, "b": False}
    # The orientation confidence is the share of RagTag's evidence for the
    # orientation written.
    assert conf["a"][:2] == (1.0, 0.4) and abs(conf["a"][2] - 0.2) < 1e-9
    assert conf["b"] == (1.0, 0.6, 0.9)


def test_two_telomere_piece_and_middle_piece_are_not_joined(tmp_path, monkeypatch):
    """A piece with telomeres at both ends that is not a T2T copy (here not
    chromosome-scale) is kept out of the group; a fragment with one telomere
    that RagTag puts between two pieces is left out of the scaffold.  Both
    are written on their own."""
    monkeypatch.setattr(scaffolding, "have_exe", lambda exe: True)
    seqs, clfs, kwargs = _split_chromosome(tmp_path)
    seqs["m"] = _seq(200, 14)
    kwargs["query_fasta"].write_text("".join(f">{k}\n{v}\n" for k, v in seqs.items()))
    clfs += [
        _clf("t", "chr1A_f3", "chrom_assigned", telo=BOTH),
        _clf("m", "chr1A_f4", "chrom_fragment", telo=T3),
    ]
    kwargs["best_ref"].update(t=REF, m=REF)
    kwargs["contig_refs"].update(t={REF}, m={REF})
    kwargs["macro_block_rows"] += [
        _row("t", "+", 0, 300, 20_000_000, 23_000_000),
        _row("m", "+", 0, 200, 5_000_000, 7_000_000),
    ]
    monkeypatch.setattr(scaffolding, "_run_ragtag_scaffold", fake_ragtag(
        ["a", "m", "b"], {"a": 0.5, "m": 0.1, "b": 0.5},
    ))
    scaffolded, agp, conf = scaffold_chromosomes(
        contig_orientations={c: False for c in seqs}, work_dir=tmp_path / "s", **kwargs,
    )
    assert scaffolded == {
        "chr1A": seqs["a"] + "N" * 5 + seqs["b"],
        "chr1A_f3": seqs["t"],
        "chr1A_f4": seqs["m"],
    }
    assert {c.original_name: c.scaffold_exclusion for c in clfs} == {
        "a": None, "b": None, "t": "telomere_inward", "m": "telomere_inward",
    }
    assert "m" not in conf


def test_piece_placed_beyond_a_telomere_is_not_joined(tmp_path, monkeypatch):
    """A piece spanning most of the chromosome carries a 3' telomere that
    aligns at the reference chromosome end; another piece aligns within its
    stretch of reference, which the first piece lacks.  RagTag puts that
    piece after the telomere.  Reversing the first piece would turn it
    against the reference, so the shorter piece beyond the telomere is
    written on its own instead."""
    monkeypatch.setattr(scaffolding, "have_exe", lambda exe: True)
    seqs = {"c": _seq(800, 21), "d": _seq(300, 22)}
    qfa = tmp_path / "q.fa"
    qfa.write_text("".join(f">{k}\n{v}\n" for k, v in seqs.items()))
    rfa = tmp_path / "r.fa"
    rfa.write_text(f">{REF}\n" + "A" * 3000 + "\n")
    clfs = [
        _clf("c", "chr1A_f1", "chrom_assigned", telo=T3),
        _clf("d", "chr1A_f2", "chrom_assigned"),
    ]
    rows = [
        _row("c", "+", 0, 780, 50_000, 16_000_000, bp=15_000_000),
        _row("c", "+", 780, 800, 20_500_000, 20_800_000, bp=300_000),
        _row("d", "+", 0, 300, 16_000_000, 20_500_000, bp=4_500_000),
    ]
    best_ref = {"c": REF, "d": REF}
    monkeypatch.setattr(scaffolding, "_run_ragtag_scaffold", fake_ragtag(
        ["c", "d"], {"c": (0.8, 0.9), "d": (1.0, 1.0)},
    ))
    scaffolded, agp, conf = scaffold_chromosomes(
        query_fasta=qfa, classifications=clfs,
        qr_ref_ranges={("c", REF): (50_000, 20_800_000), ("d", REF): (16_000_000, 20_500_000)},
        ref_fasta=rfa, ref_lengths={REF: 21_000_000}, best_ref=best_ref,
        contig_refs={k: {v} for k, v in best_ref.items()},
        qr_best_chain_ident={(k, v): 0.9 for k, v in best_ref.items()},
        gap_size=5, macro_block_rows=rows,
        contig_orientations={"c": False, "d": False}, work_dir=tmp_path / "s",
    )
    assert scaffolded == {"chr1A": seqs["c"], "chr1A_f2": seqs["d"]}
    assert {c.original_name: c.scaffold_exclusion for c in clfs} == {
        "c": None, "d": "beyond_telomere",
    }
    assert "d" not in conf
    assert orientations_from_agp(agp) == {"c": False, "d": False}


def test_fragment_placed_beyond_a_telomere_is_not_joined(tmp_path, monkeypatch):
    """Two pieces hold the chromosome from telomere to telomere; RagTag
    places a short fragment after the second piece's telomere.  The fragment
    is written on its own and the two pieces stay joined."""
    monkeypatch.setattr(scaffolding, "have_exe", lambda exe: True)
    seqs, clfs, kwargs = _split_chromosome(tmp_path)
    seqs["f"] = _seq(100, 15)
    kwargs["query_fasta"].write_text("".join(f">{k}\n{v}\n" for k, v in seqs.items()))
    clfs[1] = _clf("b", "chr1A_f2", "chrom_assigned", telo=T3)
    clfs.append(_clf("f", "chr1A_f3", "chrom_fragment"))
    kwargs["classifications"] = clfs
    kwargs["best_ref"]["f"] = REF
    kwargs["contig_refs"]["f"] = {REF}
    kwargs["macro_block_rows"].append(_row("f", "-", 0, 100, 20_000_000, 20_400_000))
    monkeypatch.setattr(scaffolding, "_run_ragtag_scaffold", fake_ragtag(
        ["a", "b", "f"], {"a": 1.0, "b": 1.0, "f": 0.2}, orients={"a": "-", "f": "-"},
    ))
    scaffolded, agp, conf = scaffold_chromosomes(
        contig_orientations={"a": True, "b": False, "f": True}, work_dir=tmp_path / "s", **kwargs,
    )
    assert scaffolded == {
        "chr1A": seqs["a"] + "N" * 5 + seqs["b"], "chr1A_f3": reverse_complement(seqs["f"]),
    }
    assert {c.original_name: c.scaffold_exclusion for c in clfs} == {
        "a": None, "b": None, "f": "beyond_telomere",
    }


def test_t2t_contig_is_unaffected(tmp_path, monkeypatch):
    """A chromosome-scale contig with telomeres at both ends keeps its own
    scaffold, as before."""
    monkeypatch.setattr(scaffolding, "have_exe", lambda exe: False)
    seqs, clfs, kwargs = _split_chromosome(tmp_path)
    clfs[1] = _clf("b", "chr1A", "chrom_assigned", telo=BOTH, is_chromosome_scale=True)
    kwargs["classifications"] = clfs
    scaffolded, _, _ = scaffold_chromosomes(
        contig_orientations={"a": True, "b": False}, work_dir=tmp_path / "s", **kwargs,
    )
    assert scaffolded == {"chr1A": seqs["b"], "chr1A_f1": reverse_complement(seqs["a"])}
    assert all(c.scaffold_exclusion is None for c in clfs)


def test_builtin_scaffold_leaves_out_middle_telomere_piece(tmp_path, monkeypatch):
    """Without RagTag, a fragment with one telomere that the reference order
    puts between two pieces is written on its own."""
    monkeypatch.setattr(scaffolding, "have_exe", lambda exe: False)
    seqs, clfs, kwargs = _split_chromosome(tmp_path)
    seqs["m"] = _seq(200, 14)
    kwargs["query_fasta"].write_text("".join(f">{k}\n{v}\n" for k, v in seqs.items()))
    clfs.append(_clf("m", "chr1A_f3", "chrom_fragment", telo=T3))
    kwargs["best_ref"]["m"] = REF
    kwargs["contig_refs"]["m"] = {REF}
    kwargs["qr_ref_ranges"][("m", REF)] = (5_000_000, 7_000_000)
    kwargs["macro_block_rows"].append(_row("m", "+", 0, 200, 5_000_000, 7_000_000))
    scaffolded, agp, _ = scaffold_chromosomes(
        contig_orientations={"a": True, "b": False, "m": False},
        work_dir=tmp_path / "s", **kwargs,
    )
    assert scaffolded == {"chr1A": seqs["a"] + "N" * 5 + seqs["b"], "chr1A_f3": seqs["m"]}
    assert {c.original_name: c.scaffold_exclusion for c in clfs} == {
        "a": None, "b": None, "m": "telomere_inward",
    }


def test_builtin_scaffold_leaves_out_contig_beyond_a_telomere(tmp_path, monkeypatch):
    """Without RagTag, a short contig the reference order puts past the
    telomere of a longer piece is written on its own."""
    monkeypatch.setattr(scaffolding, "have_exe", lambda exe: False)
    seqs, clfs, kwargs = _split_chromosome(tmp_path)
    seqs["f"] = _seq(100, 16)
    kwargs["query_fasta"].write_text("".join(f">{k}\n{v}\n" for k, v in seqs.items()))
    clfs[1] = _clf("b", "chr1A_f2", "chrom_assigned", telo=T3)
    clfs.append(_clf("f", "chr1A_f3", "chrom_fragment"))
    kwargs["classifications"] = clfs
    kwargs["best_ref"]["f"] = REF
    kwargs["contig_refs"]["f"] = {REF}
    kwargs["qr_ref_ranges"][("f", REF)] = (20_000_000, 20_400_000)
    kwargs["macro_block_rows"].append(_row("f", "+", 0, 100, 20_000_000, 20_400_000))
    scaffolded, agp, _ = scaffold_chromosomes(
        contig_orientations={"a": True, "b": False, "f": False},
        work_dir=tmp_path / "s", **kwargs,
    )
    assert scaffolded == {"chr1A": seqs["a"] + "N" * 5 + seqs["b"], "chr1A_f3": seqs["f"]}
    assert {c.original_name: c.scaffold_exclusion for c in clfs} == {
        "a": None, "b": None, "f": "beyond_telomere",
    }


def test_two_telomere_rdna_contig_is_written_on_its_own(tmp_path, monkeypatch):
    """An rDNA contig scaffolded with include_rdna that has telomeres at both
    ends is not joined, and stays in the scaffold set."""
    monkeypatch.setattr(scaffolding, "have_exe", lambda exe: False)
    seqs, clfs, kwargs = _split_chromosome(tmp_path)
    clfs.append(_clf("t", "contig_7", "rDNA", telo=BOTH))
    kwargs["best_ref"]["t"] = REF
    kwargs["contig_refs"]["t"] = {REF}
    kwargs["qr_ref_ranges"][("t", REF)] = (20_000_000, 23_000_000)
    kwargs["macro_block_rows"].append(_row("t", "+", 0, 300, 20_000_000, 23_000_000))
    scaffolded, _, _ = scaffold_chromosomes(
        contig_orientations={"a": True, "b": False, "t": False},
        work_dir=tmp_path / "s", include_rdna=True, **kwargs,
    )
    assert scaffolded == {"chr1A": seqs["a"] + "N" * 5 + seqs["b"], "contig_7": seqs["t"]}
    assert clfs[-1].scaffold_exclusion == "telomere_inward"
