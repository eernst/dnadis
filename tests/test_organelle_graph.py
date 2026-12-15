"""Tests for the chrM master circle (detection/organelle_graph.py)."""
from __future__ import annotations

import random

import pytest

from dnadis.alignment.external_tools import get_minimap2_exe
from dnadis.detection.organelle_graph import (
    GraphSettings,
    MasterCircle,
    build_dbg,
    build_master_circle,
    homogenize,
    master_circle_inputs,
    no_circle_reason,
    rc,
)
from dnadis.models import ContigClassification, OrganelleCalls, OrganelleHit

needs_minimap2 = pytest.mark.skipif(get_minimap2_exe() is None, reason="minimap2 not on PATH")


def _have_scipy() -> bool:
    try:
        import scipy.optimize  # noqa: F401
    except ImportError:
        return False
    return True


# the integer program (min_circulation); input selection and outputs need none
needs_scipy = pytest.mark.skipif(not _have_scipy(), reason="scipy not installed")

K = 101
SETTINGS = GraphSettings(k=K)


def _rand(rng, n):
    return "".join(rng.choice("ACGT") for _ in range(n))


def _same_circle(a: str, b: str) -> bool:
    return len(a) == len(b) and (a in b + b or rc(a) in b + b)


@pytest.fixture
def genome():
    """A 'mitogenome' A R B R C: a 3 kb direct repeat R in two copies."""
    rng = random.Random(7)
    a, b, c, r = (_rand(rng, n) for n in (6000, 5000, 4000, 3000))
    return dict(a=a, b=b, c=c, r=r, seq=a + r + b + r + c)


@needs_minimap2
@needs_scipy
def test_overlong_walk_becomes_one_copy(tmp_path, genome):
    """A contig that walks the genome 1.5 times is reduced to one copy; the
    repeat is passed twice, as the genome holds it."""
    g = genome["seq"]
    walk = g + g[: len(g) // 2]
    circle = build_master_circle("chrM", {"ctg": walk}, set(), {"chrM": g},
                                 tmp_path / "og", threads=2, settings=SETTINGS,
                                 tables_prefix=tmp_path / "asm")
    assert circle is not None
    assert _same_circle(circle.sequence, g)
    assert circle.sequence.startswith(g[:1000])          # reference strand and start
    assert sorted(circle.repeats.values()) == [2]
    assert circle.reads is False and circle.input_containment["ctg"] > 0.999
    assert "circle;len=" in circle.summary() and "reads=no" in circle.summary()
    assert (tmp_path / "asm.chrM_graph.nodes.tsv").read_text().startswith("node\t")


@needs_minimap2
@needs_scipy
def test_partial_set_joined_through_the_repeat(tmp_path, genome):
    """Two contigs that each end inside a copy of R make one circle."""
    g = genome
    ctg1 = g["a"] + g["r"] + g["b"] + g["r"][:1500]
    ctg2 = g["r"][1000:] + g["c"] + g["a"][:500]
    circle = build_master_circle("chrM", {"m1": ctg1, "m2": ctg2}, set(), {"chrM": g["seq"]},
                                 tmp_path / "og", threads=2, settings=SETTINGS)
    assert circle is not None and _same_circle(circle.sequence, g["seq"])


@needs_minimap2
@needs_scipy
def test_cached_circle_and_missing_alignment(tmp_path, genome):
    """The cache is reused for the same inputs; a run that expects reads
    but has lost the alignment does not reuse a circle built without them."""
    g = genome["seq"]
    args = ("chrM", {"ctg": g + g[:4000]}, set(), {"chrM": g}, tmp_path / "og")
    first = build_master_circle(*args, settings=SETTINGS)
    again = build_master_circle(*args, settings=SETTINGS)
    assert again == first
    assert no_circle_reason(tmp_path / "og", "chrM") is None
    assert build_master_circle(*args, settings=SETTINGS, reads_expected=True) is None
    assert "alignment is gone" in no_circle_reason(tmp_path / "og", "chrM")


@needs_minimap2
@needs_scipy
def test_no_closed_walk_reason_recorded_and_cached(tmp_path, genome):
    """Two contigs that share no k-mer cannot close: the reason is recorded
    for the caller, and again when the cached result is reused."""
    g = genome
    args = ("chrM", {"x": g["a"], "y": g["c"]}, set(), {"chrM": g["seq"]}, tmp_path / "og")
    assert build_master_circle(*args, settings=SETTINGS) is None
    why = no_circle_reason(tmp_path / "og", "chrM")
    assert why.startswith("no closed walk") and "no reads" in why
    (tmp_path / "og" / "chrM.no_circle.txt").unlink()
    assert build_master_circle(*args, settings=SETTINGS) is None
    assert no_circle_reason(tmp_path / "og", "chrM") == why


def test_empty_branch_bubble_is_merged():
    """A tandem array exactly k-1 bp long in one allele and one unit longer
    in the other: the short allele is a direct link (no unitig of its own)."""
    rng = random.Random(1)
    unit = _rand(rng, 37)
    arr = unit * 10
    left, right = _rand(rng, 3000), _rand(rng, 3000)
    seqs = {"x": left + arr[:K - 1] + right, "y": left + arr[:K - 1 + 37] + right,
            "z": left + arr[:K - 1 + 37] + right}
    assert len(build_dbg(seqs, set(), K).length) == 3
    out, g, log = homogenize(seqs, set(), K, 0.01)
    assert len(g.length) == 1
    assert {len(s) for s in out.values()} == {len(seqs["y"])}
    assert any("direct link" in e for e in log)


def _hit(org, ratio, status, ref_cov=0.5):
    return OrganelleHit(org, 1.0, 0.999, ratio, ref_cov, status)


def _clf(name, cls, length=1000):
    return ContigClassification(
        original_name=name, new_name="", classification=cls, reversed=False,
        cobiont_taxid=None, cobiont_sci=None, assigned_ref_id=None,
        ref_gene_proportion=None, contig_len=length,
    )


def test_inputs_partial_set_and_other_genomes():
    calls = OrganelleCalls(
        partial={"chrM": ["m1", "m2"]},
        hits={"m1": _hit("chrM", 0.6, "partial"), "m2": _hit("chrM", 0.5, "partial"),
              "f1": _hit("chrM", 0.2, "debris"), "x1": _hit("chrM", 0.9, "debris"),
              "n1": _hit("chrM", 0.1, "debris"), "c1": _hit("chrC", 1.0, "complete")},
        other_genomes={"chrM": ["x1"]},
    )
    clfs = [_clf("m1", "organelle_partial"), _clf("m2", "organelle_partial"),
            _clf("f1", "organelle_fragment"), _clf("x1", "organelle_fragment"),
            _clf("n1", "chrom_assigned"), _clf("c1", "organelle_complete")]
    # other genome (x1), a contig classified as nuclear (n1) and chrC left out
    assert master_circle_inputs(calls, clfs, "chrM", 1.2) == ("m1", ["f1", "m1", "m2"])


def test_inputs_complete_contig_needs_length_ratio():
    calls = OrganelleCalls(chrM_contig="m1", hits={"m1": _hit("chrM", 1.1, "complete")})
    clfs = [_clf("m1", "organelle_complete")]
    assert master_circle_inputs(calls, clfs, "chrM", 1.2) is None
    calls.hits["m1"].length_ratio = 1.5
    assert master_circle_inputs(calls, clfs, "chrM", 1.2) == ("m1", ["m1"])
    assert master_circle_inputs(OrganelleCalls(), clfs, "chrM", 1.2) is None


def _circle(seq):
    return MasterCircle(
        organelle="chrM", sequence=seq, inputs=["m1", "m2"], n_nodes=3, edits=0, reads=True,
        single_copy_depth=100.0, removed=[], left_out=[], repeats={"u1": 2}, over_cap={},
        configurations=1, ref_coverage=0.97, query_coverage=0.99, blocks=2, reverse=False,
        rotation=0, input_containment={"m1": 1.0, "m2": 1.0},
    )


def test_apply_circle_and_write_fastas(tmp_path):
    """The first partial member carries the circle as chrM; the other member
    becomes a fragment; the carrier is written whole as chrM_walk."""
    from dnadis.classification.classifier import apply_master_circle, assign_contig_names
    from dnadis.output.fasta_output import write_classified_fastas

    seqs = {"m1": "ACGT" * 60, "m2": "TTGCA" * 40, "q1": "GATC" * 30}
    fa = tmp_path / "q.fa"
    fa.write_text("".join(f">{k}\n{v}\n" for k, v in seqs.items()))
    calls = OrganelleCalls(partial={"chrM": ["m1", "m2"]},
                           hits={"m1": _hit("chrM", 0.6, "partial"),
                                 "m2": _hit("chrM", 0.5, "partial")})
    clfs = [_clf("m1", "organelle_partial", 240), _clf("m2", "organelle_partial", 200),
            _clf("q1", "unplaced", 120)]
    clfs[0].new_name, clfs[1].new_name = "chrM_1", "chrM_2"
    circle_seq = "CCGGA" * 50
    apply_master_circle(clfs, calls, "chrM", "m1", _circle(circle_seq), ref_len=200)
    assign_contig_names(clfs, {k: len(v) for k, v in seqs.items()}, None, overwrite=True)
    by = {c.original_name: c for c in clfs}
    assert (by["m1"].classification, by["m1"].new_name) == ("organelle_complete", "chrM")
    assert by["m1"].organelle_graph.startswith("circle;len=250;")
    assert by["m1"].organelle_len_ratio == pytest.approx(1.25)
    assert by["m2"].classification == "organelle_fragment" and by["m2"].new_name != "chrM_2"
    assert calls.chrM_contig == "m1" and "chrM" not in calls.partial and "m2" in calls.debris

    paths = write_classified_fastas(fa, clfs, {}, tmp_path / "asm", compress=False,
                                    constructed={"m1": circle_seq})

    def read(p):
        out, name = {}, None
        for line in open(p):
            if line.startswith(">"):
                name = line[1:].split()[0]
                out[name] = ""
            else:
                out[name] += line.strip()
        return out

    assert read(paths["organelles"]) == {"chrM": circle_seq}
    frags = read(paths["organelle_fragments"])
    assert frags["chrM_walk"] == seqs["m1"]
    assert frags[by["m2"].new_name] == seqs["m2"]


@needs_minimap2
@needs_scipy
def test_reads_from_bam_set_copy_number(tmp_path, genome):
    """With reads, a node far below the median depth is removed: a contig's
    private 6 kb insertion that no read supports is not in the circle."""
    pysam = pytest.importorskip("pysam")
    g = genome
    rng = random.Random(3)
    junk = _rand(rng, 6000)
    ctg = g["a"] + g["r"] + g["b"] + g["r"] + g["c"]
    ctg_ins = g["a"] + g["r"] + g["b"][:2500] + junk + g["b"][2500:]
    # reads: 2 kb windows along the genome circle, every 100 bp, as if
    # aligned (unsorted coordinates are fine for fetch after indexing)
    circ = g["seq"] + g["seq"][:2000]
    bam = tmp_path / "reads.bam"
    header = {"HD": {"VN": "1.6", "SO": "coordinate"},
              "SQ": [{"SN": "ctg", "LN": len(ctg)}, {"SN": "ins", "LN": len(ctg_ins)}]}
    with pysam.AlignmentFile(str(bam), "wb", header=header) as out:
        for i, pos in enumerate(range(0, len(g["seq"]), 100)):
            r = pysam.AlignedSegment(out.header)
            r.query_name = f"r{i}"
            r.query_sequence = circ[pos:pos + 2000]
            r.reference_id, r.reference_start = 0, min(pos, len(ctg) - 2000)
            r.cigar = [(0, 2000)]
            r.mapping_quality = 60
            out.write(r)
    pysam.index(str(bam))
    circle = build_master_circle("chrM", {"ctg": ctg, "ins": ctg_ins}, {"ctg"},
                                 {"chrM": g["seq"]}, tmp_path / "og", threads=2,
                                 settings=GraphSettings(k=K, min_aln=500),
                                 bam=bam, read_preset="map-ont",
                                 tables_prefix=tmp_path / "asm")
    assert circle is not None and circle.reads
    assert _same_circle(circle.sequence, g["seq"])
    assert circle.removed
    nodes = (tmp_path / "asm.chrM_graph.nodes.tsv").read_text()
    assert "removed_unsupported" in nodes
    assert not (tmp_path / "og" / "chrM.reads.fa.gz").exists()


def _run_hook(tmp_path, genome, max_input_ratio=4.0):
    """_attach_master_circle() on a two-contig partial set."""
    import argparse

    from dnadis.cli import _attach_master_circle
    from dnadis.models import ReferenceContext
    from dnadis.utils.distributed import LocalExecutor

    g = genome
    seqs = {"m1": g["a"] + g["r"] + g["b"] + g["r"][:1500],
            "m2": g["r"][1000:] + g["c"] + g["a"][:500]}
    fa = tmp_path / "q.fa"
    fa.write_text("".join(f">{k}\n{v}\n" for k, v in seqs.items()))
    ref = tmp_path / "chrM_ref.fa"
    ref.write_text(f">chrM\n{g['seq']}\n")
    calls = OrganelleCalls(partial={"chrM": ["m1", "m2"]},
                           hits={"m1": _hit("chrM", 0.6, "partial"),
                                 "m2": _hit("chrM", 0.5, "partial")})
    clfs = [_clf("m1", "organelle_partial", len(seqs["m1"])),
            _clf("m2", "organelle_partial", len(seqs["m2"]))]
    ctx = ReferenceContext.__new__(ReferenceContext)
    ctx.chrM_ref, ctx.chrC_ref = ref, None
    args = argparse.Namespace(chrM_circle_min_ratio=1.2, chrM_circle_max_input_ratio=max_input_ratio,
                              organelle_graph_k=K, organelle_repeat_max_div=0.01,
                              reads_type="lrhq", threads=2)
    _attach_master_circle(args, calls, clfs, fa, ctx, tmp_path, tmp_path / "asm", set(),
                          None, False, LocalExecutor(), None)
    return calls, clfs


@needs_minimap2
@needs_scipy
def test_attach_master_circle_from_cli(tmp_path, genome):
    """The phase 12 hook: a partial set gets the circle, logged and applied."""
    g = genome
    calls, clfs = _run_hook(tmp_path, genome)
    assert "chrM" in calls.circles and calls.chrM_contig == "m1"
    assert _same_circle(calls.circles["chrM"].sequence, g["seq"])
    assert clfs[0].classification == "organelle_complete"
    assert clfs[1].classification == "organelle_fragment"


def test_attach_skips_inputs_over_the_size_limit(tmp_path, genome):
    """Contigs totaling more than --chrM-circle-max-input-ratio x the
    reference get no circle (no graph is built); the call stays."""
    calls, clfs = _run_hook(tmp_path, genome, max_input_ratio=0.5)
    assert not calls.circles
    assert [c.classification for c in clfs] == ["organelle_partial", "organelle_partial"]
    assert not (tmp_path / "organelle_graph").exists()


def _write_bam(path, contigs, reads, index):
    """A BAM with *reads* [(name, seq, contig index, start)] as 1-block
    alignments."""
    pysam = pytest.importorskip("pysam")
    header = {"HD": {"VN": "1.6", "SO": "coordinate"},
              "SQ": [{"SN": n, "LN": ln} for n, ln in contigs]}
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        for name, seq, ref_id, start in reads:
            r = pysam.AlignedSegment(out.header)
            r.query_name, r.query_sequence = name, seq
            r.reference_id, r.reference_start = ref_id, start
            r.cigar = [(0, len(seq))]
            r.mapping_quality = 60
            out.write(r)
    if index:
        pysam.index(str(path))


def test_reads_from_an_unindexed_bam(tmp_path):
    """An aligned --reads BAM without an index is read whole."""
    from dnadis.detection.organelle_graph import extract_organelle_reads

    bam = tmp_path / "reads.bam"
    _write_bam(bam, [("m1", 5000), ("n1", 5000)],
               [("r1", "ACGT" * 250, 0, 0), ("r2", "ACGT" * 250, 0, 2000),
                ("r3", "ACGT" * 250, 1, 0)], index=False)
    assert extract_organelle_reads(bam, ["m1"], tmp_path / "r.fa.gz") == 2


@needs_minimap2
@needs_scipy
def test_unreadable_bam_builds_the_circle_without_reads(tmp_path, genome):
    """A read file that cannot be read leaves the circle without read
    support instead of losing it, and is not cached as read-supported."""
    g = genome["seq"]
    bad = tmp_path / "reads.bam"
    bad.write_text("not a BAM\n")
    circle = build_master_circle("chrM", {"ctg": g + g[:4000]}, set(), {"chrM": g},
                                 tmp_path / "og", settings=SETTINGS, bam=bad,
                                 reads_expected=True)
    assert circle is not None and circle.reads is False
    assert _same_circle(circle.sequence, g)
    # the alignment later gone: the circle above was not read-supported
    assert build_master_circle("chrM", {"ctg": g + g[:4000]}, set(), {"chrM": g},
                               tmp_path / "og", settings=SETTINGS,
                               reads_expected=True) is None


def test_containment_ignores_case():
    """Soft-masked (lowercase) inputs are contained in the uppercase circle."""
    from dnadis.detection.organelle_graph import kmer_containment

    rng = random.Random(5)
    s = _rand(rng, 2000)
    soft = s[:500] + s[500:1500].lower() + s[1500:]
    assert kmer_containment(s, {"x": soft})["x"] == pytest.approx(1.0)


@needs_minimap2
@needs_scipy
def test_fragment_dead_end_is_optional_without_reads(tmp_path, genome):
    """Without reads, sequence only a fragment holds (here a unique tail, a
    dead end) is optional, so the partial set still closes."""
    g = genome
    rng = random.Random(11)
    contigs = {"m1": g["a"] + g["r"] + g["b"] + g["r"][:1500],
               "m2": g["r"][1000:] + g["c"] + g["a"][:500],
               "f1": g["c"][1000:3000] + _rand(rng, 3000)}
    args = ("chrM", contigs, set(), {"chrM": g["seq"]})
    assert build_master_circle(*args, tmp_path / "all", settings=SETTINGS) is None
    circle = build_master_circle(*args, tmp_path / "core", settings=SETTINGS,
                                 core={"m1", "m2"})
    assert circle is not None and _same_circle(circle.sequence, g["seq"])
    assert circle.left_out and circle.identity == pytest.approx(1.0)


@needs_scipy
def test_integer_program_time_limit(genome):
    """No time left: no solution rather than an unbounded solve."""
    from dnadis.detection.organelle_graph import min_circulation

    g = build_dbg({"c": genome["seq"]}, {"c"}, K)
    segs = sorted(g.length)
    assert min_circulation(g, segs) is not None
    assert min_circulation(g, segs, time_limit=0) is None


def test_attach_setup_failure_keeps_the_call(tmp_path):
    """An error before the build (here an empty chrM reference) is logged
    and leaves the partial set as called."""
    import argparse

    from dnadis.cli import _attach_master_circle
    from dnadis.models import ReferenceContext
    from dnadis.utils.distributed import LocalExecutor

    fa = tmp_path / "q.fa"
    fa.write_text(">m1\nACGT\n>m2\nACGT\n")
    ref = tmp_path / "chrM_ref.fa"
    ref.write_text("")
    calls = OrganelleCalls(partial={"chrM": ["m1", "m2"]},
                           hits={"m1": _hit("chrM", 0.6, "partial"),
                                 "m2": _hit("chrM", 0.5, "partial")})
    clfs = [_clf("m1", "organelle_partial"), _clf("m2", "organelle_partial")]
    ctx = ReferenceContext.__new__(ReferenceContext)
    ctx.chrM_ref, ctx.chrC_ref = ref, None
    args = argparse.Namespace(chrM_circle_min_ratio=1.2, chrM_circle_max_input_ratio=4.0,
                              organelle_graph_k=K, organelle_repeat_max_div=0.01,
                              reads_type="lrhq", threads=2)
    _attach_master_circle(args, calls, clfs, fa, ctx, tmp_path, tmp_path / "asm", set(),
                          None, False, LocalExecutor(), None)
    assert not calls.circles and calls.partial["chrM"] == ["m1", "m2"]
    assert [c.classification for c in clfs] == ["organelle_partial", "organelle_partial"]


@needs_minimap2
@needs_scipy
def test_fragment_only_sequence_kept_when_the_circle_closes(tmp_path, genome):
    """Without reads, sequence only a fragment holds stays required while a
    circle through every node exists: here B, which the call's contig
    skips by passing from R straight to C."""
    g = genome
    contigs = {"m1": g["a"] + g["r"] + g["c"] + g["a"][:500],
               "f1": g["r"][-1000:] + g["b"] + g["r"][:1000]}
    circle = build_master_circle("chrM", contigs, set(), {"chrM": g["seq"]}, tmp_path,
                                 settings=SETTINGS, core={"m1"})
    assert circle is not None and _same_circle(circle.sequence, g["seq"])
    assert not circle.left_out


def test_master_circle_reads_choice(tmp_path):
    """The depth step's alignment only when it ran this run; an aligned
    --reads input also with --skip-depth."""
    from dnadis.cli import _master_circle_reads

    fq, bam, aligned = tmp_path / "r.fq.gz", tmp_path / "aligned_reads.sorted.bam", tmp_path / "a.bam"
    assert _master_circle_reads(fq, False, bam) == (bam, True)
    assert _master_circle_reads(fq, False, None) == (None, True)
    assert _master_circle_reads(fq, True, bam) == (None, False)      # left by an earlier run
    assert _master_circle_reads(aligned, True, aligned) == (aligned, False)
    assert _master_circle_reads(None, False, None) == (None, False)
