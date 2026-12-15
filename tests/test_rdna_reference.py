"""--rdna-ref: bundled 45S references by name, or a FASTA path."""
from __future__ import annotations

import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from dnadis.detection.rdna import (
    RDNA_DATA_DIR,
    RDNA_REF_PRESETS,
    prepare_rdna_reference,
)
from dnadis.utils.sequence_utils import read_fasta_sequences


@pytest.mark.parametrize("arg,name", [
    (None, "athal-45s-ref.fa"),
    ("default", "athal-45s-ref.fa"),
    ("arabidopsis", "athal-45s-ref.fa"),
    ("human", "human-45s-ref.fa"),
    ("Human", "human-45s-ref.fa"),
    (Path("human"), "human-45s-ref.fa"),  # TOML config values arrive as Path
])
def test_presets(arg, name, tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    assert prepare_rdna_reference(arg) == RDNA_DATA_DIR / name


def test_file_wins_over_preset_name(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    (tmp_path / "human").write_text(">x\nACGT\n")
    assert prepare_rdna_reference("human") == Path("human")
    fa = tmp_path / "own.fa"
    fa.write_text(">x\nACGT\n")
    assert prepare_rdna_reference(str(fa)) == fa


def test_unknown_name_returns_none(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    assert prepare_rdna_reference("mouse") is None


@pytest.mark.parametrize("preset", sorted(RDNA_REF_PRESETS))
def test_bundled_references_and_features_agree(preset):
    """Each bundled FASTA holds one unit, and its features TSV lies within it
    with the rRNA genes in 5' to 3' order."""
    fa = RDNA_DATA_DIR / RDNA_REF_PRESETS[preset].fasta
    seqs = read_fasta_sequences(fa)
    assert len(seqs) == 1
    length = len(next(iter(seqs.values())))
    feats = {}
    for line in fa.with_name(fa.name.replace("-ref.fa", "-features.tsv")).read_text().splitlines():
        if line and not line.startswith("#"):
            name, start, end = line.split("\t")
            feats[name] = (int(start), int(end))
    assert all(1 <= s <= e <= length for s, e in feats.values())
    large = "28S" if "28S" in feats else "25S"
    assert feats["18S"][1] < feats["5.8S"][0] < feats[large][0]


def test_period_bounds_by_reference(tmp_path):
    from dnadis.detection.rdna import rdna_period_bounds
    from dnadis.detection.rdna_consensus import DEFAULT_PERIOD_BOUNDS
    assert rdna_period_bounds(prepare_rdna_reference("human")) == (30_000, 60_000)
    assert rdna_period_bounds(prepare_rdna_reference("arabidopsis")) == DEFAULT_PERIOD_BOUNDS
    fa = tmp_path / "own.fa"
    fa.write_text(">x\nACGT\n")
    assert rdna_period_bounds(fa) == DEFAULT_PERIOD_BOUNDS
    assert rdna_period_bounds(None) == DEFAULT_PERIOD_BOUNDS


def test_period_detected_within_bounds(tmp_path):
    """A 45 kb tandem unit is found with human bounds; with plant bounds no
    recurrence falls in range and the fallback stays inside them."""
    import random
    from dnadis.detection.rdna_consensus import _detect_repeat_period
    rng = random.Random(1)
    unit = "".join(rng.choice("ACGT") for _ in range(45_000))
    fa = tmp_path / "regions.fa"
    fa.write_text(">array\n" + unit * 3 + "\n")
    assert abs(_detect_repeat_period(fa, 30_000, 60_000) - 45_000) <= 100
    assert _detect_repeat_period(fa, 5_000, 25_000) == 10_000
    assert _detect_repeat_period(fa, 50_000, 70_000) == 60_000


def test_features_path():
    from dnadis.detection.rdna import rdna_features_path
    assert rdna_features_path(prepare_rdna_reference("human")) == RDNA_DATA_DIR / "human-45s-features.tsv"
    assert rdna_features_path(prepare_rdna_reference("arabidopsis")) == RDNA_DATA_DIR / "athal-45s-features.tsv"
    assert rdna_features_path(Path("own.fa")) is None
    assert rdna_features_path(prepare_rdna_reference("human"), "mine.tsv") == Path("mine.tsv")


def test_read_features_drops_ets_and_is_zero_based():
    from dnadis.detection.rdna_consensus import read_rdna_features
    feats = read_rdna_features(RDNA_DATA_DIR / "human-45s-features.tsv")
    assert [f.name for f in feats] == ["18S", "ITS1", "5.8S", "ITS2", "28S"]
    assert (feats[0].start, feats[0].end) == (3657, 5526)


@pytest.mark.skipif(not __import__("shutil").which("blastn"), reason="needs blastn")
@pytest.mark.parametrize("reverse", [False, True])
def test_transfer_features_onto_consensus(tmp_path, reverse):
    """Features of the seed reference land at the same place in a consensus
    that carries the reference after 1 kb of other sequence (either strand)."""
    import random
    from dnadis.detection.rdna_consensus import transfer_reference_features
    from dnadis.models import RdnaSubFeature
    from dnadis.utils.sequence_utils import reverse_complement
    rng = random.Random(7)
    rand = lambda n: "".join(rng.choice("ACGT") for _ in range(n))
    ref = rand(4000)
    ref_fa = tmp_path / "ref.fa"
    ref_fa.write_text(">ref\n" + ref + "\n")
    cons = rand(1000) + ref + rand(2000)
    if reverse:
        cons = reverse_complement(cons)
    feats = [RdnaSubFeature("18S", 500, 1500), RdnaSubFeature("28S", 2000, 3800)]
    placed = transfer_reference_features(ref_fa, feats, cons, tmp_path / "w")
    if reverse:
        n = len(cons)
        want = sorted((n - 1000 - e, n - 1000 - s) for s, e in ((500, 1500), (2000, 3800)))
    else:
        want = [(1500, 2500), (3000, 4800)]
    assert [(f.start, f.end) for f in placed] == want


def test_gene_start_offset():
    """A consensus starting inside 25S is rotated to start at 18S (or, with
    the genes on the reverse strand, to end there); one that already does,
    has no 18S, or is not one period long, is not rotated."""
    from dnadis.detection.rdna_consensus import _gene_start_offset
    from dnadis.models import RdnaSubFeature as F
    split = [F("25S", 0, 1661), F("18S", 8377, 10186), F("5.8S", 10492, 10648)]
    assert _gene_start_offset(split, 12680, 12678) == 8377
    rev = [F("25S", 2000, 7000), F("5.8S", 7400, 7550), F("18S", 8000, 9800)]
    assert _gene_start_offset(rev, 12680, 12678) == 9800
    assert _gene_start_offset([F("18S", 0, 1800), F("5.8S", 2100, 2250)], 12680, 12678) == 0
    assert _gene_start_offset([F("5.8S", 10492, 10648)], 12680, 12678) == 0
    assert _gene_start_offset(split, 25360, 12678) == 0


def test_gene_start_offset_across_the_cut():
    """The strand is read around the circle: a cut between 18S and 5.8S, or
    only 18S and 25S placed, still gives the right rotation."""
    from dnadis.detection.rdna_consensus import _gene_start_offset
    from dnadis.models import RdnaSubFeature as F
    L = 12680
    fwd_cut_its = [F("5.8S", 300, 460), F("25S", 700, 4100), F("18S", 10900, 12500)]
    assert _gene_start_offset(fwd_cut_its, L, L) == 10900
    rev_cut_its = [F("18S", 180, 1980), F("25S", 8580, 11980), F("5.8S", 12220, 12380)]
    assert _gene_start_offset(rev_cut_its, L, L) == 1980
    assert _gene_start_offset([F("25S", 2000, 7000), F("18S", 8000, 9800)], L, L) == 9800
    assert _gene_start_offset([F("18S", 3000, 4800), F("25S", 5100, 8500)], L, L) == 3000


def test_shift_features():
    from dnadis.detection.rdna_consensus import _shift_features
    from dnadis.models import RdnaSubFeature as F
    out = _shift_features([F("25S", 0, 1661), F("18S", 8377, 10186), F("x", 8000, 9000)], 8377, 12680)
    got = {f.name: (f.start, f.end) for f in out}
    assert got["18S"] == (0, 1809)
    assert got["25S"] == (4303, 5964)
    assert got["x"] == (0, 623)   # split by the new ends (377 + 623 bp): larger piece kept


def test_read_features_skips_header_and_bad_rows(tmp_path, caplog):
    from dnadis.detection.rdna_consensus import read_rdna_features
    tsv = tmp_path / "f.tsv"
    tsv.write_text("feature\tstart\tend\n18S\t10\t20\nbad row\n5.8S\t40\t30\n25S\t50\t90\n")
    feats = read_rdna_features(tsv)
    assert [(f.name, f.start, f.end) for f in feats] == [("18S", 9, 20), ("25S", 49, 90)]
    assert read_rdna_features(tmp_path / "missing.tsv") == []


@pytest.mark.skipif(not __import__("shutil").which("blastn"), reason="needs blastn")
def test_transfer_extends_partial_feature_and_uses_first_sequence(tmp_path):
    """A feature whose end lies in an unaligned (divergent) stretch keeps
    its full length; HSPs of a second reference sequence are ignored."""
    import gzip
    import random
    from dnadis.detection.rdna_consensus import transfer_reference_features
    from dnadis.models import RdnaSubFeature
    rng = random.Random(3)
    rand = lambda n: "".join(rng.choice("ACGT") for _ in range(n))
    ref = rand(4000)
    other = rand(4000)
    ref_fa = tmp_path / "ref.fa.gz"
    with gzip.open(ref_fa, "wt") as fh:
        fh.write(">ref\n" + ref + "\n>other\n" + other + "\n")
    # Consensus: ref[0:3000] diverges after 3000 (random), then a copy of the
    # second sequence's first 3 kb, which a pooled transfer could map through.
    cons = rand(500) + ref[:3000] + rand(1000) + other[:3000]
    feats = [RdnaSubFeature("25S", 2500, 3500)]
    placed = transfer_reference_features(ref_fa, feats, cons, tmp_path / "w")
    assert [(f.start, f.end) for f in placed] == [(3000, 4000)]


def test_setup_errors(tmp_path, monkeypatch):
    import dnadis.utils.io_utils as io
    from dnadis.detection.rdna import rdna_setup_error
    own = tmp_path / "own.fa"
    own.write_text(">x\nACGT\n")
    human = prepare_rdna_reference("human")
    assert "not a file" in rdna_setup_error("humna", None, None, None, True)
    assert "not found" in rdna_setup_error("human", human, str(tmp_path / "no.tsv"), None, True)
    assert "MIN-MAX" in rdna_setup_error("human", human, None, "45kb", True)
    monkeypatch.setattr(io, "have_exe", lambda exe: False)
    assert "Infernal" in rdna_setup_error(str(own), own, None, None, True)
    assert rdna_setup_error(str(own), own, None, None, False) is None      # no consensus step
    assert rdna_setup_error("human", human, None, None, True) is None      # bundled features
    feats = tmp_path / "f.tsv"
    feats.write_text("18S\t1\t10\n")
    assert rdna_setup_error(str(own), own, str(feats), None, True) is None
    monkeypatch.setattr(io, "have_exe", lambda exe: True)
    assert rdna_setup_error(str(own), own, None, None, True) is None
    assert rdna_setup_error(None, prepare_rdna_reference(None), None, None, True) is None


def test_unit_range_override():
    from dnadis.detection.rdna import parse_unit_range, rdna_period_bounds
    assert parse_unit_range("30000-60,000") == (30000, 60000)
    with pytest.raises(ValueError):
        parse_unit_range("60000-30000")
    assert rdna_period_bounds(prepare_rdna_reference("arabidopsis"), "30000-60000") == (30000, 60000)


@pytest.mark.skipif(not __import__("shutil").which("blastn"), reason="needs blastn")
def test_consensus_rotates_and_drops_igs_only_loci(tmp_path, monkeypatch):
    """End to end without Infernal: a tandem array cut inside 25S gives a
    consensus rotated to start at 18S (genes placed from the reference's
    feature TSV), and an IGS element that also occurs outside the array
    gives no loci or array there."""
    import random
    import dnadis.detection.rdna_consensus as rc
    from dnadis.detection.rdna import detect_rdna_contigs
    monkeypatch.setattr(rc, "annotate_sub_features_infernal", lambda **kw: [])
    rng = random.Random(11)
    rand = lambda n: "".join(rng.choice("ACGT") for _ in range(n))
    alu = rand(300)
    genes = rand(1800) + rand(300) + rand(160) + rand(250) + rand(3400)   # 18S ITS1 5.8S ITS2 25S
    unit = rand(500) + genes + rand(2000) + alu + rand(2290)              # 11,000 bp
    array = unit[5000:] + unit * 6
    flank = rand(100_000)
    tail = "".join(rand(20_000) + alu for _ in range(3)) + rand(20_000)
    contig = flank + array + tail
    qfa = tmp_path / "q.fa"
    qfa.write_text(">ctg\n" + contig + "\n")
    ref = tmp_path / "ref.fa"
    ref.write_text(">ref\n" + unit[:6500] + "\n")
    feats = tmp_path / "ref.tsv"
    feats.write_text("18S\t501\t2300\nITS1\t2301\t2600\n5.8S\t2601\t2760\nITS2\t2761\t3010\n25S\t3011\t6410\n")
    lengths = {"ctg": len(contig)}
    _, _, hits = detect_rdna_contigs(qfa, lengths, ref, tmp_path / "seed", 2, 0.5, set())
    cons, loci, arrays = rc.build_rdna_consensus(
        query_fasta=qfa, query_lengths=lengths, rdna_hit_intervals=hits, seed_ref_path=ref,
        work_dir=tmp_path / "cons", threads=2, rdna_ref_features_path=feats,
        period_bounds=(5000, 25000))
    assert cons is not None and abs(cons.length - 11000) <= 50
    by_name = {f.name: f for f in cons.sub_features}
    assert by_name["18S"].start <= 5 and by_name["25S"].end - by_name["18S"].start > 5000
    assert len(arrays) == 1
    array_end = len(flank) + len(array)
    assert all(l.start < array_end for l in loci)


def test_rdna_blast_searches_chromosome_contigs():
    """The rDNA BLAST covers every contig, with or without the consensus
    step: chromosome-level assemblies carry their rDNA arrays on
    chromosomes, and their GC check leaves the arrays out."""
    from dnadis.cli import _rdna_blast_all_contigs
    qry, subset = Path("asm.fa"), Path("work/non_chromosome_contigs.fa")
    assert _rdna_blast_all_contigs(subset, qry)
    # Every contig is already in the subset query (no chromosome contigs).
    assert not _rdna_blast_all_contigs(qry, qry)


def test_excluded_contigs_keep_their_rdna_hits(tmp_path, monkeypatch):
    """A chromosome contig is never rDNA-class, but its hits are returned for
    the consensus."""
    import dnadis.detection.rdna as rdna

    def fake_blast(query_fasta, db_paths, output_path, **kw):
        Path(output_path).write_text(
            "chr13\tref\t99.0\t10000\t0\t0\t1001\t11000\t1\t10000\t0\t1000\t\n"
            "frag\tref\t99.0\t9000\t0\t0\t1\t9000\t1\t9000\t0\t900\t\n")

    monkeypatch.setattr(rdna, "run_makeblastdb", lambda *a, **k: None)
    monkeypatch.setattr(rdna, "run_blastn_megablast", fake_blast)
    contigs, hits, intervals = rdna.detect_rdna_contigs(
        Path("asm.fa"), {"chr13": 10_000_000, "frag": 10_000}, Path("ref.fa"),
        tmp_path, 1, 0.5, exclude_contigs={"chr13"})
    assert contigs == {"frag"} and set(hits) == {"frag"}
    assert intervals["chr13"] == [(1001, 11000)]


def test_megablast_splits_threads_by_query(tmp_path, monkeypatch):
    """Threads must split the queries: the default mode splits the database,
    and a one-sequence database then runs on one thread."""
    from dnadis.detection import blast

    calls = []
    monkeypatch.setattr(blast, "have_exe", lambda name: True)
    monkeypatch.setattr(blast.subprocess, "call", lambda cmd, **kw: calls.append(cmd) or 0)
    query = tmp_path / "q.fa"
    query.write_text(">a\nACGT\n")
    blast.run_blastn_megablast(query, [str(tmp_path / "db")], tmp_path / "out.txt", threads=8)
    cmd = calls[0]
    assert cmd[cmd.index("-num_threads") + 1] == "8"
    assert cmd[cmd.index("-mt_mode") + 1] == "1"


def test_clustering_samples_copies_evenly(tmp_path, monkeypatch):
    """A long array's copies are subsampled evenly before cd-hit-est/MAFFT,
    so a fully assembled NOR does not give MAFFT thousands of units."""
    import dnadis.detection.rdna_consensus as rc
    from dnadis.utils.sequence_utils import read_fasta_sequences, write_fasta

    monkeypatch.setattr(rc, "MAX_CLUSTER_COPIES", 10)
    seen = {}

    def fake_cdhit(input_fasta, **kw):
        seen["names"] = list(read_fasta_sequences(input_fasta))
        return False  # fall through to the BLAST fallback

    monkeypatch.setattr(rc, "run_cdhit_est", fake_cdhit)
    monkeypatch.setattr(rc, "_blast_all_vs_all_central", lambda fa, wd, t: None)
    copies = tmp_path / "copies.fa"
    write_fasta({f"rdna_copy_{i}": "ACGT" * (10 + i) for i in range(100)}, copies)

    seq, method, n = rc.cluster_and_select_exemplar(copies, tmp_path / "work", threads=1)
    assert seen["names"] == [f"rdna_copy_{i}" for i in range(0, 100, 10)]
    assert method == "longest_copy" and n == 10
    assert seq == "ACGT" * 100  # longest of the sample (copy 90)
