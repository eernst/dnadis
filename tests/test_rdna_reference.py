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
