"""Telomere calls through tidk, and the caller and motif resolution."""
from __future__ import annotations

import json
import random
from pathlib import Path

import pytest

from dnadis.detection import telomere as tm

_TIDK_OK = (tm.tidk_version() or (0, 0, 0)) >= tm.TIDK_MIN_VERSION
needs_tidk = pytest.mark.skipif(not _TIDK_OK, reason="tidk >= 0.5.0 not installed")


def _random_seq(rng: random.Random, n: int) -> str:
    return "".join(rng.choice("ACGT") for _ in range(n))


def _write_fasta(path: Path, seqs: dict) -> None:
    with path.open("w") as fh:
        for name, seq in seqs.items():
            fh.write(f">{name} description\n")
            for i in range(0, len(seq), 80):
                fh.write(seq[i:i + 80] + "\n")


def _contigs(unit: str = "TTTAGGG") -> dict:
    rng = random.Random(7)
    g = tm.canonical_motif(unit)
    c = tm.reverse_complement(g)
    out5, out3 = c * 150, g * 150
    pad = _random_seq(rng, 1500)

    def body():
        return _random_seq(rng, 30000)

    return {
        "both": out5 + body() + out3,
        "inward": out3 + body() + out5,
        "inset": pad + out5 + body() + out3 + pad,
        "none": body(),
        "one": out5 + body(),
    }


@needs_tidk
def test_tidk_and_builtin_calls_agree(tmp_path):
    fasta = tmp_path / "asm.fa"
    seqs = _contigs()
    _write_fasta(fasta, seqs)

    kw = dict(window_size=10000, min_bp=200, max_offset=1000)
    tidk = tm.detect_telomeres(fasta, motif="TTTAGGG", caller="tidk",
                               work_dir=tmp_path / "tidk", **kw)
    builtin = tm.detect_telomeres(fasta, motif="TTTAGGG", caller="builtin", **kw)
    statuses = {n: (r.telomere_5p_status, r.telomere_3p_status) for n, r in tidk.items()}
    assert statuses == {
        "both": ("present", "present"),
        "inward": ("wrong_strand", "wrong_strand"),
        "inset": ("not_terminal", "not_terminal"),
        "none": ("absent", "absent"),
        "one": ("present", "absent"),
    }
    for name in seqs:
        assert (builtin[name].telomere_5p_status,
                builtin[name].telomere_3p_status) == statuses[name], name
        assert tidk[name].has_5p_telomere == builtin[name].has_5p_telomere
        assert tidk[name].has_3p_telomere == builtin[name].has_3p_telomere
    assert tidk["both"].telomere_3p_bp >= 1000
    assert tidk["inset"].has_5p_telomere and not tidk["inward"].has_5p_telomere

    # Restricted to the contigs asked for
    some = tm.detect_telomeres(fasta, {"both"}, motif="TTTAGGG", caller="tidk",
                               work_dir=tmp_path / "tidk", **kw)
    assert set(some) == {"both"}


@needs_tidk
def test_tidk_finds_the_repeat_unit_from_reference_ends(tmp_path):
    rng = random.Random(11)
    g, c = "TTAGGG", "CCCTAA"
    ref = {f"chr{i}": c * 300 + _random_seq(rng, 40000) + g * 300 for i in range(1, 5)}
    ref["chrC"] = _random_seq(rng, 20000)
    fasta = tmp_path / "ref.fa"
    _write_fasta(fasta, ref)
    cache = tmp_path / "reference" / "reference.ref_telomeres.tsv"
    cache.parent.mkdir()

    unit, calls = tm.reference_telomeres(fasta, cache, motif=None, caller="tidk")
    assert unit == "TTAGGG"
    assert all(calls[f"chr{i}"] == (True, True) for i in range(1, 5))
    assert calls["chrC"] == (False, False)
    assert tm.recorded_motif(tmp_path) == "TTAGGG"
    # Reused from the cache, unit included
    assert tm.reference_telomeres(fasta, cache, motif=None, caller="tidk") == (unit, calls)
    # A given motif is a different setting
    unit2, _ = tm.reference_telomeres(fasta, cache, motif="CCCTAA", caller="tidk")
    assert unit2 == "TTAGGG"
    assert json.loads(Path(str(cache) + ".json").read_text())["motif"] == "CCCTAA"


def test_resolve_telomere_caller(monkeypatch, caplog):
    monkeypatch.setattr(tm, "tidk_version", lambda: None)
    assert tm.resolve_telomere_caller("builtin") == "builtin"
    with caplog.at_level("WARNING"):
        assert tm.resolve_telomere_caller("auto") == "builtin"
    assert "tidk" in caplog.text
    with pytest.raises(RuntimeError):
        tm.resolve_telomere_caller("tidk")
    monkeypatch.setattr(tm, "tidk_version", lambda: (0, 3, 3))
    with pytest.raises(RuntimeError):
        tm.resolve_telomere_caller("tidk")
    monkeypatch.setattr(tm, "tidk_version", lambda: (0, 5, 0))
    assert tm.resolve_telomere_caller("auto") == "tidk"


def test_builtin_reference_calls_without_motif_use_the_default(tmp_path):
    rng = random.Random(3)
    fasta = tmp_path / "ref.fa"
    _write_fasta(fasta, {"chr1": "CCCTAAA" * 100 + _random_seq(rng, 30000) + "TTTAGGG" * 100})
    unit, calls = tm.reference_telomeres(fasta, tmp_path / "t.tsv", motif=None,
                                         caller="builtin")
    assert unit == tm.DEFAULT_TELOMERE_MOTIF
    assert calls == {"chr1": (True, True)}


def test_recorded_motif_missing(tmp_path):
    assert tm.recorded_motif(tmp_path) is None


def test_misjoin_motif_defaults_to_the_recorded_unit(tmp_path):
    from dnadis.misjoin.cli import _telomere_motif

    assert _telomere_motif(None, tmp_path) == tm.DEFAULT_TELOMERE_MOTIF
    rec = tmp_path / "reference" / "reference.ref_telomeres.tsv.json"
    rec.parent.mkdir()
    rec.write_text(json.dumps({"unit": "TTAGGG"}))
    assert _telomere_motif(None, tmp_path) == "TTAGGG"
    assert _telomere_motif("CCCTAAA", tmp_path) == "TTTAGGG"
    assert _telomere_motif("", tmp_path) == ""
