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

    # Folded back at both ends: the outward array, then its other strand
    # running to the end
    fold5, fold3 = g * 400 + out5, out3 + c * 400
    return {
        "both": out5 + body() + out3,
        "inward": out3 + body() + out5,
        "folded": fold5 + body() + fold3,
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
        "folded": ("fold_back", "fold_back"),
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
    assert tidk["folded"].has_5p_telomere and tidk["folded"].telomere_3p_outward
    assert tidk["folded"].telomere_5p_bp == 1050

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
    with pytest.raises(ValueError):
        tm.resolve_telomere_caller("tdik")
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


def test_recorded_motif_prefers_the_unit_record(tmp_path):
    ref = tmp_path / "reference"
    ref.mkdir()
    (ref / "reference.ref_telomeres.tsv.json").write_text(json.dumps({"unit": "TTAGGG"}))
    assert tm.recorded_motif(tmp_path) == "TTAGGG"
    tm.record_telomere_unit(ref / "reference.telomere_unit.json", "TTTAGGG", given=False)
    assert tm.recorded_motif(tmp_path) == "TTTAGGG"


def test_misjoin_motif_defaults_to_the_recorded_unit(tmp_path):
    from dnadis.misjoin.cli import _telomere_motif

    assert _telomere_motif(None, tmp_path) == tm.DEFAULT_TELOMERE_MOTIF
    rec = tmp_path / "reference" / "reference.ref_telomeres.tsv.json"
    rec.parent.mkdir()
    rec.write_text(json.dumps({"unit": "TTAGGG"}))
    assert _telomere_motif(None, tmp_path) == "TTAGGG"
    assert _telomere_motif("CCCTAAA", tmp_path) == "TTTAGGG"
    assert _telomere_motif("", tmp_path) == ""
    with pytest.raises(SystemExit):
        _telomere_motif("TTNAGGG", tmp_path)


# --- tidk paths with run_tidk_ends replaced -------------------------------

def _fake_ends(table):
    """A run_tidk_ends stand-in: *table* maps the -s unit (None = discovery)
    to (reported unit, {name: (start status, end status)})."""
    seen = []

    def run(fasta, out_dir, prefix, motif, window_size, min_bp, max_offset):
        seen.append((prefix, motif))
        unit, calls = table[motif]
        return tm.TidkEnds(unit=unit, calls={
            n: ((a, 300 if a != "absent" else 0), (b, 300 if b != "absent" else 0))
            for n, (a, b) in calls.items()})
    return run, seen


def _ref_fasta(tmp_path, names):
    fasta = tmp_path / "ref.fa"
    _write_fasta(fasta, {n: "ACGT" * 50 for n in names})
    return fasta


def test_weak_reference_unit_is_checked_against_common_units(tmp_path, monkeypatch, caplog):
    names = [f"chr{i}" for i in range(1, 5)]
    fasta = _ref_fasta(tmp_path, names)
    one = {n: ("absent", "absent") for n in names}
    one["chr1"] = ("present", "absent")
    all_ends = {n: ("present", "present") for n in names}
    run, seen = _fake_ends({
        None: ("AAAAAAC", one),             # an end-enriched repeat, 1 of 8 ends
        "TTTAGGG": ("TTTAGGG", {n: ("absent", "absent") for n in names}),
        "TTAGGG": ("TTAGGG", all_ends),
    })
    monkeypatch.setattr(tm, "run_tidk_ends", run)
    with caplog.at_level("WARNING"):
        unit, calls = tm.reference_telomeres(fasta, tmp_path / "t.tsv", motif=None,
                                             caller="tidk")
    assert unit == "TTAGGG"
    assert calls == {n: (True, True) for n in names}
    assert "1 of 8" in caplog.text
    assert {m for _, m in seen} == {None, "TTTAGGG", "TTAGGG"}


def test_strong_reference_unit_is_kept(tmp_path, monkeypatch):
    names = ["chr1", "chr2"]
    fasta = _ref_fasta(tmp_path, names)
    run, seen = _fake_ends({None: ("CCCTAA", {n: ("present", "absent") for n in names})})
    monkeypatch.setattr(tm, "run_tidk_ends", run)
    unit, _ = tm.reference_telomeres(fasta, tmp_path / "t.tsv", motif=None, caller="tidk")
    assert unit == "TTAGGG" and seen == [("reference", None)]


def test_non_acgt_unit_from_tidk_is_not_used(tmp_path, monkeypatch):
    names = ["chr1", "chr2"]
    fasta = _ref_fasta(tmp_path, names)
    none = {n: ("absent", "absent") for n in names}
    run, _ = _fake_ends({None: ("TTNAGGG", none), "TTTAGGG": ("TTTAGGG", none),
                         "TTAGGG": ("TTAGGG", none)})
    monkeypatch.setattr(tm, "run_tidk_ends", run)
    unit, _ = tm.reference_telomeres(fasta, tmp_path / "t.tsv", motif=None, caller="tidk")
    assert unit == tm.DEFAULT_TELOMERE_MOTIF


def test_given_motif_goes_to_tidk_canonical(tmp_path, monkeypatch):
    fasta = _ref_fasta(tmp_path, ["chr1"])
    run, seen = _fake_ends({"TTTAGGG": ("TTTAGGG", {"chr1": ("present", "present")})})
    monkeypatch.setattr(tm, "run_tidk_ends", run)
    unit, _ = tm.reference_telomeres(fasta, tmp_path / "t.tsv", motif="AAACCCT",
                                     caller="tidk")
    assert unit == "TTTAGGG" and seen == [("reference", "TTTAGGG")]


def _failing(*args, **kwargs):
    raise RuntimeError("tidk ends failed (exit 1): boom")


def test_tidk_failure_falls_back_to_builtin(tmp_path, monkeypatch, caplog):
    fasta = tmp_path / "asm.fa"
    _write_fasta(fasta, _contigs())
    monkeypatch.setattr(tm, "run_tidk_ends", _failing)
    with caplog.at_level("WARNING"):
        res = tm.detect_telomeres(fasta, motif="TTTAGGG", caller="tidk",
                                  work_dir=tmp_path / "w", min_bp=200)
    assert "built-in caller" in caplog.text
    assert (res["both"].telomere_5p_status, res["both"].telomere_3p_status) == \
        ("present", "present")
    assert res["inward"].telomere_5p_status == "wrong_strand"

    cache = tmp_path / "r" / "t.tsv"
    cache.parent.mkdir()
    unit, calls = tm.reference_telomeres(fasta, cache, motif=None, caller="tidk")
    assert unit == tm.DEFAULT_TELOMERE_MOTIF and calls["both"] == (True, True)
    meta = json.loads(Path(str(cache) + ".json").read_text())
    assert meta["caller"] == "builtin"
    # The next run asks for tidk again rather than reusing the fallback calls
    seen = []
    monkeypatch.setattr(tm, "run_tidk_ends",
                        lambda *a, **k: seen.append(a) or _failing())
    tm.reference_telomeres(fasta, cache, motif=None, caller="tidk")
    assert seen


def test_unreadable_tidk_output_is_a_runtime_error(tmp_path, monkeypatch):
    import subprocess

    class Done:
        returncode, stderr = 0, ""

    monkeypatch.setattr(subprocess, "run", lambda *a, **k: Done())
    (tmp_path / "x.ends.json").write_text("{not json")
    with pytest.raises(RuntimeError):
        tm.run_tidk_ends(tmp_path / "a.fa", tmp_path, "x", None, 10000, 200, 1000)


def test_assembly_unit_replaces_the_reference_unit_when_it_finds_more(tmp_path, monkeypatch):
    fasta = tmp_path / "asm.fa"
    _write_fasta(fasta, {"a": "ACGT" * 50, "b": "ACGT" * 50})
    run, seen = _fake_ends({
        "TTTAGGG": ("TTTAGGG", {"a": ("present", "absent"), "b": ("absent", "absent")}),
        None: ("CCCTAA", {"a": ("present", "present"), "b": ("present", "absent")}),
    })
    monkeypatch.setattr(tm, "run_tidk_ends", run)
    res = tm.detect_telomeres(fasta, motif="TTTAGGG", caller="tidk",
                              work_dir=tmp_path / "w", discover=True)
    assert res["a"].has_3p_telomere and res["b"].has_5p_telomere
    assert res["a"].telomere_5p_count == 300 // 6
    # Without discovery, or with fewer ends from the own unit, the reference unit stays
    res = tm.detect_telomeres(fasta, motif="TTTAGGG", caller="tidk",
                              work_dir=tmp_path / "w", discover=False)
    assert not res["a"].has_3p_telomere
    res = tm.detect_telomeres(fasta, {"a"}, motif="TTTAGGG", caller="tidk",
                              work_dir=tmp_path / "w", discover=True)
    assert res["a"].has_3p_telomere  # 2 ends vs 1 among the contigs asked for
    run, _ = _fake_ends({
        "TTTAGGG": ("TTTAGGG", {"a": ("present", "present")}),
        None: ("CCCTAA", {"a": ("present", "absent")}),
    })
    monkeypatch.setattr(tm, "run_tidk_ends", run)
    res = tm.detect_telomeres(fasta, motif="TTTAGGG", caller="tidk",
                              work_dir=tmp_path / "w", discover=True)
    assert res["a"].telomere_5p_count == 300 // 7


# --- built-in caller edge cases ----------------------------------------------

def test_builtin_sums_runs_broken_by_variant_repeats():
    rng = random.Random(5)
    # Runs of 20 exact copies split by a variant copy: 140 bp each, 700 bp in all
    array = ("CCCTAAA" * 20 + "CCCTGAA") * 5
    r = tm.detect_telomeres_single(array + _random_seq(rng, 20000), min_bp=500)
    assert r.telomere_5p_status == "present" and r.telomere_5p_bp == 700


def test_builtin_inward_array_beyond_offset_is_absent():
    rng = random.Random(9)
    inward = "TTTAGGG" * 60
    near = _random_seq(rng, 200) + inward + _random_seq(rng, 20000)
    far = _random_seq(rng, 3000) + inward + _random_seq(rng, 20000)
    assert tm.detect_telomeres_single(near).telomere_5p_status == "wrong_strand"
    assert tm.detect_telomeres_single(far).telomere_5p_status == "absent"
    # The same at the 3' end
    far3 = _random_seq(rng, 20000) + "CCCTAAA" * 60 + _random_seq(rng, 3000)
    assert tm.detect_telomeres_single(far3).telomere_3p_status == "absent"


def test_builtin_one_base_sequence_has_empty_windows():
    r = tm.detect_telomeres_single("A")
    assert (r.telomere_5p_status, r.telomere_3p_status) == ("absent", "absent")


# --- fold-backs ----------------------------------------------------------------

def test_fold_back_at_either_end():
    rng = random.Random(11)
    g, c = "TTTAGGG", "CCCTAAA"
    body = _random_seq(rng, 20000)
    # 5' end: inward (G-rich) arm, then the outward C-rich array
    assert tm.fold_back(g * 400 + c * 150 + body, True, g, 200, 10000) == (2800, 1050)
    # 3' end: outward G-rich array, then the inward C-rich arm to the end
    assert tm.fold_back(body + g * 150 + c * 400, False, g, 200, 10000) == (2800, 1050)
    # A short stretch between the arms is bridged
    assert tm.fold_back(g * 400 + "ACGT" * 100 + c * 150 + body, True, g, 200, 10000) \
        == (3200, 1050)


def test_inward_array_without_an_outward_one_is_not_a_fold_back():
    rng = random.Random(12)
    g, c = "TTTAGGG", "CCCTAAA"
    body = _random_seq(rng, 20000)
    assert tm.fold_back(g * 400 + body, True, g, 200, 10000) is None
    # Outward array too far behind the inward one
    far = g * 400 + _random_seq(rng, tm.FOLD_MAX_GAP + 500) + c * 150 + body
    assert tm.fold_back(far, True, g, 200, 10000) is None
    # Outward array too short
    assert tm.fold_back(g * 400 + c * 20 + body, True, g, 200, 10000) is None
    # Outward array nearest the end: not a fold-back (a present telomere)
    assert tm.fold_back(c * 150 + g * 400 + body, True, g, 200, 10000) is None


def test_fold_backs_are_telomeres_with_the_builtin_caller(tmp_path):
    fasta = tmp_path / "asm.fa"
    _write_fasta(fasta, _contigs())
    res = tm.detect_telomeres(fasta, motif="TTTAGGG", caller="builtin", min_bp=200)
    r = res["folded"]
    assert (r.telomere_5p_status, r.telomere_3p_status) == ("fold_back", "fold_back")
    assert r.has_5p_telomere and r.has_3p_telomere
    assert r.telomere_5p_outward and r.telomere_3p_outward
    assert r.telomere_3p_bp == 1050 and r.telomere_3p_count == 150
    assert res["inward"].telomere_5p_status == "wrong_strand"

    cache = tmp_path / "ref.tsv"
    _, calls = tm.reference_telomeres(fasta, cache, motif="TTTAGGG", caller="builtin")
    assert calls["folded"] == (True, True) and calls["inward"] == (False, False)


def test_fold_back_beyond_the_end_window(tmp_path):
    """Arms longer than the end window: tidk and the built-in caller see only
    the inward arm, the fold-back search reaches the outward array."""
    rng = random.Random(13)
    g, c = "TTTAGGG", "CCCTAAA"
    seq = g * 3000 + c * 300 + _random_seq(rng, 60000)
    fasta = tmp_path / "asm.fa"
    _write_fasta(fasta, {"long_arm": seq})
    r = tm.detect_telomeres(fasta, motif=g, caller="builtin", window_size=10000)["long_arm"]
    assert r.telomere_5p_status == "fold_back" and r.telomere_5p_bp == 2100


def test_fold_back_inward_arm_must_begin_in_the_end_window(tmp_path):
    rng = random.Random(14)
    g, c = "TTTAGGG", "CCCTAAA"
    arms = g * 400 + c * 150
    assert tm.fold_back(_random_seq(rng, 3000) + arms + _random_seq(rng, 20000),
                        True, g, 200, 10000) == (5800, 1050)
    assert tm.fold_back(_random_seq(rng, 12000) + arms + _random_seq(rng, 20000),
                        True, g, 200, 10000) is None
    # An absent end (inward arm beyond max_offset) inside the window folds back
    fasta = tmp_path / "asm.fa"
    _write_fasta(fasta, {"x": _random_seq(rng, 3000) + arms + _random_seq(rng, 30000)})
    r = tm.detect_telomeres(fasta, motif=g, caller="builtin")["x"]
    assert r.telomere_5p_status == "fold_back"
