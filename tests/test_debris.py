"""Coverage and identity of the chromosome debris gate."""
from __future__ import annotations

import os
from pathlib import Path

import pytest

from dnadis.detection.debris import paf_coverage_identity


def _paf(path: Path, rows) -> Path:
    lines = []
    for q, qlen, qs, qe, matches, blen, tags in rows:
        lines.append("\t".join(map(str, [
            q, qlen, qs, qe, "+", "chr1", 10_000_000, 0, blen, matches, blen, 60, *tags,
        ])))
    path.write_text("\n".join(lines) + "\n")
    return path


def test_indels_do_not_lower_identity(tmp_path):
    # 27 kb aligned with ~6 kb of indel columns: BLAST identity 0.76,
    # gap-compressed 0.992.
    paf = _paf(tmp_path / "a.paf", [
        ("q", 42_000, 0, 27_000, 25_400, 33_400, ["tp:A:P", "de:f:0.0080"]),
        ("q", 42_000, 27_000, 42_000, 14_900, 15_000, ["tp:A:P", "de:f:0.0050"]),
    ])
    cov, ident = paf_coverage_identity(paf, {"q": 42_000})["q"]
    assert cov == pytest.approx(1.0)
    assert ident == pytest.approx(1 - (0.008 * 33_400 + 0.005 * 15_000) / 48_400)
    assert ident > 0.99


def test_secondary_alignments_count_for_neither(tmp_path):
    # The secondary overlaps the primary (as minimap2 reports them) and runs
    # 3 kb past it: that stretch aligns only to a divergent paralog.
    paf = _paf(tmp_path / "b.paf", [
        ("q", 10_000, 0, 6_000, 5_970, 6_000, ["tp:A:P", "de:f:0.0050"]),
        ("q", 10_000, 4_000, 9_000, 4_200, 5_000, ["tp:A:S", "de:f:0.1500"]),
    ])
    cov, ident = paf_coverage_identity(paf, {"q": 10_000})["q"]
    assert cov == pytest.approx(0.6)
    assert ident == pytest.approx(0.995)


def test_primary_inversion_counts(tmp_path):
    paf = _paf(tmp_path / "i.paf", [
        ("q", 10_000, 0, 6_000, 5_970, 6_000, ["tp:A:P", "de:f:0.0050"]),
        ("q", 10_000, 6_000, 10_000, 3_980, 4_000, ["tp:A:I", "de:f:0.0050"]),
    ])
    cov, ident = paf_coverage_identity(paf, {"q": 10_000})["q"]
    assert cov == pytest.approx(1.0)
    assert ident == pytest.approx(0.995)


def test_missing_de_uses_nm_and_cigar(tmp_path):
    # 990 aligned columns with 5 mismatches, one 10 bp deletion: NM = 15,
    # gap-compressed divergence (5 + 1) / (990 + 1).
    paf = _paf(tmp_path / "n.paf", [
        ("q", 990, 0, 990, 985, 1_000, ["tp:A:P", "NM:i:15", "cg:Z:500M10D490M"]),
    ])
    cov, ident = paf_coverage_identity(paf, {"q": 990})["q"]
    assert cov == pytest.approx(1.0)
    assert ident == pytest.approx(1 - 6 / 991)


def test_unknown_query_is_skipped(tmp_path):
    paf = _paf(tmp_path / "d.paf", [
        ("other", 1_000, 0, 1_000, 990, 1_000, ["tp:A:P", "de:f:0.01"]),
    ])
    assert paf_coverage_identity(paf, {"q": 1_000}) == {}


def test_without_de_or_cigar_falls_back_to_blast_identity(tmp_path):
    paf = _paf(tmp_path / "c.paf", [
        ("q", 1_000, 0, 1_000, 950, 1_000, ["tp:A:P"]),
    ])
    assert paf_coverage_identity(paf, {"q": 1_000})["q"] == pytest.approx((1.0, 0.95))


def test_alignment_rerun_when_contig_sets_change(tmp_path, monkeypatch):
    import dnadis.detection.debris as debris

    fasta = tmp_path / "asm.fa"
    fasta.write_text(">chr\n" + "A" * 100 + "\n>a\n" + "C" * 50 + "\n>b\n" + "G" * 50 + "\n")
    lengths = {"chr": 100, "a": 50, "b": 50}
    calls = []

    def fake_minimap2(ref, qry, paf_out, **kw):
        if paf_out.exists():  # as run_minimap2 reuses an existing PAF
            return True
        names = [l[1:].strip() for l in qry.read_text().splitlines() if l.startswith(">")]
        calls.append(sorted(names))
        paf_out.write_text("".join(
            f"{n}\t50\t0\t50\t+\tchr\t100\t0\t50\t50\t50\t60\ttp:A:P\tde:f:0\n"
            for n in names))
        return True

    monkeypatch.setattr(debris, "get_minimap2_exe", lambda: "minimap2")
    monkeypatch.setattr(debris, "run_minimap2", fake_minimap2)
    work = tmp_path / "work"

    hits, _ = debris.detect_chromosome_debris(fasta, lengths, {"chr"}, work, 1)
    assert hits == {"a", "b"}
    # Unchanged inputs: the PAF is reused (no rewrite of the query FASTA).
    (work / "debris_candidates.fa").unlink()
    hits, _ = debris.detect_chromosome_debris(fasta, lengths, {"chr"}, work, 1)
    assert hits == {"a", "b"}
    assert not (work / "debris_candidates.fa").exists()
    assert len(calls) == 1
    # "b" is now excluded: the alignment is redone without it.
    hits, _ = debris.detect_chromosome_debris(
        fasta, lengths, {"chr"}, work, 1, exclude_contigs={"b"})
    assert hits == {"a"}
    assert calls[-1] == ["a"]


def test_reference_homology_alignment_reused_until_inputs_change(tmp_path, monkeypatch):
    import dnadis.classification.classifier as clf

    fasta = tmp_path / "asm.fa"
    fasta.write_text(">a\n" + "C" * 50 + "\n>b\n" + "G" * 50 + "\n")
    ref = tmp_path / "ref.fa"
    ref.write_text(">chr1\n" + "A" * 100 + "\n")
    lengths = {"a": 50, "b": 50}
    calls = []

    def fake_minimap2(ref, qry, paf_out, **kw):
        if paf_out.exists():  # as run_minimap2 reuses an existing PAF
            return True
        names = [l[1:].strip() for l in qry.read_text().splitlines() if l.startswith(">")]
        calls.append(sorted(names))
        paf_out.write_text("".join(
            f"{n}\t50\t0\t50\t+\tchr1\t100\t0\t50\t50\t50\t60\n" for n in names))
        return True

    monkeypatch.setattr(clf, "get_minimap2_exe", lambda: "minimap2")
    monkeypatch.setattr(clf, "run_minimap2", fake_minimap2)
    work = tmp_path / "debris"

    def run(remaining):
        return clf.classify_debris_and_unclassified(
            remaining_contigs=remaining, query_fasta=fasta, query_lengths=lengths,
            ref_fasta=ref, chrs_fasta=None, qr_gene_count={}, work_dir=work,
            threads=1, min_coverage=0.5, min_protein_hits=2)

    debris, unclassified, hits = run({"a", "b"})
    assert debris == {"a", "b"} and not unclassified
    assert hits["a"].coverage == pytest.approx(1.0)
    # Unchanged inputs: the PAF is reused, also after cleanup removed the FASTA.
    (work / "debris_candidates.fa").unlink()
    debris, _, _ = run({"a", "b"})
    assert debris == {"a", "b"}
    assert len(calls) == 1
    # A smaller contig set realigns, and the old PAF's contigs are not read.
    debris, unclassified, _ = run({"a"})
    assert debris == {"a"} and not unclassified
    assert calls[-1] == ["a"]


def test_reference_homology_current_paf_read_without_minimap2(tmp_path, monkeypatch):
    import dnadis.classification.classifier as clf

    fasta = tmp_path / "asm.fa"
    fasta.write_text(">a\n" + "C" * 50 + "\n")
    ref = tmp_path / "ref.fa"
    ref.write_text(">chr1\n" + "A" * 100 + "\n")
    calls = []

    def fake_minimap2(ref, qry, paf_out, **kw):
        calls.append(kw)
        paf_out.write_text("a\t50\t0\t50\t+\tchr1\t100\t0\t50\t50\t50\t60\n")
        return True

    monkeypatch.setattr(clf, "get_minimap2_exe", lambda: "minimap2")
    monkeypatch.setattr(clf, "run_minimap2", fake_minimap2)
    work = tmp_path / "debris"

    def run():
        return clf.classify_debris_and_unclassified(
            remaining_contigs={"a"}, query_fasta=fasta, query_lengths={"a": 50},
            ref_fasta=ref, chrs_fasta=None, qr_gene_count={}, work_dir=work,
            threads=1, min_coverage=0.5, min_protein_hits=2)

    assert run()[0] == {"a"}
    assert calls[0]["preset"] == "asm20" and calls[0]["extra_args"] == ["-c"]
    record = (work / "debris_vs_ref.paf.inputs").read_text()
    assert '"preset": "asm20"' in record and "query_mtime_ns" in record
    # A current alignment is read without minimap2 on PATH.
    monkeypatch.setattr(clf, "get_minimap2_exe", lambda: None)
    assert run()[0] == {"a"}
    assert len(calls) == 1
    # An in-place edit of the same size (polishing) makes the alignment stale.
    monkeypatch.setattr(clf, "get_minimap2_exe", lambda: "minimap2")
    st = fasta.stat()
    fasta.write_text(">a\n" + "G" * 50 + "\n")
    os.utime(fasta, ns=(st.st_atime_ns, st.st_mtime_ns + 1_000_000_000))
    assert run()[0] == {"a"}
    assert len(calls) == 2


def test_debris_inputs_record_tracks_in_place_edits(tmp_path):
    from dnadis.detection.debris import _inputs_record

    fasta = tmp_path / "asm.fa"
    fasta.write_text(">a\nACGT\n")
    before = _inputs_record(fasta, {"chr"}, {"a"})
    st = fasta.stat()
    fasta.write_text(">a\nTGCA\n")
    os.utime(fasta, ns=(st.st_atime_ns, st.st_mtime_ns + 1_000_000_000))
    assert _inputs_record(fasta, {"chr"}, {"a"}) != before
