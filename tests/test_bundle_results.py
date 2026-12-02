"""Tests for scripts/bundle_results.py."""
from __future__ import annotations

import importlib.util
import os
import sys
import tarfile
from pathlib import Path

import pytest

_SPEC = importlib.util.spec_from_file_location(
    "bundle_results", Path(__file__).resolve().parents[1] / "scripts" / "bundle_results.py"
)
br = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(br)


def _touch(path: Path, text: str = "x") -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)
    return path


@pytest.fixture
def results(tmp_path: Path) -> Path:
    out = tmp_path / "run"
    _touch(out / "run.comparison_report.html")
    _touch(out / "run_summary.tsv")
    _touch(out / "run.species_tree.pdf")
    _touch(out / "dnadis.log")
    a = out / "asm1"
    _touch(a / "asm1.assembly_report.html")
    _touch(a / "asm1.contig_summary.tsv")
    _touch(a / "asm1.chromosome_overview.pdf")
    _touch(a / "asm1.chrs.fasta.gz", "chrs")
    _touch(a / "asm1.chrs.fasta.gz.fai")
    _touch(a / "asm1.rdna_consensus.fasta")
    os.symlink("asm1.chrs.fasta.gz", a / "asm1.chrs.A.fasta.gz")
    _touch(a / "asm1.chrs.scaffolds.agp")
    _touch(a / "asm1.gaps.bed")
    _touch(a / "asm1.rdna_annotations.gff3")
    _touch(a / "asm1.all_vs_ref.paf.gz")
    # Work files in deeper folders are not outputs.
    _touch(a / "asm1_classification" / "scaffolding" / "chr1" / "ragtag.scaffold.agp")
    _touch(a / "asm1_classification" / "asm1.tmp.fasta")
    _touch(a / "asm1_classification" / "pairwise.tsv")
    _touch(out / "reference" / "reference.ref_lengths.tsv")
    _touch(out / "reference" / "chrC_ref.fa")
    return out


def _members(archive: Path) -> dict[str, tarfile.TarInfo]:
    with tarfile.open(archive) as tar:
        return {m.name: m for m in tar.getmembers()}


def test_parse_types():
    assert br.parse_types("agp, reports-html") == ["reports-html", "agp"]
    assert br.parse_types("all") == list(br.RESULT_TYPES)
    with pytest.raises(ValueError, match="unknown result type"):
        br.parse_types("reports-html,fastq")
    with pytest.raises(ValueError, match="empty"):
        br.parse_types(" , ")


def test_default_is_html_reports_gzipped(results: Path):
    types = br.parse_types("reports-html")
    archive = br.default_archive_path(results, types)
    assert archive.name == "run.reports-html.tar.gz"
    br.bundle_results(results, archive, types)
    assert set(_members(archive)) == {"run.comparison_report.html", "asm1/asm1.assembly_report.html"}
    with open(archive, "rb") as fh:
        assert fh.read(2) == b"\x1f\x8b"


def test_tsv_tables_exclude_work_folders(results: Path):
    archive = results.parent / "t.tar.gz"
    br.bundle_results(results, archive, ["reports-tsv"])
    assert set(_members(archive)) == {
        "run_summary.tsv", "asm1/asm1.contig_summary.tsv", "reference/reference.ref_lengths.tsv",
    }


def test_fasta_and_agp_as_plain_tar_with_symlinks(results: Path):
    types = br.parse_types("fasta,agp")
    archive = br.default_archive_path(results, types)
    assert archive.name == "run.fasta+agp.tar"
    br.bundle_results(results, archive, types)
    m = _members(archive)
    assert set(m) == {
        "asm1/asm1.chrs.fasta.gz", "asm1/asm1.chrs.fasta.gz.fai", "asm1/asm1.chrs.A.fasta.gz",
        "asm1/asm1.rdna_consensus.fasta", "asm1/asm1.chrs.scaffolds.agp",
    }
    assert m["asm1/asm1.chrs.A.fasta.gz"].issym()
    assert m["asm1/asm1.chrs.A.fasta.gz"].linkname == "asm1.chrs.fasta.gz"
    with open(archive, "rb") as fh:
        assert fh.read(2) != b"\x1f\x8b"


def test_symlink_target_added_and_outward_link_stored_as_file(results: Path, tmp_path: Path):
    outside = _touch(tmp_path / "elsewhere" / "seq.fasta.gz", "outside")
    a = results / "asm1"
    os.symlink(outside, a / "asm1.extra.fasta.gz")
    (a / "asm1.chrs.fasta.gz").rename(a / "asm1.chrs.data")  # link target of another type
    os.symlink("asm1.chrs.data", a / "asm1.chrs.fasta.gz")
    archive = tmp_path / "f.tar"
    br.bundle_results(results, archive, ["fasta"])
    m = _members(archive)
    assert m["asm1/asm1.extra.fasta.gz"].isfile()
    assert m["asm1/asm1.chrs.fasta.gz"].issym()
    assert "asm1/asm1.chrs.data" in m
    with tarfile.open(archive) as tar:
        assert tar.extractfile("asm1/asm1.extra.fasta.gz").read() == b"outside"


def test_output_suffix_sets_format(results: Path):
    assert br.archive_mode(Path("x.tar.gz"), ["fasta"]) == "w:gz"
    assert br.archive_mode(Path("x.tgz"), ["fasta"]) == "w:gz"
    assert br.archive_mode(Path("x.tar"), ["reports-html"]) == "w"
    assert br.archive_mode(Path("x.bundle"), ["reports-html"]) == "w:gz"
    assert br.archive_mode(None, ["reports-html", "fasta"]) == "w"


def test_all_types(results: Path):
    archive = results.parent / "all.tar"
    files = br.bundle_results(results, archive, br.parse_types("all"))
    names = {str(p.relative_to(results)) for p in files}
    assert {"run.species_tree.pdf", "asm1/asm1.chromosome_overview.pdf", "asm1/asm1.gaps.bed",
            "asm1/asm1.rdna_annotations.gff3"} <= names
    assert not any("_classification" in n for n in names)
    assert "dnadis.log" not in names and "reference/chrC_ref.fa" not in names
    assert "asm1/asm1.all_vs_ref.paf.gz" not in names


def test_main_tsv_alias(results: Path, monkeypatch, capsys):
    monkeypatch.setattr(sys, "argv", ["bundle_results.py", str(results), "--tsv"])
    assert br.main() == 0
    archive = results.parent / "run.reports-html+reports-tsv.tar.gz"
    assert "asm1/asm1.contig_summary.tsv" in _members(archive)
    assert "2 reports-html, 3 reports-tsv" in capsys.readouterr().out


def test_main_rejects_unknown_type(results: Path, monkeypatch, capsys):
    monkeypatch.setattr(sys, "argv", ["bundle_results.py", str(results), "--include", "bam"])
    assert br.main() == 1
    assert "unknown result type" in capsys.readouterr().err


def test_main_dry_run_writes_nothing(results: Path, monkeypatch, capsys):
    monkeypatch.setattr(sys, "argv", ["bundle_results.py", str(results), "--include", "fasta", "-n"])
    assert br.main() == 0
    assert not (results.parent / "run.fasta.tar").exists()
    out = capsys.readouterr().out
    assert "asm1/asm1.chrs.A.fasta.gz (symlink)" in out
    assert "[dry-run] 4 file(s) (4 fasta)" in out
