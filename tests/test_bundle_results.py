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
sys.modules[_SPEC.name] = br  # dataclasses look the module up by name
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
    _touch(a / "asm1.chrs.fasta.gz", "c" * 1000)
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


def _run_main(monkeypatch, *argv: str) -> int:
    monkeypatch.setattr(sys, "argv", ["bundle_results.py", *argv])
    return br.main()


def test_parse_types():
    assert br.parse_types("agp, reports-html") == ["reports-html", "agp"]
    assert br.parse_types("all") == list(br.RESULT_TYPES)
    with pytest.raises(ValueError, match="unknown result type"):
        br.parse_types("reports-html,fastq")
    with pytest.raises(ValueError, match="unknown result type"):
        br.parse_types("all,fastq")
    with pytest.raises(ValueError, match="empty"):
        br.parse_types(" , ")


def test_default_is_html_reports_gzipped(results: Path):
    types = br.parse_types("reports-html")
    members = br.select_results(results, types)
    archive = br.default_archive_path(results, types, members)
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
    members = br.select_results(results, types)
    archive = br.default_archive_path(results, types, members)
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


def test_uncompressed_fasta_is_gzipped(results: Path):
    a = results / "asm1"
    (a / "asm1.chrs.A.fasta.gz").unlink()
    (a / "asm1.chrs.fasta.gz").unlink()
    _touch(a / "asm1.chrs.fasta", "ACGT" * 1000)
    types = ["fasta"]
    assert br.default_archive_path(results, types, br.select_results(results, types)).name == "run.fasta.tar.gz"


def test_all_types_default_name(results: Path):
    types = br.parse_types("all")
    # The bgzipped FASTA is most of the selected bytes.
    assert br.default_archive_path(results, types, br.select_results(results, types)).name == "run.all.tar"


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


def test_link_chain_through_unselected_link(results: Path, tmp_path: Path):
    a = results / "asm1"
    os.symlink("../asm1.chrs.fasta.gz", a / "asm1_classification" / "mid.fasta.gz")
    os.symlink("asm1_classification/mid.fasta.gz", a / "asm1.chain.fasta.gz")
    archive = tmp_path / "c.tar"
    br.bundle_results(results, archive, ["fasta"])
    m = _members(archive)
    assert m["asm1/asm1.chain.fasta.gz"].issym()
    assert m["asm1/asm1_classification/mid.fasta.gz"].issym()
    extracted = tmp_path / "x"
    with tarfile.open(archive) as tar:
        tar.extractall(extracted, filter="tar")
    assert (extracted / "asm1" / "asm1.chain.fasta.gz").read_text() == "c" * 1000


def test_link_through_symlinked_directory_stored_as_file(results: Path, tmp_path: Path):
    _touch(results / "asm2" / "y.fasta", "via-dir")
    os.symlink("asm2", results / "shared")
    os.symlink("../shared/y.fasta", results / "asm1" / "asm1.y.fasta")
    members = br.select_results(results, ["fasta"])
    assert members[results.resolve() / "asm1" / "asm1.y.fasta"].store == "content"


def test_symlinked_assembly_folder_included(results: Path, tmp_path: Path):
    real = tmp_path / "elsewhere" / "asm2"
    _touch(real / "asm2.contig_summary.tsv")
    _touch(real / "asm2.assembly_report.html")
    os.symlink(real, results / "asm2")
    archive = tmp_path / "s.tar.gz"
    br.bundle_results(results, archive, ["reports-html", "reports-tsv"])
    assert {"asm2/asm2.contig_summary.tsv", "asm2/asm2.assembly_report.html"} <= set(_members(archive))


def test_glob_characters_in_folder_name(results: Path, tmp_path: Path):
    _touch(results / "asm[1]" / "asm[1].contig_summary.tsv")
    archive = tmp_path / "g.tar.gz"
    br.bundle_results(results, archive, ["reports-tsv"])
    assert "asm[1]/asm[1].contig_summary.tsv" in _members(archive)


def test_broken_and_looping_links_stored_as_links(results: Path, tmp_path: Path, monkeypatch, capsys):
    a = results / "asm1"
    os.symlink("asm1.missing.fasta.gz", a / "asm1.dangling.fasta.gz")
    os.symlink("asm1.loop2.fasta", a / "asm1.loop1.fasta")
    os.symlink("asm1.loop1.fasta", a / "asm1.loop2.fasta")
    archive = tmp_path / "b.tar"
    assert _run_main(monkeypatch, str(results), "--include", "fasta", "-o", str(archive)) == 0
    m = _members(archive)
    for name in ("asm1.dangling.fasta.gz", "asm1.loop1.fasta", "asm1.loop2.fasta"):
        assert m[f"asm1/{name}"].issym()
    assert "broken symlink stored as it is: asm1/asm1.dangling.fasta.gz" in capsys.readouterr().err


def test_existing_archive_not_replaced_without_force(results: Path, monkeypatch, capsys):
    archive = results.parent / "run.reports-html.tar.gz"
    archive.write_text("baseline")
    assert _run_main(monkeypatch, str(results)) == 1
    assert "exists" in capsys.readouterr().err
    assert archive.read_text() == "baseline"
    assert _run_main(monkeypatch, str(results), "--force") == 0
    assert "run.comparison_report.html" in _members(archive)


def test_failed_write_leaves_no_archive(results: Path, tmp_path: Path, monkeypatch):
    calls = []

    def failing_add(self, *args, **kwargs):
        calls.append(1)
        raise OSError("disk full")

    monkeypatch.setattr(tarfile.TarFile, "add", failing_add)
    archive = tmp_path / "fail.tar.gz"
    with pytest.raises(OSError, match="disk full"):
        br.bundle_results(results, archive, ["reports-tsv"])
    assert calls
    assert not archive.exists()
    assert not (tmp_path / "fail.tar.gz.part").exists()


def test_archive_mode_from_suffix():
    assert br.archive_mode(Path("x.tar.gz")) == "w:gz"
    assert br.archive_mode(Path("x.TGZ")) == "w:gz"
    assert br.archive_mode(Path("x.TAR.GZ")) == "w:gz"
    assert br.archive_mode(Path("x.tar")) == "w"
    assert br.archive_mode(Path("x.tar.xz")) == "w:xz"
    assert br.archive_mode(Path("x.tar.bz2")) == "w:bz2"
    with pytest.raises(ValueError, match="must end in"):
        br.archive_mode(Path("x.bundle"))


def test_main_rejects_unknown_suffix(results: Path, monkeypatch, capsys):
    assert _run_main(monkeypatch, str(results), "-o", str(results.parent / "x.zip")) == 1
    assert "must end in" in capsys.readouterr().err


def test_all_types(results: Path):
    archive = results.parent / "all.tar"
    members = br.bundle_results(results, archive, br.parse_types("all"))
    names = {str(p.relative_to(results)) for p in members}
    assert {"run.species_tree.pdf", "asm1/asm1.chromosome_overview.pdf", "asm1/asm1.gaps.bed",
            "asm1/asm1.rdna_annotations.gff3"} <= names
    assert not any("_classification" in n for n in names)
    assert "dnadis.log" not in names and "reference/chrC_ref.fa" not in names
    assert "asm1/asm1.all_vs_ref.paf.gz" not in names


def test_main_tsv_alias(results: Path, monkeypatch, capsys):
    assert _run_main(monkeypatch, str(results), "--tsv") == 0
    archive = results.parent / "run.reports-html+reports-tsv.tar.gz"
    assert "asm1/asm1.contig_summary.tsv" in _members(archive)
    assert "2 reports-html, 3 reports-tsv" in capsys.readouterr().out


def test_main_rejects_unknown_type(results: Path, monkeypatch, capsys):
    assert _run_main(monkeypatch, str(results), "--include", "bam") == 1
    assert "unknown result type" in capsys.readouterr().err


def test_main_dry_run_writes_nothing_and_counts_outward_links(results: Path, tmp_path: Path, monkeypatch, capsys):
    outside = _touch(tmp_path / "elsewhere" / "big.fasta.gz", "o" * 5000)
    os.symlink(outside, results / "asm1" / "asm1.big.fasta.gz")
    assert _run_main(monkeypatch, str(results), "--include", "fasta", "-n") == 0
    assert not (results.parent / "run.fasta.tar").exists()
    out = capsys.readouterr().out
    assert "asm1/asm1.chrs.A.fasta.gz (symlink)" in out
    assert "asm1/asm1.big.fasta.gz (symlink, stored as its target)" in out
    total = sum(p.stat().st_size for p in (results / "asm1").glob("asm1.*") if not p.is_symlink()
                and p.name.endswith(br.RESULT_TYPES["fasta"])) + 5000
    assert f"{total / (1024 * 1024):.1f} MB" in out
    assert "[dry-run] 5 file(s) (5 fasta)" in out
