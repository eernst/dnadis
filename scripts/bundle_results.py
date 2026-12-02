#!/usr/bin/env python3
"""
Bundle selected outputs of a dnadis output folder into one tarball.

``--include`` takes a comma-separated list of result types:

    reports-html  every ``*.html`` report (the comparison report and each
                  per-assembly report); the default
    reports-pdf   the PDFs exported from the reports
    reports-tsv   the TSV tables
    fasta         the class FASTAs (``.fasta``/``.fa``, compressed or not) with
                  their ``.fai``/``.gzi`` indices
    agp           the scaffold AGPs (``--scaffold``)
    bed           BED files (``gaps.bed``)
    gff3          GFF3 files (rDNA annotations, the filtered reference GFF3)
    all           all of the above

Apart from the HTML reports, files are taken from the top level of the output
folder and, in each subdirectory, those named after it (``NAME/NAME.*``: the
per-assembly outputs and ``reference/reference.*``). Intermediate files in
deeper folders (pairwise caches, classification work directories) are left out.

Paths inside the archive are relative to the output folder, so the comparison
report's links to the per-assembly reports resolve once the archive is
extracted. Relative symlinks within the output folder (per-subgenome or
scaffold FASTAs identical to another file) are stored as symlinks, and their
targets are added; other symlinks are stored as the file they point to.

The archive is gzip-compressed (``.tar.gz``) unless it holds FASTAs, which are
already compressed: then it is a plain ``.tar``. A ``-o`` path ending in
``.tar.gz``/``.tgz`` or ``.tar`` sets the format.

Usage:
    python scripts/bundle_results.py OUTPUT_DIR
    python scripts/bundle_results.py OUTPUT_DIR --include reports-html,reports-tsv
    python scripts/bundle_results.py OUTPUT_DIR --include reports-html,reports-tsv,fasta,agp
    python scripts/bundle_results.py OUTPUT_DIR --include all -o results.tar
    python scripts/bundle_results.py OUTPUT_DIR --include all --dry-run
"""
from __future__ import annotations

import argparse
import os
import sys
import tarfile
from collections import Counter
from pathlib import Path

# Result type -> file name suffixes, matched at the top level and as NAME/NAME.*<suffix>.
RESULT_TYPES: dict[str, tuple[str, ...]] = {
    "reports-html": (".html",),
    "reports-pdf": (".pdf",),
    "reports-tsv": (".tsv",),
    "fasta": (".fasta", ".fasta.gz", ".fa", ".fa.gz",
              ".fasta.gz.fai", ".fasta.gz.gzi", ".fasta.fai", ".fa.fai", ".fa.gz.fai", ".fa.gz.gzi"),
    "agp": (".agp",),
    "bed": (".bed", ".bed.gz"),
    "gff3": (".gff3", ".gff3.gz"),
}
DEFAULT_TYPES = ["reports-html"]
# Types whose files are already compressed: an archive holding them is not gzipped again.
_PRECOMPRESSED = {"fasta"}


def parse_types(spec: str) -> list[str]:
    """Parse a comma-separated --include value into result types, in RESULT_TYPES order."""
    names = {s.strip() for s in spec.split(",") if s.strip()}
    if not names:
        raise ValueError("--include is empty")
    if "all" in names:
        return list(RESULT_TYPES)
    unknown = sorted(names - RESULT_TYPES.keys())
    if unknown:
        raise ValueError(
            f"unknown result type(s): {', '.join(unknown)} "
            f"(choose from {', '.join([*RESULT_TYPES, 'all'])})"
        )
    return [t for t in RESULT_TYPES if t in names]


def _type_of(path: Path, types: list[str]) -> str | None:
    """Return the first of *types* whose suffixes match *path*'s name."""
    for t in types:
        if path.name.endswith(RESULT_TYPES[t]):
            return t
    return None


def find_results(output_dir: Path, types: list[str]) -> dict[Path, str]:
    """Return {path: result type} for the selected outputs under output_dir.

    HTML reports are found at any depth; other types at the top level and as
    NAME/NAME.* in each subdirectory.
    """
    found: dict[Path, str] = {}
    candidates = list(output_dir.iterdir())
    for sub in output_dir.iterdir():
        if sub.is_dir() and not sub.is_symlink():
            candidates += sub.glob(f"{sub.name}.*")
    for path in candidates:
        if path.is_dir():
            continue
        t = _type_of(path, types)
        if t is not None:
            found[path] = t
    if "reports-html" in types:
        for path in output_dir.rglob("*.html"):
            if not path.is_dir():
                found.setdefault(path, "reports-html")
    return dict(sorted(found.items()))


def _internal_link_target(path: Path, output_dir: Path) -> Path | None:
    """Target of a relative symlink that resolves inside output_dir, else None."""
    if not path.is_symlink():
        return None
    if os.path.isabs(os.readlink(path)):
        return None
    target = path.resolve()
    try:
        target.relative_to(output_dir)
    except ValueError:
        return None
    return target if target.is_file() else None


def archive_mode(archive_path: Path | None, types: list[str]) -> str:
    """tarfile write mode: from the -o suffix if it names one, else gz unless FASTAs are included."""
    if archive_path is not None:
        name = archive_path.name
        if name.endswith((".tar.gz", ".tgz")):
            return "w:gz"
        if name.endswith(".tar"):
            return "w"
    return "w" if _PRECOMPRESSED & set(types) else "w:gz"


def default_archive_path(output_dir: Path, types: list[str]) -> Path:
    ext = ".tar" if archive_mode(None, types) == "w" else ".tar.gz"
    return output_dir.parent / f"{output_dir.name}.{'+'.join(types)}{ext}"


def select_results(output_dir: Path, types: list[str]) -> dict[Path, str]:
    """The files bundle_results() archives: the selected outputs plus the targets
    of their internal symlinks (which carry the link's type)."""
    output_dir = output_dir.resolve()
    files = find_results(output_dir, types)
    if not files:
        raise FileNotFoundError(f"No {', '.join(types)} outputs found under {output_dir}")
    for path, t in list(files.items()):
        target = _internal_link_target(path, output_dir)
        if target is not None:
            files.setdefault(target, t)
    return dict(sorted(files.items()))


def bundle_results(output_dir: Path, archive_path: Path, types: list[str]) -> dict[Path, str]:
    """Write a tarball of the selected outputs, with paths relative to output_dir.

    Returns {path: result type} for the files added.
    """
    output_dir = output_dir.resolve()
    files = select_results(output_dir, types)

    archive_path.parent.mkdir(parents=True, exist_ok=True)
    with tarfile.open(archive_path, archive_mode(archive_path, types)) as tar:
        for path in files:
            arcname = str(path.relative_to(output_dir))
            if path.is_symlink() and _internal_link_target(path, output_dir) is None:
                # Absolute or outward links would dangle once extracted: store the content.
                tar.add(path.resolve(), arcname=arcname)
            else:
                tar.add(path, arcname=arcname)
    return files


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Bundle selected outputs of a dnadis output folder into one "
        "tarball, preserving per-assembly subdirectories.",
    )
    parser.add_argument("output_dir", type=Path, help="dnadis output directory")
    parser.add_argument(
        "--include",
        default=",".join(DEFAULT_TYPES),
        help="Comma-separated result types: "
        f"{', '.join(RESULT_TYPES)}, or all (default: {','.join(DEFAULT_TYPES)})",
    )
    parser.add_argument(
        "--tsv",
        action="store_true",
        help="Same as adding reports-tsv to --include",
    )
    parser.add_argument(
        "-o",
        "--output",
        type=Path,
        default=None,
        help="Path for the archive (default: <output_dir>.<types joined by +>.tar.gz "
        "alongside the output folder, or .tar when FASTAs are included). "
        "A .tar.gz/.tgz or .tar suffix sets the format.",
    )
    parser.add_argument(
        "-n",
        "--dry-run",
        action="store_true",
        help="List the files that would be bundled and their total size; write nothing",
    )
    args = parser.parse_args()

    try:
        types = parse_types(args.include + (",reports-tsv" if args.tsv else ""))
    except ValueError as exc:
        print(f"[error] {exc}", file=sys.stderr)
        return 1

    output_dir: Path = args.output_dir
    if not output_dir.is_dir():
        print(f"[error] not a directory: {output_dir}", file=sys.stderr)
        return 1
    output_dir = output_dir.resolve()
    archive_path = (args.output or default_archive_path(output_dir, types)).resolve()

    try:
        if args.dry_run:
            files = select_results(output_dir, types)
        else:
            files = bundle_results(output_dir, archive_path, types)
    except FileNotFoundError as exc:
        print(f"[error] {exc}", file=sys.stderr)
        return 1

    for path in files:
        link = " (symlink)" if path.is_symlink() else ""
        print(f"  + {path.relative_to(output_dir)}{link}")
    counts = Counter(files.values())
    summary = ", ".join(f"{counts[t]} {t}" for t in types if counts[t])
    if args.dry_run:
        total_mb = sum(p.stat().st_size for p in files if not p.is_symlink()) / (1024 * 1024)
        print(f"[dry-run] {len(files)} file(s) ({summary}), {total_mb:.1f} MB before compression; "
              f"would write {archive_path}")
        return 0
    size_mb = archive_path.stat().st_size / (1024 * 1024)
    print(f"[done] wrote {len(files)} file(s) ({summary}) to {archive_path} ({size_mb:.1f} MB)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
