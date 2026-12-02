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
extracted. Symlinks:

- a relative symlink whose path stays inside the output folder through real
  directories (per-subgenome or scaffold FASTAs identical to another file) is
  stored as a symlink, and what it points to is added, following chains of links;
- any other symlink to a file is stored as the file it points to;
- a broken symlink (missing target, loop) is stored as it is, with a warning.

The archive format follows the ``-o`` name: ``.tar``, ``.tar.gz``/``.tgz``,
``.tar.bz2``/``.tbz2`` or ``.tar.xz``/``.txz``. The default name is
``<output_dir>.<types>.tar.gz`` next to the output folder, or ``.tar`` when at
least half of the selected bytes are already compressed (bgzipped FASTAs).
An existing archive is not overwritten unless ``--force`` is given; the archive
is written under a temporary name and renamed when complete.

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
from dataclasses import dataclass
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
# Archive name suffix -> tarfile write mode (matched case-insensitively, longest first).
ARCHIVE_SUFFIXES: tuple[tuple[str, str], ...] = (
    (".tar.gz", "w:gz"), (".tgz", "w:gz"),
    (".tar.bz2", "w:bz2"), (".tbz2", "w:bz2"),
    (".tar.xz", "w:xz"), (".txz", "w:xz"),
    (".tar", "w"),
)
# Files with these suffixes do not shrink when gzipped again.
_COMPRESSED_SUFFIXES = (".gz", ".bgz", ".bz2", ".xz", ".zst")


@dataclass(frozen=True)
class Member:
    """One archive entry.

    store: "file" (a regular file), "link" (a symlink stored as a symlink),
    "content" (a symlink stored as the file it points to, read from source),
    "broken" (a broken symlink stored as it is).
    """
    type: str
    store: str
    source: Path

    @property
    def size(self) -> int:
        return self.source.stat().st_size if self.store in ("file", "content") else 0


def parse_types(spec: str) -> list[str]:
    """Parse a comma-separated --include value into result types, in RESULT_TYPES order."""
    names = {s.strip() for s in spec.split(",") if s.strip()}
    if not names:
        raise ValueError("--include is empty")
    unknown = sorted(names - RESULT_TYPES.keys() - {"all"})
    if unknown:
        raise ValueError(
            f"unknown result type(s): {', '.join(unknown)} "
            f"(choose from {', '.join([*RESULT_TYPES, 'all'])})"
        )
    if "all" in names:
        return list(RESULT_TYPES)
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
    NAME/NAME.* in each subdirectory (symlinked subdirectories included).
    """
    found: dict[Path, str] = {}
    candidates = list(output_dir.iterdir())
    for sub in output_dir.iterdir():
        if sub.is_dir():
            prefix = sub.name + "."
            candidates += [p for p in sub.iterdir() if p.name.startswith(prefix)]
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


def _classify_link(path: Path, root: Path) -> tuple[str, Path | None]:
    """How to store the symlink *path* (root must be resolved).

    ("link", next) when the link is relative and its literal path stays inside
    root through real directories, so it resolves the same way once extracted;
    *next* is the path it names, which may itself be a link.
    ("content", target) for any other link to a file: store the file.
    ("broken", None) for a missing target, a loop or a link to a directory.
    """
    try:
        target = path.resolve(strict=True)
    except (OSError, RuntimeError):
        return "broken", None
    if not target.is_file():
        return "broken", None
    raw = os.readlink(path)
    if not os.path.isabs(raw):
        literal = Path(os.path.normpath(path.parent / raw))
        if literal.is_relative_to(root) and os.path.realpath(literal.parent) == str(literal.parent):
            return "link", literal
    return "content", target


def select_results(output_dir: Path, types: list[str]) -> dict[Path, Member]:
    """The archive entries for the selected outputs, keyed by path under output_dir.

    Links stored as links bring in the path they name (with the link's type
    unless that path is selected itself), so chains of links stay intact.
    """
    root = output_dir.resolve()
    found = find_results(root, types)
    if not found:
        raise FileNotFoundError(f"No {', '.join(types)} outputs found under {root}")
    members: dict[Path, Member] = {}
    queue = list(found.items())
    while queue:
        path, t = queue.pop()
        if path in members:
            continue
        if not path.is_symlink():
            members[path] = Member(t, "file", path)
            continue
        kind, nxt = _classify_link(path, root)
        if kind == "link":
            members[path] = Member(t, "link", path)
            queue.append((nxt, found.get(nxt, t)))
        elif kind == "content":
            members[path] = Member(t, "content", nxt)
        else:
            members[path] = Member(t, "broken", path)
    return dict(sorted(members.items()))


def archive_mode(archive_path: Path) -> str:
    """tarfile write mode for the archive's name; ValueError for an unknown suffix."""
    name = archive_path.name.lower()
    for suffix, mode in ARCHIVE_SUFFIXES:
        if name.endswith(suffix):
            return mode
    raise ValueError(
        f"archive name must end in one of {', '.join(s for s, _ in ARCHIVE_SUFFIXES)}: {archive_path.name}"
    )


def mostly_compressed(members: dict[Path, Member]) -> bool:
    """True when at least half of the bytes to archive are in already-compressed files."""
    total = sum(m.size for m in members.values())
    packed = sum(m.size for m in members.values() if m.source.name.endswith(_COMPRESSED_SUFFIXES))
    return total > 0 and 2 * packed >= total


def default_archive_path(output_dir: Path, types: list[str], members: dict[Path, Member]) -> Path:
    label = "all" if types == list(RESULT_TYPES) else "+".join(types)
    ext = ".tar" if mostly_compressed(members) else ".tar.gz"
    return output_dir.parent / f"{output_dir.name}.{label}{ext}"


def bundle_results(
    output_dir: Path,
    archive_path: Path,
    types: list[str],
    members: dict[Path, Member] | None = None,
    force: bool = False,
) -> dict[Path, Member]:
    """Write a tarball of the selected outputs, with paths relative to output_dir.

    Refuses to replace an existing archive unless *force*. The archive is
    written as ``<name>.part`` and renamed when complete; on error the partial
    file is removed. Returns the entries written.
    """
    root = output_dir.resolve()
    if members is None:
        members = select_results(root, types)
    mode = archive_mode(archive_path)
    if archive_path.exists() and not force:
        raise FileExistsError(f"{archive_path} exists (use --force to replace it)")

    archive_path.parent.mkdir(parents=True, exist_ok=True)
    part = archive_path.with_name(archive_path.name + ".part")
    try:
        with tarfile.open(part, mode) as tar:
            for path, m in members.items():
                source = m.source if m.store == "content" else path
                tar.add(source, arcname=str(path.relative_to(root)), recursive=False)
        part.replace(archive_path)
    except BaseException:
        part.unlink(missing_ok=True)
        raise
    return members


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
        help="Path for the archive; its suffix sets the format (.tar, .tar.gz/.tgz, "
        ".tar.bz2/.tbz2, .tar.xz/.txz). Default: <output_dir>.<types>.tar.gz alongside "
        "the output folder, or .tar when most of the selected bytes are already compressed",
    )
    parser.add_argument(
        "-f",
        "--force",
        action="store_true",
        help="Replace an existing archive",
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

    try:
        members = select_results(output_dir, types)
    except FileNotFoundError as exc:
        print(f"[error] {exc}", file=sys.stderr)
        return 1
    archive_path = (args.output.resolve() if args.output
                    else default_archive_path(output_dir, types, members))
    try:
        archive_mode(archive_path)
    except ValueError as exc:
        print(f"[error] {exc}", file=sys.stderr)
        return 1

    labels = {"link": " (symlink)", "content": " (symlink, stored as its target)", "broken": " (broken symlink)"}
    for path, m in members.items():
        print(f"  + {path.relative_to(output_dir)}{labels.get(m.store, '')}")
    for path, m in members.items():
        if m.store == "broken":
            print(f"[warn] broken symlink stored as it is: {path.relative_to(output_dir)}", file=sys.stderr)
    counts = Counter(m.type for m in members.values())
    summary = ", ".join(f"{counts[t]} {t}" for t in types if counts[t])
    exists = archive_path.exists()

    if args.dry_run:
        total_mb = sum(m.size for m in members.values()) / (1024 * 1024)
        note = " (exists; --force to replace it)" if exists else ""
        print(f"[dry-run] {len(members)} file(s) ({summary}), {total_mb:.1f} MB before compression; "
              f"would write {archive_path}{note}")
        return 0

    try:
        bundle_results(output_dir, archive_path, types, members=members, force=args.force)
    except (FileExistsError, OSError) as exc:
        print(f"[error] {exc}", file=sys.stderr)
        return 1
    size_mb = archive_path.stat().st_size / (1024 * 1024)
    print(f"[done] wrote {len(members)} file(s) ({summary}) to {archive_path} ({size_mb:.1f} MB)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
