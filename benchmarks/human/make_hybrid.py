#!/usr/bin/env python3
"""Build the synthetic human x chimpanzee hybrid query of the benchmark.

    python3 benchmarks/human/make_hybrid.py DATA_DIR OUT_FILE

Joins HG002's maternal haplotype and its mitogenome (``hg002v1.1``, renamed
``hsa_<name>``) with chimpanzee T2T haplotype 1 (``mPanTro3_hap1``, renamed
``ptr_<name>``) into DATA_DIR/OUT_FILE, plain FASTA. Each reference
chromosome then has one human and one chimpanzee copy, and the species of
every sequence is known from its prefix: the truth for query subgenome sets.
Input files are those sources.tsv names for the two rows, as fetch_data.sh
downloads them. OUT_FILE.inputs records this script and both inputs (size
and mtime); the build is skipped while it matches. Runs on Python 3.6 (the
system python3 fetch_data.sh may find).
"""
import gzip
import hashlib
import json
import sys
from pathlib import Path
from typing import Callable, Dict, Iterator, Optional, TextIO

HERE = Path(__file__).resolve().parent
HUMAN, CHIMP = "hg002v1.1", "mPanTro3_hap1"
N_HUMAN_NUCLEAR, N_CHIMP = 23, 24


def source_files(sources: Path = HERE / "sources.tsv") -> Dict[str, str]:
    files = {}
    with sources.open() as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            files[f[0]] = f[2]
    return files


def _open(path: Path) -> TextIO:
    with path.open("rb") as fh:
        gz = fh.read(2) == b"\x1f\x8b"
    return gzip.open(path, "rt") if gz else path.open()


def copy_renamed(src: Path, out: TextIO, rename: Callable[[str], Optional[str]]) -> Iterator[str]:
    """Copy the records of *src* that *rename* maps to a name; yield each new name."""
    keep = False
    with _open(src) as fh:
        for line in fh:
            if line.startswith(">"):
                name = line[1:].split()[0]
                new = rename(name)
                keep = new is not None
                if keep:
                    out.write(f">{new}\n")
                    yield new
            elif keep:
                out.write(line)


def human_name(name: str) -> Optional[str]:
    return f"hsa_{name}" if name.endswith("_MATERNAL") or name == "chrM" else None


def chimp_name(name: str) -> Optional[str]:
    return f"ptr_{name}"


def build(human: Path, chimp: Path, out_path: Path) -> None:
    part = out_path.with_name(out_path.name + ".part")
    with part.open("w") as out:
        hsa = list(copy_renamed(human, out, human_name))
        ptr = list(copy_renamed(chimp, out, chimp_name))
    nuclear = [n for n in hsa if n != "hsa_chrM"]
    if len(nuclear) != N_HUMAN_NUCLEAR or len(hsa) != N_HUMAN_NUCLEAR + 1 or len(ptr) != N_CHIMP:
        part.unlink()
        raise SystemExit(
            f"[error] {out_path.name}: {len(nuclear)} human nuclear sequences "
            f"(expected {N_HUMAN_NUCLEAR}), {len(hsa) - len(nuclear)} human chrM (expected 1), "
            f"{len(ptr)} chimpanzee (expected {N_CHIMP})")
    part.replace(out_path)


def inputs_record(*inputs: Path) -> str:
    """What the hybrid is built from: this script and each input file."""
    script = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    files = [{"file": p.name, "size": p.stat().st_size, "mtime_ns": p.stat().st_mtime_ns}
             for p in inputs]
    return json.dumps({"script_sha256": script, "inputs": files}, sort_keys=True) + "\n"


def _record_path(out_path: Path) -> Path:
    return out_path.with_name(out_path.name + ".inputs")


def is_current(out_path: Path, *inputs: Path) -> bool:
    rec = _record_path(out_path)
    if not out_path.is_file() or out_path.stat().st_size == 0 or not rec.is_file():
        return False
    return rec.read_text() == inputs_record(*inputs)


def main(argv=None) -> int:
    argv = sys.argv[1:] if argv is None else argv
    if len(argv) != 2:
        print(__doc__.strip().splitlines()[2].strip(), file=sys.stderr)
        return 2
    data, out_path = Path(argv[0]), Path(argv[0]) / argv[1]
    files = source_files()
    human, chimp = data / files[HUMAN], data / files[CHIMP]
    if is_current(out_path, human, chimp):
        print(f"[done] {out_path.name} (built earlier)")
        return 0
    print(f"[info] building {out_path.name} from {human.name} and {chimp.name}")
    record = _record_path(out_path)
    if record.exists():
        record.unlink()
    build(human, chimp, out_path)
    record.write_text(inputs_record(human, chimp))
    print(f"[done] {out_path.name}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
