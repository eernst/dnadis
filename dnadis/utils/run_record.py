"""Run record of ``dnadis assess``: ``RESULTS/dnadis_run.json``.

The record holds what ``dnadis scaffold`` and ``dnadis misjoin break
--results`` need to continue from an assessment: the assembly table (name,
input FASTA, reads) and every pipeline setting of the run, with paths made
absolute so they do not depend on the working directory.
"""
from __future__ import annotations

import json
import os
import sys
from datetime import datetime
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Sequence, Tuple

RUN_RECORD = "dnadis_run.json"
RECORD_VERSION = 1

# Options whose values are file or folder paths.  rdna_ref may also be a
# preset name, and miniprot and compleasm_path programs on PATH: those count
# as paths only when they look like one (``absolute_path_value(guess=True)``).
PATH_DESTS = frozenset({
    "ref", "query", "output_dir", "ref_gff3", "fofn", "assembly_dir", "reads",
    "log_file", "config", "chrC_ref", "chrM_ref", "rdna_ref", "rdna_ref_features",
    "centrifuger_idx", "circular_fasta", "circular_list", "compleasm_library",
    "compleasm_path", "miniprot", "sister_results", "misjoin_sister_results",
})
GUESSED_PATH_DESTS = frozenset({"rdna_ref", "miniprot", "compleasm_path"})
# Options whose values are NAME=PATH items.
NAME_PATH_DESTS = frozenset({"hic", "hic_agp", "assembly_agp", "assembly_agp_baseline"})
# --contig-sets: [NAME=]FILE or [NAME=]haplotypes items.
CONTIG_SET_DESTS = frozenset({"contig_sets"})


def absolute_contig_sets_value(value: Any) -> Any:
    """``--contig-sets`` items with FILE made absolute (``haplotypes`` kept)."""
    from dnadis.utils.contig_sets import HAPLOTYPES

    if isinstance(value, (list, tuple)):
        return [absolute_contig_sets_value(v) for v in value]
    if not isinstance(value, str):
        return value
    name, sep, spec = value.partition("=")
    if not sep:
        name, spec = "", value
    if spec == HAPLOTYPES:
        return value
    return f"{name}{sep}{absolute_path_value(spec)}"


def absolute_name_path_value(value: Any) -> Any:
    """NAME=PATH items (a list, or one) with the PATH made absolute."""
    if isinstance(value, (list, tuple)):
        return [absolute_name_path_value(v) for v in value]
    if isinstance(value, str) and "=" in value:
        name, path = value.split("=", 1)
        return f"{name}={absolute_path_value(path)}"
    return value


def absolute_path_value(value: Any, guess: bool = False) -> Any:
    """*value* with relative paths made absolute (lists element by element).

    With ``guess``, a string counts as a path only when it names a directory
    component or an existing file; anything else (a preset name, a program
    name) is returned unchanged.  Empty values are returned unchanged.
    """
    if isinstance(value, (list, tuple)):
        return [absolute_path_value(v, guess) for v in value]
    if isinstance(value, Path):
        return str(value.absolute())
    if not isinstance(value, str) or not value or os.path.isabs(value):
        return value
    if not guess or os.sep in value or os.path.exists(value):
        return os.path.abspath(value)
    return value


def _jsonable(value: Any) -> Any:
    if isinstance(value, Path):
        return str(value)
    if isinstance(value, (list, tuple)):
        return [_jsonable(v) for v in value]
    if isinstance(value, dict):
        return {str(k): _jsonable(v) for k, v in value.items()}
    if value is None or isinstance(value, (bool, int, float, str)):
        return value
    return str(value)


def recorded_settings(args) -> Dict[str, Any]:
    """Every option of *args*, JSON-ready, with path options made absolute."""
    out: Dict[str, Any] = {}
    for dest, value in sorted(vars(args).items()):
        if dest in PATH_DESTS:
            value = absolute_path_value(value, guess=dest in GUESSED_PATH_DESTS)
        elif dest in NAME_PATH_DESTS:
            value = absolute_name_path_value(value)
        elif dest in CONTIG_SET_DESTS:
            value = absolute_contig_sets_value(value)
        out[dest] = _jsonable(value)
    return out


def write_run_record(
    output_dir: Path,
    args,
    assemblies: Sequence[Tuple[Path, str, Optional[Path]]],
    status: str,
    failed: Iterable[str] = (),
) -> Path:
    """Write ``output_dir/dnadis_run.json`` (atomically; replaces an earlier one)."""
    from dnadis import __version__

    record = {
        "record_version": RECORD_VERSION,
        "command": "assess",
        "dnadis_version": __version__,
        "written": datetime.now().isoformat(timespec="seconds"),
        "status": status,
        "failed": sorted(failed),
        "argv": list(sys.argv),
        "assemblies": [
            {"name": name, "fasta": absolute_path_value(Path(path)),
             "reads": absolute_path_value(Path(reads)) if reads else None}
            for path, name, reads in assemblies
        ],
        "settings": recorded_settings(args),
    }
    path = Path(output_dir) / RUN_RECORD
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".tmp")
    tmp.write_text(json.dumps(record, indent=1) + "\n")
    os.replace(tmp, path)
    return path


def read_run_record(results_dir: Path) -> Dict[str, Any]:
    """The run record of an assessed results folder.

    Raises:
        ValueError: no record (not a ``dnadis assess`` folder) or an unreadable one.
    """
    path = Path(results_dir) / RUN_RECORD
    if not path.exists():
        raise ValueError(
            f"{path} not found: {results_dir} is not a 'dnadis assess' results folder "
            "(folders of the bare dnadis command have no run record; rerun them with "
            "dnadis assess, which reuses their caches)")
    try:
        record = json.loads(path.read_text())
    except (OSError, json.JSONDecodeError) as e:
        raise ValueError(f"unreadable run record {path}: {e}")
    if record.get("record_version") != RECORD_VERSION:
        raise ValueError(f"run record {path} has version {record.get('record_version')}, "
                         f"this dnadis reads version {RECORD_VERSION}")
    return record


def recorded_assemblies(record: Dict[str, Any]) -> List[Tuple[Path, str, Optional[Path]]]:
    """(FASTA, name, reads) per assembly of a run record, in input order.

    Raises:
        ValueError: an assembly name that is not a plain folder name (names
            become folders under the results and scaffold folders).
    """
    out = []
    for a in record["assemblies"]:
        name = a["name"]
        if not name or name in (".", "..") or Path(name).name != name or "\0" in name:
            raise ValueError(f"run record: assembly name {name!r} is not a folder name")
        out.append((Path(a["fasta"]), name, Path(a["reads"]) if a.get("reads") else None))
    return out
