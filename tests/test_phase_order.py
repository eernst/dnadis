"""Phase order of the per-assembly pipeline.

Classes that use read depth rely on depth being collected before
classification; the docs list the phases by number.  These tests read the
order from the source rather than running the pipeline.
"""
from __future__ import annotations

import inspect
import re
from pathlib import Path

import pytest

from dnadis import cli

ROOT = Path(__file__).resolve().parents[1]
PHASE_RE = re.compile(r'logger\.(?:phase|info)\(\s*"Phase (\d+): ([^"]*)"')


def _phase_source() -> str:
    return inspect.getsource(cli._run_assembly_phases)


def _first_lines() -> dict[int, int]:
    """Phase number -> source line of its first log message."""
    first: dict[int, int] = {}
    for lineno, line in enumerate(_phase_source().splitlines()):
        m = PHASE_RE.search(line)
        if m:
            first.setdefault(int(m.group(1)), lineno)
    return first


def test_phases_are_numbered_1_to_18_in_source_order():
    first = _first_lines()
    assert sorted(first) == list(range(1, 19))
    order = sorted(first, key=first.get)
    assert order == list(range(1, 19))


def test_every_phase_logs_when_skipped_or_run():
    # Phase 2 (read depth) logs a message with and without --reads.
    src = _phase_source()
    assert 'Phase 2: Skipping depth analysis (no --reads)' in src
    assert 'Phase 2: Skipping depth analysis (--skip-depth)' in src


def _index(src: str, needle: str) -> int:
    i = src.find(needle)
    assert i >= 0, needle
    return i


def test_depth_is_collected_before_classification():
    src = _phase_source()
    submit = _index(src, "calculate_depth_metrics,")
    synteny = _index(src, '"Phase 3: ')
    collect = _index(src, "depth_stats = depth_future.result()")
    classify = _index(src, "classifications = classify_all_contigs(")
    assert submit < synteny < collect < classify


def test_compleasm_runs_before_scaffolding_and_outputs():
    src = _phase_source()
    compleasm = _index(src, '"Phase 15: Compleasm')
    scaffold = _index(src, '"Phase 16: Reference-guided scaffolding"')
    fasta = _index(src, '"Phase 17: Writing FASTA outputs"')
    assert compleasm < scaffold < fasta


def _doc_table(path: Path, header: str) -> dict[int, str]:
    lines = path.read_text().splitlines()
    i = lines.index(header)
    rows: dict[int, str] = {}
    for line in lines[i + 2:]:
        if not line.startswith("|"):
            break
        cells = [c.strip() for c in line.strip("|").split("|")]
        rows[int(cells[0])] = cells[1].lower()
    return rows


@pytest.mark.parametrize("path,header", [
    (ROOT / "CLAUDE.md", "| Phase | Description | Optional? |"),
    (ROOT / "README.md", "| Phase | Description |"),
])
def test_doc_phase_tables_match_the_log(path, header):
    rows = _doc_table(path, header)
    assert sorted(rows) == list(range(1, 19))
    expected = {2: "read depth", 3: "synteny", 12: "classification",
                13: "rearrangement", 15: "compleasm", 16: "scaffolding"}
    for number, word in expected.items():
        assert word in rows[number], (path.name, number, rows[number])


class _Future:
    def __init__(self, done: bool):
        self._done = done
        self.cancelled = False

    def done(self) -> bool:
        return self._done

    def cancel(self) -> bool:
        self.cancelled = True
        return True


def test_failed_assembly_cancels_jobs_still_in_flight(monkeypatch):
    pending, finished = _Future(done=False), _Future(done=True)

    def failing(*args, in_flight=None, **kwargs):
        in_flight.extend([pending, finished])
        raise RuntimeError("synteny failed")

    monkeypatch.setattr(cli, "_run_assembly_phases", failing)
    with pytest.raises(RuntimeError, match="synteny failed"):
        cli.run_assembly(None, None, Path("q.fa"), "q", None, Path("q/q"))
    assert pending.cancelled
    assert not finished.cancelled


def test_raise_if_failed_waits_for_nothing():
    class Running:
        def done(self):
            return False

        def result(self):  # pragma: no cover - must not be called
            raise AssertionError("waited on a running job")

    cli._raise_if_failed(None)
    cli._raise_if_failed(Running())

    class Failed:
        def done(self):
            return True

        def result(self):
            raise ValueError("bad reads file")

    with pytest.raises(ValueError, match="bad reads file"):
        cli._raise_if_failed(Failed())


def test_reference_homology_aligns_only_contigs_without_a_synteny_assignment():
    contigs = {"chrom": 1, "frag": 1, "unassigned": 1, "small": 1, "organelle": 1}
    best_ref = {"chrom": "chr1", "frag": "chr2", "unassigned": "", "small": ""}
    already = {"chrom", "organelle"}
    # chrom_unassigned contigs (long, best_ref "") stay in; fragments with a
    # best_ref and contigs classified in earlier phases are left out.
    assert cli._reference_homology_contigs(contigs, already, best_ref) == {
        "unassigned", "small"}


def test_failed_reference_homology_job_leaves_contigs_without_evidence(caplog):
    class Killed:
        def result(self):
            raise RuntimeError("job exceeded its time limit")

    class Finished:
        def result(self):
            return {"a"}, {"b"}, {"a": "hit"}

    assert cli._collect_reference_homology(Killed()) == (set(), set(), {})
    assert "time limit" in caplog.text
    assert cli._collect_reference_homology(Finished()) == ({"a"}, {"b"}, {"a": "hit"})
