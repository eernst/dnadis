"""Per-phase timing: steps run inside a phase without closing it."""
from __future__ import annotations

import logging

import pytest

from dnadis.utils import logging_config as lc


@pytest.fixture
def records(monkeypatch):
    """Capture the dnadis.cli done/phase messages, with a fake clock."""
    lc._add_custom_levels()
    clock = {"t": 0.0}
    monkeypatch.setattr(lc.time, "monotonic", lambda: clock["t"])
    seen: list[str] = []

    class Grab(logging.Handler):
        def emit(self, record):
            seen.append(record.getMessage())

    log = logging.getLogger("dnadis.cli")
    handler = Grab()
    old_level = log.level
    log.addHandler(handler)
    log.setLevel(logging.DEBUG)
    yield log, clock, seen
    log.removeHandler(handler)
    log.setLevel(old_level)
    lc.end_phase_timing()


def test_steps_keep_the_phase_clock_running(records):
    log, clock, seen = records
    lc.begin_phase_timing()
    log.phase("Phase 14: consensus")

    @lc.closes_steps
    def consensus():
        log.step("Step 1")
        clock["t"] += 30
        log.step("Step 2")
        clock["t"] += 1200

    consensus()
    clock["t"] += 5          # caller's own work after the steps
    log.phase("Phase 15: next")

    assert "    ↳ Step 1 — 0:00:30" in seen
    assert "    ↳ Step 2 — 0:20:00" in seen
    # The phase covers its steps and the caller's work after them.
    assert "  ↳ Phase 14: consensus — 0:20:35" in seen
    # Step 2 closed when consensus() returned, before Phase 14 closed.
    assert seen.index("    ↳ Step 2 — 0:20:00") < seen.index("  ↳ Phase 14: consensus — 0:20:35")


def test_steps_are_untimed_without_phase_timing(records):
    log, clock, seen = records
    log.step("Step 1")
    clock["t"] += 10
    lc.end_step()
    assert seen == ["Step 1"]
