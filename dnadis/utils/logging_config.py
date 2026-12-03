#!/usr/bin/env python3
"""
Logging configuration for dnadis.

Provides a consistent logging setup with custom formatting that matches
the existing [info], [warn], [error], [done] pattern with ANSI formatting
for phase announcements.

Key features:
- Custom log levels (PHASE, DONE) for pipeline progress tracking
- Color-coded terminal output (disabled for non-TTY)
- Support for simultaneous stderr and file logging
- Three verbosity modes:
  * Normal (INFO+): Standard operation messages
  * Verbose (DEBUG+): Detailed diagnostic information
  * Quiet (WARNING+): Only warnings and errors

Usage:
    # Normal logging to stderr
    ./dnadis.py [args]

    # Verbose logging
    ./dnadis.py --verbose [args]

    # Quiet mode with file logging
    ./dnadis.py --quiet --log-file analysis.log [args]
"""
from __future__ import annotations

import functools
import logging
import sys
import threading
import time
from datetime import timedelta
from pathlib import Path
from typing import Optional

# Thread-local assembly context for per-assembly log prefixes.
_assembly_context = threading.local()

# Thread-local per-phase wall-clock timing.  Enabled within a pipeline scope
# via begin_phase_timing()/end_phase_timing(); while enabled, each phase()
# call reports the elapsed time of the preceding phase on the same thread.
# Thread-local so concurrent assemblies (cluster mode) time independently.
_phase_timing = threading.local()


def begin_phase_timing() -> None:
    """Start per-phase wall-clock tracking on the current thread."""
    _phase_timing.active = True
    _phase_timing.name = None
    _phase_timing.start = 0.0


def _flush_step(log: logging.Logger) -> None:
    """Report the elapsed time of the open step, if any, and close it."""
    name = getattr(_phase_timing, "step_name", None)
    if name:
        elapsed = timedelta(seconds=round(time.monotonic() - _phase_timing.step_start))
        log.done(f"    ↳ {name} — {elapsed}")
    _phase_timing.step_name = None


def end_step() -> None:
    """Close the open step (see ``Logger.step``), reporting its elapsed time,
    while the enclosing phase keeps running."""
    _flush_step(logging.getLogger("dnadis.cli"))


def closes_steps(func):
    """Decorator: close the function's last open step when it returns or
    raises, so the step's time does not run on into the caller's code."""
    @functools.wraps(func)
    def wrapper(*args, **kwargs):
        try:
            return func(*args, **kwargs)
        finally:
            end_step()
    return wrapper


def end_phase_timing() -> None:
    """Stop per-phase tracking, flushing the final phase's elapsed time."""
    _flush_step(logging.getLogger("dnadis.cli"))
    if getattr(_phase_timing, "active", False):
        prev = getattr(_phase_timing, "name", None)
        if prev:
            elapsed = timedelta(seconds=round(time.monotonic() - _phase_timing.start))
            logging.getLogger("dnadis.cli").done(f"  ↳ {prev} — {elapsed}")
    _phase_timing.active = False
    _phase_timing.name = None


def set_assembly_context(name: str) -> None:
    """Set the assembly name for the current thread's log messages."""
    _assembly_context.name = name


def clear_assembly_context() -> None:
    """Clear the assembly name for the current thread."""
    _assembly_context.name = ""


def _get_assembly_prefix() -> str:
    """Return ``[name] `` if an assembly context is set, else ``""``."""
    name = getattr(_assembly_context, "name", "")
    return f"[{name}] " if name else ""


# ANSI escape codes for formatting
BOLD = "\033[1m"
RESET = "\033[0m"
# Colors for different log levels (used in terminal output)
GREEN = "\033[32m"
YELLOW = "\033[33m"
RED = "\033[31m"
CYAN = "\033[36m"


class FinalFinalizerFormatter(logging.Formatter):
    """Custom formatter matching [info], [warn], [error], [done] pattern."""

    def __init__(self, use_color: bool = True):
        super().__init__()
        self.use_color = use_color

    def format(self, record: logging.LogRecord) -> str:
        # Handle custom log levels
        level_name = record.levelname.lower()

        # Map log levels to tags
        tag_map = {
            "debug": "debug",
            "info": "info",
            "warning": "warn",
            "error": "error",
            "critical": "error",
            "phase": "info",  # Custom level for phase announcements
            "done": "done",   # Custom level for completion messages
        }

        tag = tag_map.get(level_name, level_name)

        # Format message
        msg = record.getMessage()

        asm = _get_assembly_prefix()

        # Check for phase or done messages (custom attribute)
        if hasattr(record, 'is_phase') and record.is_phase:
            if self.use_color:
                return f"{BOLD}{CYAN}[{tag}] {asm}{msg}{RESET}"
            return f"[{tag}] {asm}{msg}"
        elif hasattr(record, 'is_done') and record.is_done:
            if self.use_color:
                return f"{GREEN}[done]{RESET} {asm}{msg}"
            return f"[done] {asm}{msg}"
        else:
            return f"[{tag}] {asm}{msg}"


class StderrHandler(logging.StreamHandler):
    """Handler that always writes to stderr."""

    def __init__(self):
        super().__init__(sys.stderr)


# Custom log level for phase announcements
PHASE_LEVEL = 25  # Between INFO (20) and WARNING (30)
DONE_LEVEL = 21   # Just above INFO


def _add_custom_levels():
    """Add custom log levels for phase and done messages."""
    logging.addLevelName(PHASE_LEVEL, "PHASE")
    logging.addLevelName(DONE_LEVEL, "DONE")


def _phase(self, message, *args, **kwargs):
    """Log a phase announcement (bold formatting in terminal)."""
    # When per-phase timing is active on this thread, report the preceding
    # phase's elapsed time before announcing the new phase, then start the
    # clock for this one.
    _flush_step(self)
    if getattr(_phase_timing, "active", False):
        prev = getattr(_phase_timing, "name", None)
        if prev:
            elapsed = timedelta(seconds=round(time.monotonic() - _phase_timing.start))
            self.done(f"  ↳ {prev} — {elapsed}")
        _phase_timing.name = message
        _phase_timing.start = time.monotonic()
    if self.isEnabledFor(PHASE_LEVEL):
        # Add custom attribute for formatting
        kwargs.setdefault('extra', {})['is_phase'] = True
        self._log(PHASE_LEVEL, message, args, **kwargs)


def _step(self, message, *args, **kwargs):
    """Announce a step within the current phase, formatted like a phase.

    Unlike ``phase()``, it leaves the enclosing phase's clock running: the
    phase's elapsed time covers all of its steps.  Each step's own elapsed
    time is reported when the next step or phase starts, or at ``end_step()``.
    """
    _flush_step(self)
    if getattr(_phase_timing, "active", False):
        _phase_timing.step_name = message
        _phase_timing.step_start = time.monotonic()
    if self.isEnabledFor(PHASE_LEVEL):
        kwargs.setdefault('extra', {})['is_phase'] = True
        self._log(PHASE_LEVEL, message, args, **kwargs)


def _done(self, message, *args, **kwargs):
    """Log a completion message."""
    if self.isEnabledFor(DONE_LEVEL):
        kwargs.setdefault('extra', {})['is_done'] = True
        self._log(DONE_LEVEL, message, args, **kwargs)


# Add custom methods to Logger class
logging.Logger.phase = _phase
logging.Logger.step = _step
logging.Logger.done = _done


def setup_logging(
    verbose: bool = False,
    quiet: bool = False,
    log_file: Optional[str] = None,
) -> None:
    """Configure logging for dnadis.

    Sets up logging with the custom formatter that matches the existing
    [info], [warn], [error], [done] output pattern.

    Args:
        verbose: Enable DEBUG level logging
        quiet: Suppress INFO messages (only show warnings and errors)
        log_file: Optional path to also write logs to a file
    """
    _add_custom_levels()

    # Determine log level
    if verbose:
        level = logging.DEBUG
    elif quiet:
        level = logging.WARNING
    else:
        level = logging.INFO

    # Get root logger for dnadis
    root_logger = logging.getLogger("dnadis")
    root_logger.setLevel(logging.DEBUG)  # Allow all messages through
    root_logger.handlers.clear()  # Remove any existing handlers

    # Console handler (stderr)
    use_color = sys.stderr.isatty()
    console_handler = StderrHandler()
    console_handler.setLevel(level)
    console_handler.setFormatter(FinalFinalizerFormatter(use_color=use_color))
    root_logger.addHandler(console_handler)

    # File handler (optional)
    if log_file:
        log_path = Path(log_file)
        log_path.parent.mkdir(parents=True, exist_ok=True)
        file_handler = logging.FileHandler(log_path)
        file_handler.setLevel(logging.DEBUG)  # Always log everything to file
        file_handler.setFormatter(FinalFinalizerFormatter(use_color=False))
        root_logger.addHandler(file_handler)


def get_logger(name: str) -> logging.Logger:
    """Get a logger for a specific module.

    Args:
        name: Module name (e.g., "cli", "classifier")

    Returns:
        Configured logger instance with custom phase() and done() methods
    """
    return logging.getLogger(f"dnadis.{name}")
