#!/usr/bin/env python3
"""Score a dnadis run on the human-assembly benchmark against
expected_differences.tsv.

    python benchmarks/human/evaluate.py RESULTS_DIR [--inventory TSV] [--out DIR]

The expectation grammar and the scoring are in ``benchmarks/scoring.py``;
this file binds the human inventory and its chromosome set ``autosomes``
(chr1-chr22).
"""
from __future__ import annotations

import sys
from pathlib import Path
from typing import Dict, List, Optional

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import scoring  # noqa: E402
from scoring import (  # noqa: E402,F401
    CALL_CONFIDENCES, MIN_OVERLAP, Expectation, Outcome, QueryResults,
    _subgenome_sets, expectation_kind, read_results, recall, summarize,
    unmatched_calls, write_report,
)

INVENTORY = Path(__file__).with_name("expected_differences.tsv")
AUTOSOMES = [f"chr{i}" for i in range(1, 23)]
CHROM_SETS: Dict[str, List[str]] = {"autosomes": AUTOSOMES}


def read_inventory(path: Path = INVENTORY) -> List[Expectation]:
    return scoring.read_inventory(path, CHROM_SETS)


def evaluate(results_dir: Path, inventory: Optional[List[Expectation]] = None) -> List[Outcome]:
    return scoring.evaluate(results_dir, inventory if inventory is not None else read_inventory())


def main(argv: Optional[List[str]] = None) -> int:
    return scoring.main(argv, inventory=INVENTORY, chrom_sets=CHROM_SETS,
                        description=__doc__.split("\n\n")[0])


if __name__ == "__main__":
    sys.exit(main())
