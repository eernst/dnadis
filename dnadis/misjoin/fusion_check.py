"""Misjoin verdicts on the fusion rows of ``rearrangements.tsv``.

A fusion call (``detection/rearrangements.py``) says that a contig's
alignments to the reference hold two nuclear chromosomes end to end.  The
reference alone cannot tell a fused chromosome from two chromosomes an
assembler joined.  In multi-assembly mode, ``run_fusion_misjoin_check()``
runs ``dnadis misjoin identify`` on the contigs with a fusion call, with
every other assembly of the run as a sister (and reads, when an alignment
to the input contigs is available), and writes the verdict of the junction
between the two chromosomes into the ``misjoin_*`` columns of that row.

The junction is the misjoin junction on the contig whose two sides are the
call's ``assigned_ref_id`` and ``partner_ref_id``, nearest ``junction_pos``.
When misjoin finds no such junction (its runs need ``min_side_bp`` of aligned
sequence on each chromosome), ``misjoin_call`` is ``no_junction``.
"""
from __future__ import annotations

import os
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Set, Tuple

from dnadis.misjoin import identify as idf
from dnadis.misjoin import sisters as sis
from dnadis.misjoin.junctions import HIC_DROP
from dnadis.output.tsv_output import REARRANGEMENT_MISJOIN_COLUMNS
from dnadis.utils.logging_config import get_logger

logger = get_logger("misjoin")


def read_rows(path: Path) -> Tuple[List[str], List[Dict[str, str]]]:
    """Header and rows of a plain tab-separated file (no quoting)."""
    with open(path) as fh:
        lines = [ln.rstrip("\n") for ln in fh if ln.strip()]
    if not lines:
        return [], []
    header = lines[0].split("\t")
    rows = []
    for ln in lines[1:]:
        vals = ln.split("\t")
        rows.append(dict(zip(header, vals + [""] * (len(header) - len(vals)))))
    return header, rows


def fusion_contigs(path: Path) -> Set[str]:
    """Input contig names with a fusion row in a rearrangements TSV."""
    _, rows = read_rows(path)
    return {r["original_name"] for r in rows if r.get("rearrangement_type") == "fusion"}


def _clean(v) -> str:
    return "" if v is None else str(v).replace("\t", " ").replace("\n", " ")


def _int(v: Optional[str]) -> Optional[int]:
    try:
        return int(float(v)) if v not in (None, "") else None
    except ValueError:
        return None


def junction_for_fusion(
    row: Dict[str, str], calls: List[idf.JunctionCall],
) -> Optional[idf.JunctionCall]:
    """The junction call between the fusion's two chromosomes on its contig
    (a reference junction: Hi-C drop candidates are not fusion junctions)."""
    pair = {row["assigned_ref_id"].lower(), (row.get("partner_ref_id") or "").lower()}
    cands = [
        jc for jc in calls
        if jc.junction.contig == row["original_name"] and jc.junction.kind != HIC_DROP
        and {jc.junction.left.ref_id.lower(), jc.junction.right.ref_id.lower()} == pair
    ]
    if not cands:
        return None
    pos = _int(row.get("junction_pos"))
    if pos is None:
        return min(cands, key=lambda jc: jc.junction.index)

    def dist(jc: idf.JunctionCall) -> int:
        j = jc.junction
        return 0 if j.start <= pos <= j.end else min(abs(pos - j.start), abs(pos - j.end))

    return min(cands, key=lambda jc: (dist(jc), jc.junction.index))


def verdict_fields(jc: Optional[idf.JunctionCall]) -> Dict[str, str]:
    """``misjoin_*`` column values for one fusion row."""
    if jc is None:
        out = {k: "" for k in REARRANGEMENT_MISJOIN_COLUMNS}
        out["misjoin_call"] = "no_junction"
        out["misjoin_evidence"] = ("no junction between the two chromosomes with "
                                   "misjoin's run rules")
        return out
    rows = idf.call_rows(jc)
    first = rows[0]

    def joined(key: str) -> str:
        # one entry per break (repeat_misjoin: two); ';' keeps readers from
        # taking "2715824,2757591" for one number with grouping marks
        vals = [r[key] for r in rows]
        return ";".join(v or "NA" for v in vals) if any(vals) else ""

    carry = sum(int(first[k] or 0) for k in ("n_carry", "n_nearby"))
    return {
        "misjoin_call": first["call"],
        "misjoin_action": first["action"],
        "misjoin_confidence": first["confidence"],
        "misjoin_break_pos": joined("break_pos"),
        "misjoin_sister_units": first["n_sister_units"],
        "misjoin_sister_carry": str(carry),
        "misjoin_sister_contradict": first["n_contradict"],
        "misjoin_reads_split": joined("reads_split"),
        "misjoin_reads_spanning": joined("reads_spanning"),
        "misjoin_flags": first["flags"],
        "misjoin_evidence": first["evidence"],
    }


def annotate_rearrangements_tsv(path: Path, calls: List[idf.JunctionCall]) -> int:
    """Fill the ``misjoin_*`` columns of the fusion rows of *path* in place.

    Columns missing from an older TSV are appended.  Returns the number of
    fusion rows annotated.
    """
    header, rows = read_rows(path)
    for col in ["junction_pos", *REARRANGEMENT_MISJOIN_COLUMNS]:
        if col not in header:
            header.append(col)
    n = 0
    for row in rows:
        for col in header:
            row.setdefault(col, "")
        if row.get("rearrangement_type") != "fusion":
            continue
        row.update(verdict_fields(junction_for_fusion(row, calls)))
        n += 1
    tmp = path.with_name(path.name + ".tmp")
    with open(tmp, "w") as fh:
        fh.write("\t".join(header) + "\n")
        for row in rows:
            fh.write("\t".join(_clean(row.get(col, "")) for col in header) + "\n")
    os.replace(tmp, path)
    return n


def run_fusion_misjoin_check(
    assemblies: Dict[str, sis.AssemblyOutputs],
    rearrangements: Dict[str, Path],
    work_dir: Path,
    fastas: Optional[Dict[str, Path]] = None,
    bams: Optional[Dict[str, Path]] = None,
    threads: int = 4,
    executor=None,
    cluster_config=None,
    params: Optional[idf.IdentifyParams] = None,
    run_paths: Optional[Dict[str, Path]] = None,
    derived_pairs: Optional[List[Tuple[str, str]]] = None,
    same_run_sisters: bool = False,
    exclude_sisters: Sequence[str] = (),
) -> Dict[str, List[Dict[str, str]]]:
    """Call the fusion junctions of every assembly and annotate its TSV.

    Args:
        assemblies: Every assembly of the run (targets and sisters).
        rearrangements: Assembly -> its rearrangements TSV.
        work_dir: Alignment cache (shared with ``dnadis misjoin identify``).
        fastas: Assembly -> input FASTA (default: its class FASTAs).
        bams: Assembly -> reads aligned to its input contigs (indexed BAM).
        threads: Threads for local alignments.
        executor, cluster_config: Submit sister alignments as SLURM jobs.
        params: misjoin parameters (default ``IdentifyParams()``).
        run_paths: Assembly -> the FASTA path that tells its hifiasm run
            (default: ``fastas``; ``dnadis scaffold`` gives the input FASTAs,
            since a broken FASTA's path has no hifiasm suffix).
        derived_pairs: ``NAME=OF`` pairs that are not sisters of each other.
        same_run_sisters: Keep assemblies of one hifiasm run as sisters.
        exclude_sisters: Assemblies that are no assembly's sister.

    Returns:
        Assembly -> verdict fields of its fusion rows, in TSV order.
    """
    contigs = {name: fusion_contigs(p) for name, p in rearrangements.items() if p.exists()}
    contigs = {name: c for name, c in contigs.items() if c}
    if not contigs:
        logger.info("Fusion misjoin check: no fusion calls")
        return {}
    fastas = dict(fastas or {})
    derived: Dict[str, Set[str]] = {}
    runs = dict(fastas, **(run_paths or {}))
    paths = {name: (str(runs[name]) if name in runs else None) for name in assemblies}
    if not same_run_sisters:
        for name, others in sis.same_run_groups(paths).items():
            derived.setdefault(name, set()).update(others)
    for a, b in derived_pairs or ():
        derived.setdefault(a, set()).add(b)
        derived.setdefault(b, set()).add(a)
    inputs = idf.IdentifyInputs(
        targets={name: assemblies[name] for name in sorted(contigs)},
        sisters={n: a for n, a in assemblies.items() if n not in set(exclude_sisters)},
        fastas=fastas, bams=dict(bams or {}), derived=derived,
    )
    n_calls = sum(len(c) for c in contigs.values())
    logger.info(f"Fusion misjoin check: {n_calls} fusion contigs in {len(contigs)} "
                f"assemblies, the other assemblies as sisters"
                + (f"; reads for {', '.join(sorted(set(inputs.bams) & set(contigs)))}"
                   if set(inputs.bams) & set(contigs) else ""))
    calls = idf.identify(inputs, work_dir, params or idf.IdentifyParams(), threads=threads,
                         contigs=contigs, executor=executor, cluster_config=cluster_config)
    out: Dict[str, List[Dict[str, str]]] = {}
    for name in sorted(contigs):
        path = rearrangements[name]
        n = annotate_rearrangements_tsv(path, calls.get(name, []))
        _, rows = read_rows(path)
        out[name] = [r for r in rows if r.get("rearrangement_type") == "fusion"]
        for r in out[name]:
            logger.info(f"{name} {r['contig']} {r['assigned_ref_id']}|{r['partner_ref_id']} "
                        f"fusion: misjoin {r['misjoin_call']}"
                        + (f" ({r['misjoin_action']}, {r['misjoin_confidence']}; "
                           f"{r['misjoin_sister_carry']} carry, "
                           f"{r['misjoin_sister_contradict']} contradict)"
                           if r["misjoin_action"] else ""))
        logger.done(f"{name}: misjoin verdicts on {n} fusion rows: {path}")
    return out
