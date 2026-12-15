#!/usr/bin/env python3
"""Build expected_differences.tsv from curated.tsv and the truth files.

    python benchmarks/human/build_inventory.py DATA_DIR [--out TSV]

DATA_DIR is the directory filled by fetch_data.sh. Rows added to the
hand-written ones in curated.tsv:

- chm13v1.0: the five rDNA array gaps v1.1 filled with model sequence
  (``v1.0_replaced_wi_rDNA_patch.bed``), ``none``.
- hg002v1.1: the pseudoautosomal regions (``chm13v2.0_PAR.bed``), ``info``
  rows expecting no call.
- grch38: falsely duplicated regions (GRC exclusions BED; Aganezov et al.
  2022). On a main chromosome they are copies within that chromosome, which
  dnadis does not call (``none``); the two unlocalized scaffolds made of
  them should be copies.  The benchmark runs without reads, and they are
  < 99.9% identical to their regions, so the class is ``redundant`` (a copy
  whose kind needs read depth to tell).
- grch38: every region of Porubsky et al. 2023 Table S4 (GRCh38
  misorientations, and inversions where GRCh38 or CHM13 carries the minor
  allele): GRCh38 and CHM13 differ in orientation there, so an inversion is
  expected, on CHM13 coordinates.
- hg002v1.1: inversions of Porubsky et al. 2023 Table S1 for which NA24385
  (HG002) has a phased genotype (1|1, 0|1, 1|0) and the Arbigent verdict is
  ``pass``, on CHM13 coordinates.

Inversion rows of at least ``MIN_INVERSION_BP`` (the dnadis inversion gate)
are ``scored``; shorter ones are ``info``. Porubsky et al. give 1-based
inclusive coordinates on T2T-CHM13v1.1 (identical to v2.0 on chr1-22, X);
rows here are 0-based half-open.
"""
from __future__ import annotations

import argparse
import csv
import re
import sys
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path
from typing import Dict, Iterator, List

HERE = Path(__file__).resolve().parent
COLUMNS = ["id", "query", "chrom", "coord_system", "start", "end", "type", "size_bp",
           "expected", "check", "verified", "source", "notes"]
MIN_INVERSION_BP = 50_000
PORUBSKY = "Porubsky et al. 2023 Genome Biol doi:10.1186/s13059-023-02919-8"
PORUBSKY_XLSX = "13059_2023_2919_MOESM2_ESM.xlsx"
HG002_SAMPLE = "NA24385"

_NS = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
_RNS = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}"
_COORD_RE = re.compile(r"^(chr[0-9XY]+):(\d+)-(\d+)$")


def read_xlsx(path: Path) -> Dict[str, List[List[str]]]:
    """Sheets of an .xlsx file as lists of rows (strings), standard library only.

    Only for the md5-checked file in sources.tsv (expat resolves no external
    entities; the checksum rules out a crafted file).
    """
    z = zipfile.ZipFile(path)
    shared: List[str] = []
    if "xl/sharedStrings.xml" in z.namelist():
        for si in ET.fromstring(z.read("xl/sharedStrings.xml")).findall(f"{_NS}si"):
            shared.append("".join(t.text or "" for t in si.iter(f"{_NS}t")))
    rels = {r.get("Id"): r.get("Target")
            for r in ET.fromstring(z.read("xl/_rels/workbook.xml.rels"))}
    sheets: Dict[str, List[List[str]]] = {}
    for sh in ET.fromstring(z.read("xl/workbook.xml")).find(f"{_NS}sheets"):
        target = rels[sh.get(f"{_RNS}id")].lstrip("/")
        if not target.startswith("xl/"):
            target = "xl/" + target
        rows = []
        for row in ET.fromstring(z.read(target)).iter(f"{_NS}row"):
            vals: Dict[int, str] = {}
            for c in row.findall(f"{_NS}c"):
                v = c.find(f"{_NS}v")
                if c.get("t") == "s" and v is not None:
                    val = shared[int(v.text)]
                elif c.get("t") == "inlineStr":
                    val = "".join(t.text or "" for t in c.iter(f"{_NS}t"))
                else:
                    val = v.text if v is not None and v.text else ""
                col = 0
                for ch in re.match(r"[A-Z]+", c.get("r")).group():
                    col = col * 26 + ord(ch) - 64
                vals[col - 1] = val.strip()
            if vals:
                rows.append([vals.get(j, "") for j in range(max(vals) + 1)])
        sheets[sh.get("name")] = rows
    return sheets


def _table(rows: List[List[str]], first_col: str) -> Iterator[Dict[str, str]]:
    """Data rows under the header row whose first cell is *first_col*."""
    header = None
    for r in rows:
        if header is None:
            if r and r[0] == first_col:
                header = r
            continue
        if r and r[0]:
            yield dict(zip(header, r))


def _sheet(sheets: Dict[str, List[List[str]]], prefix: str) -> List[List[str]]:
    want = prefix.replace("-", " ").lower()
    for name, rows in sheets.items():
        if name.replace("-", " ").lower().startswith(want):
            return rows
    raise KeyError(f"no sheet starting with {prefix!r} in {PORUBSKY_XLSX}")


def _bed(path: Path) -> Iterator[List[str]]:
    with path.open() as fh:
        for line in fh:
            if line.strip() and not line.startswith(("#", "track", "browser")):
                yield line.rstrip("\n").split("\t")


def _row(**kw) -> Dict[str, str]:
    return {c: str(kw.get(c, "")) for c in COLUMNS}


def _inversion_check(size: int) -> str:
    return "scored" if size >= MIN_INVERSION_BP else "info"


def rdna_rows(data: Path) -> List[Dict[str, str]]:
    out = []
    for f in _bed(data / "v1.0_replaced_wi_rDNA_patch.bed"):
        s, e = int(f[1]), int(f[2])
        out.append(_row(id=f"v10_{f[3] if len(f) > 3 else f[0]}", query="chm13v1.0", chrom=f[0],
                        coord_system="query", start=s, end=e, type="rdna_model", size_bp=e - s,
                        expected="none", check="info", verified="yes",
                        source="CHM13 changes/v1.0_to_v1.1 (rDNA patch BED)",
                        notes="v1.0 rDNA array gap (N run), filled with model sequence in v1.1; v1.0 coordinates"))
    return out


def par_rows(data: Path) -> List[Dict[str, str]]:
    out = []
    for f in _bed(data / "chm13v2.0_PAR.bed"):
        s, e = int(f[1]), int(f[2])
        arm = "PAR1" if s == 0 else "PAR2"
        out.append(_row(id=f"hg002_{f[0]}_{arm}", query="hg002v1.1", chrom=f[0],
                        coord_system="ref", start=s, end=e, type="par", size_bp=e - s,
                        expected="no_call", check="info", verified="yes",
                        source="CHM13 analysis_set chm13v2.0_PAR.bed",
                        notes="Present on both chrX and chrY of the reference; few unique minimizers"))
    return out


def false_dup_rows(data: Path) -> List[Dict[str, str]]:
    out = []
    # The file is 1-based inclusive despite the .bed name: its whole-scaffold
    # rows run from 1 to the scaffold length.
    for f in _bed(data / "GCA_000001405.15_GRCh38_GRC_exclusions_T2Tv2.bed"):
        chrom, s, e = f[0], int(f[1]) - 1, int(f[2])
        common = dict(query="grch38", chrom=chrom, coord_system="query", type="false_duplication",
                      verified="yes", source="Aganezov et al. 2022 Science doi:10.1126/science.abl3533; "
                                             "GIAB GRCh38 GRC exclusions BED")
        if chrom.endswith("_random") or chrom.startswith("chrUn"):
            out.append(_row(id=f"grch38_falsedup_{chrom}", start="", end="", size_bp=e - s,
                            expected="class:redundant", check="scored",
                            notes="Whole unlocalized scaffold duplicates sequence of a main chromosome "
                                  "(redundant: a copy, without reads to call it a false duplication)",
                            **common))
        else:
            out.append(_row(id=f"grch38_falsedup_{chrom}_{s}", start=s, end=e, size_bp=e - s,
                            expected="none", check="info",
                            notes="Copy within the same chromosome; dnadis calls no intrachromosomal duplication",
                            **common))
    return out


def grch38_orientation_rows(sheets) -> List[Dict[str, str]]:
    """Table S4: one region per GRCh38 region id, CHM13 coordinates from its chm13 row."""
    regions: Dict[str, Dict[str, str]] = {}
    for r in _table(_sheet(sheets, "Table S4"), "region.id"):
        regions.setdefault(r["region.id"], {})[r["asm.id"]] = r
    out = []
    for rid, by_asm in sorted(regions.items()):
        chm13 = by_asm["chm13"]
        m = _COORD_RE.match(chm13["genomic.coords"])
        chrom, s, e = m.group(1), int(m.group(2)) - 1, int(m.group(3))
        categ = chm13["categ"]
        kind = {"GRCh38.miso": "misorientation in GRCh38",
                "GRCh38.minor": "GRCh38 carries the minor allele",
                "CHM13.minor": "CHM13 carries the minor allele"}[categ]
        out.append(_row(id=f"grch38_inv_{rid.replace(':', '_').replace('-', '_')}", query="grch38",
                        chrom=chrom, coord_system="ref", start=s, end=e, type="inversion",
                        size_bp=e - s, expected="inversion", check=_inversion_check(e - s),
                        verified="yes", source=f"{PORUBSKY} Table S4",
                        notes=f"{kind}; GRCh38 {rid}"))
    return out


def hg002_inversion_rows(sheets) -> List[Dict[str, str]]:
    out = []
    for r in _table(_sheet(sheets, "Table S1"), "Chromosome"):
        gt = r.get(HG002_SAMPLE, "")
        if gt not in ("1|1", "0|1", "1|0") or r["Arbigent verdict"] != "pass":
            continue
        chrom, s, e = r["Chromosome"], int(r["Start"]) - 1, int(r["End"])
        zygosity = "homozygous" if gt == "1|1" else "heterozygous"
        out.append(_row(id=f"hg002_inv_{chrom}_{s}", query="hg002v1.1", chrom=chrom,
                        coord_system="ref", start=s, end=e, type="inversion", size_bp=e - s,
                        expected="inversion", check=_inversion_check(e - s), verified="yes",
                        source=f"{PORUBSKY} Table S1",
                        notes=f"{HG002_SAMPLE} {gt} ({zygosity}); callers: {r.get('Callerset support', '')}"))
    return out


def read_curated(path: Path) -> List[Dict[str, str]]:
    with path.open() as fh:
        lines = (ln for ln in fh if ln.strip() and not ln.startswith("#"))
        return [{c: r.get(c, "") or "" for c in COLUMNS} for r in csv.DictReader(lines, delimiter="\t")]


def build(data: Path, curated: Path = HERE / "curated.tsv") -> List[Dict[str, str]]:
    sheets = read_xlsx(data / PORUBSKY_XLSX)
    rows = (read_curated(curated) + rdna_rows(data) + par_rows(data) + false_dup_rows(data)
            + grch38_orientation_rows(sheets) + hg002_inversion_rows(sheets))
    ids = [r["id"] for r in rows]
    dups = sorted({i for i in ids if ids.count(i) > 1})
    if dups:
        raise ValueError(f"duplicate inventory ids: {dups}")
    return rows


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("data_dir", type=Path)
    ap.add_argument("--out", type=Path, default=HERE / "expected_differences.tsv")
    args = ap.parse_args(argv)
    rows = build(args.data_dir)
    with args.out.open("w") as fh:
        fh.write("# Generated by build_inventory.py from curated.tsv and the truth files in\n"
                 "# sources.tsv. Edit curated.tsv or build_inventory.py, not this file.\n")
        w = csv.DictWriter(fh, fieldnames=COLUMNS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    by = {}
    for r in rows:
        by.setdefault((r["query"], r["check"]), 0)
        by[(r["query"], r["check"])] += 1
    for (q, c), n in sorted(by.items()):
        print(f"{q}\t{c}\t{n}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
