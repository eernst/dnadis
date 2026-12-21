#!/usr/bin/env python3
"""Build the fragmented Col-0 query of the misjoin benchmark, with planted joins.

    python3 benchmarks/arabidopsis/misjoin/make_fragmented.py DATA_DIR OUT_FILE

Cuts the chromosomes of the Col-0 HiFi assembly (``col0_hifi`` in
sources.tsv, the assembly of the reads ``col0_hifi_reads``) at its scaffold
gaps and at random positions into contigs of a few Mb, then joins some of
the pieces wrongly, as an assembler can:

- ``between_chromosomes``: the ends of pieces of two chromosomes;
- ``scaffold_gap``: the same, across a 100 bp N run (a scaffolder's join);
- ``centromere``: the left arm of one chromosome to the right arm of another,
  inside their centromeric arrays;
- ``insertion``: a 50-300 kb piece of one chromosome inside a contig of
  another (two junctions);
- ``within_chromosome``: two pieces of one chromosome at least 5 Mb apart;
- ``inversion``: two neighboring pieces, the second reversed.

The other pieces are written as they are. Each contig is then reversed or
not at random and the contigs are shuffled, as an assembler's output order
and strand say nothing about the chromosome. The random generator is seeded,
so the build is the same on every run.

Writes DATA_DIR/OUT_FILE (plain FASTA, contigs ``frag_001``...) and the
truth beside it:

- OUT_FILE.parts.tsv: each contig's parts, in contig order, with their
  place in the Col-0 assembly (``chrom``, 0-based ``start``/``end``,
  ``strand`` of the part on the contig); gaps as ``gap`` rows;
- OUT_FILE.joins.tsv: one row per planted junction (``contig``, ``pos``:
  first base of the right part, 0-based; for a gap join ``gap_start`` and
  ``gap_end``), ``kind`` and the two parts' places.

OUT_FILE.inputs records this script and the input file (size and mtime);
the build is skipped while it matches. Runs on Python 3.6 (the system
python3 fetch_data.sh may find).
"""
import gzip
import hashlib
import json
import random
import re
import sys
from pathlib import Path
from typing import Dict, List, Optional, Tuple

HERE = Path(__file__).resolve().parent
BASE = "col0_hifi"
SEED = 20261221
MEAN_PIECE = 2_500_000          # mean distance between random cuts
MIN_PIECE = 300_000             # no piece shorter than this
GAP_MIN_N = 10                  # N runs the assembly's scaffold gaps are made of
JOIN_GAP_N = 100                # N run of a scaffold_gap join
INSERT_BP = (50_000, 300_000)
FAR_BP = 5_000_000              # within_chromosome: pieces at least this far apart
# Planted joins per kind (an insertion has two junctions).
N_JOINS = {"between_chromosomes": 4, "scaffold_gap": 2, "within_chromosome": 2,
           "inversion": 2, "insertion": 2}
# Chromosome pairs joined inside their centromeric arrays (left arm of the
# first to the right arm of the second).
CENTROMERE_PAIRS = (("chr1", "chr3"), ("chr4", "chr5"))
# Centromeric array: 100 kb windows whose sampled 20-mers recur in the window
# most often (CEN180 satellite), extended while windows keep a share of the peak.
WINDOW = 100_000
KMER = 20
SAMPLES = 8
ARRAY_SHARE = 0.3

Part = Tuple[str, int, int, str]   # chrom, start, end, strand ("gap", 0, n, "+" for a gap)


def source_files(sources: Path = HERE / "sources.tsv") -> Dict[str, str]:
    files = {}
    with sources.open() as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            files[f[0]] = f[2]
    return files


def _open(path: Path):
    with path.open("rb") as fh:
        gz = fh.read(2) == b"\x1f\x8b"
    return gzip.open(str(path), "rt") if gz else path.open()


def read_chromosomes(path: Path) -> Dict[str, str]:
    """Chromosomes chr1..chr5 by the ``chromosome: N`` of the GenBank headers."""
    seqs, name, chunks = {}, None, []
    with _open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name:
                    seqs[name] = "".join(chunks)
                m = re.search(r"chromosome: (\w+)", line)
                name = "chr" + m.group(1) if m else None
                chunks = []
            elif name:
                chunks.append(line.strip().upper())
    if name:
        seqs[name] = "".join(chunks)
    if sorted(seqs) != ["chr1", "chr2", "chr3", "chr4", "chr5"]:
        raise SystemExit(f"[error] {path.name}: expected chromosomes 1-5, got {sorted(seqs)}")
    return seqs


def gap_segments(seq: str) -> List[Tuple[int, int]]:
    """Stretches between N runs of at least GAP_MIN_N."""
    segs, start = [], 0
    for m in re.finditer("N{%d,}" % GAP_MIN_N, seq):
        if m.start() > start:
            segs.append((start, m.start()))
        start = m.end()
    if start < len(seq):
        segs.append((start, len(seq)))
    return segs


def centromeric_array(seq: str) -> Tuple[int, int]:
    """The run of windows around the one whose sampled k-mers recur most."""
    scores = []
    for w in range(0, len(seq) - WINDOW + 1, WINDOW):
        win = seq[w:w + WINDOW]
        counts = []
        for i in range(SAMPLES):
            off = (i * WINDOW) // SAMPLES
            kmer = win[off:off + KMER]
            if "N" not in kmer:
                counts.append(win.count(kmer))
        counts.sort()
        scores.append(counts[len(counts) // 2] if counts else 0)
    peak = max(range(len(scores)), key=lambda i: scores[i])
    floor = ARRAY_SHARE * scores[peak]
    lo = hi = peak
    while lo > 0 and scores[lo - 1] >= floor:
        lo -= 1
    while hi + 1 < len(scores) and scores[hi + 1] >= floor:
        hi += 1
    return lo * WINDOW, (hi + 1) * WINDOW


def _uniform(rng: random.Random, lo: int, hi: int) -> int:
    """Integer in [lo, hi); rng.random() only, so every Python gives the same."""
    return lo + int(rng.random() * (hi - lo))


def cut_pieces(seqs: Dict[str, str], forced: Dict[str, int], arrays: Dict[str, Tuple[int, int]],
               rng: random.Random) -> List[Part]:
    """Pieces of every chromosome: cut at its gaps, at *forced* positions and at
    random ones (outside the centromeric arrays), none shorter than MIN_PIECE."""
    pieces = []
    for chrom in sorted(seqs):
        for s, e in gap_segments(seqs[chrom]):
            cuts = [forced[chrom]] if chrom in forced and s < forced[chrom] < e else []
            pos = s
            while True:
                pos += int(rng.expovariate(1.0 / MEAN_PIECE))
                if pos >= e:
                    break
                a_lo, a_hi = arrays[chrom]
                if a_lo <= pos < a_hi:
                    continue
                if all(abs(pos - c) >= MIN_PIECE for c in cuts + [s, e]):
                    cuts.append(pos)
            bounds = [s] + sorted(cuts) + [e]
            pieces.extend((chrom, a, b, "+") for a, b in zip(bounds, bounds[1:]))
    return pieces


def _reverse(parts: List[Part]) -> List[Part]:
    flip = {"+": "-", "-": "+"}
    return [(c, s, e, flip[st]) for c, s, e, st in reversed(parts)]


def plant_joins(pieces: List[Part], seqs: Dict[str, str], cen_cuts: Dict[str, int],
                rng: random.Random) -> List[Tuple[List[Part], Optional[str]]]:
    """Contigs as part lists, each with the kind of its planted join (None: none)."""
    unused = list(pieces)
    contigs: List[Tuple[List[Part], Optional[str]]] = []

    def take(pred) -> Part:
        cands = [p for p in unused if pred(p)]
        if not cands:
            raise SystemExit("[error] not enough pieces to plant the joins; lower N_JOINS")
        p = cands[_uniform(rng, 0, len(cands))]
        unused.remove(p)
        return p

    def strand(p: Part) -> Part:
        return p if rng.random() < 0.5 else _reverse([p])[0]

    for left_chrom, right_chrom in CENTROMERE_PAIRS:
        left = take(lambda p: p[0] == left_chrom and p[2] == cen_cuts[left_chrom])
        right = take(lambda p: p[0] == right_chrom and p[1] == cen_cuts[right_chrom])
        contigs.append(([left, right], "centromere"))
    for _ in range(N_JOINS["between_chromosomes"]):
        a = take(lambda p: True)
        b = take(lambda p: p[0] != a[0])
        contigs.append(([a, strand(b)], "between_chromosomes"))
    for _ in range(N_JOINS["scaffold_gap"]):
        a = take(lambda p: True)
        b = take(lambda p: p[0] != a[0])
        contigs.append(([a, ("gap", 0, JOIN_GAP_N, "+"), strand(b)], "scaffold_gap"))
    for _ in range(N_JOINS["within_chromosome"]):
        a = take(lambda p: any(q[0] == p[0] and q[1] >= p[2] + FAR_BP for q in unused))
        b = take(lambda p: p[0] == a[0] and p[1] >= a[2] + FAR_BP)
        contigs.append(([a, b], "within_chromosome"))
    for _ in range(N_JOINS["inversion"]):
        # neighbors: the second piece starts where the first ends (a random cut)
        a = take(lambda p: any(q[0] == p[0] and q[1] == p[2] for q in unused))
        b = take(lambda p: p[0] == a[0] and p[1] == a[2])
        contigs.append(([a, _reverse([b])[0]], "inversion"))
    for _ in range(N_JOINS["insertion"]):
        host = take(lambda p: p[2] - p[1] >= 3 * MIN_PIECE)
        donor = take(lambda p: p[0] != host[0] and p[2] - p[1] >= MIN_PIECE + INSERT_BP[1])
        n = _uniform(rng, INSERT_BP[0], INSERT_BP[1])
        insert = (donor[0], donor[2] - n, donor[2], "+")
        unused.append((donor[0], donor[1], donor[2] - n, "+"))   # the rest stays a contig
        mid = (host[1] + host[2]) // 2
        contigs.append(([(host[0], host[1], mid, "+"), strand(insert),
                         (host[0], mid, host[2], "+")], "insertion"))
    contigs.extend(([p], None) for p in unused)
    return contigs


def _revcomp(s: str) -> str:
    return s[::-1].translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))


def part_seq(seqs: Dict[str, str], part: Part) -> str:
    chrom, s, e, st = part
    if chrom == "gap":
        return "N" * (e - s)
    sub = seqs[chrom][s:e]
    return sub if st == "+" else _revcomp(sub)


def _place(part: Part) -> str:
    chrom, s, e, st = part
    return "gap" if chrom == "gap" else f"{chrom}:{s}-{e}:{st}"


def build(base: Path, out_path: Path) -> None:
    rng = random.Random(SEED)
    seqs = read_chromosomes(base)
    arrays = {c: centromeric_array(seqs[c]) for c in sorted(seqs)}
    cen_cuts = {}
    for pair in CENTROMERE_PAIRS:
        for c in pair:
            lo, hi = arrays[c]
            cen_cuts[c] = lo + (hi - lo) * 2 // 5
    pieces = cut_pieces(seqs, cen_cuts, arrays, rng)
    contigs = plant_joins(pieces, seqs, cen_cuts, rng)
    # assembler order and strand
    contigs = [(_reverse(parts) if rng.random() < 0.5 else parts, kind) for parts, kind in contigs]
    for i in range(len(contigs) - 1, 0, -1):
        j = _uniform(rng, 0, i + 1)
        contigs[i], contigs[j] = contigs[j], contigs[i]

    part_path = out_path.with_name(out_path.name + ".part")
    parts_rows = ["contig\tcontig_start\tcontig_end\tchrom\tstart\tend\tstrand"]
    join_rows = ["contig\tpos\tgap_start\tgap_end\tkind\tleft\tright"]
    with part_path.open("w") as out:
        for n, (parts, kind) in enumerate(contigs, start=1):
            name = f"frag_{n:03d}"
            seq = "".join(part_seq(seqs, p) for p in parts)
            out.write(f">{name}\n")
            for i in range(0, len(seq), 80):
                out.write(seq[i:i + 80] + "\n")
            pos = 0
            bounds = []
            for p in parts:
                end = pos + (p[2] - p[1])
                parts_rows.append(f"{name}\t{pos}\t{end}\t" + "\t".join(map(str, p)))
                bounds.append((pos, end, p))
                pos = end
            if kind is None:
                continue
            seq_parts = [b for b in bounds if b[2][0] != "gap"]
            for (ls, le, lp), (rs, re_, rp) in zip(seq_parts, seq_parts[1:]):
                # an insertion's host halves meet only around the insert
                if kind == "insertion" and lp[0] == rp[0] and lp[2] == rp[1]:
                    continue
                gap = (le, rs) if rs > le else ("", "")
                join_rows.append(f"{name}\t{rs}\t{gap[0]}\t{gap[1]}\t{kind}\t{_place(lp)}\t{_place(rp)}")
    Path(str(out_path) + ".parts.tsv").write_text("\n".join(parts_rows) + "\n")
    Path(str(out_path) + ".joins.tsv").write_text("\n".join(join_rows) + "\n")
    part_path.replace(out_path)
    n_joins = len(join_rows) - 1
    print(f"[info] {len(contigs)} contigs, {n_joins} planted junctions; centromeric arrays: "
          + ", ".join(f"{c} {a[0] // 1000}-{a[1] // 1000} kb" for c, a in sorted(arrays.items())))


def inputs_record(*inputs: Path) -> str:
    """What the query is built from: this script and each input file."""
    script = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    files = [{"file": p.name, "size": p.stat().st_size, "mtime_ns": p.stat().st_mtime_ns}
             for p in inputs]
    return json.dumps({"script_sha256": script, "inputs": files}, sort_keys=True) + "\n"


def _record_path(out_path: Path) -> Path:
    return out_path.with_name(out_path.name + ".inputs")


def is_current(out_path: Path, *inputs: Path) -> bool:
    rec = _record_path(out_path)
    truth = [Path(str(out_path) + s) for s in (".parts.tsv", ".joins.tsv")]
    if not out_path.is_file() or out_path.stat().st_size == 0 or not rec.is_file():
        return False
    if not all(t.is_file() for t in truth):
        return False
    return rec.read_text() == inputs_record(*inputs)


def main(argv=None) -> int:
    argv = sys.argv[1:] if argv is None else argv
    if len(argv) != 2:
        print(__doc__.strip().splitlines()[2].strip(), file=sys.stderr)
        return 2
    data, out_path = Path(argv[0]), Path(argv[0]) / argv[1]
    base = data / source_files()[BASE]
    if is_current(out_path, base):
        print(f"[done] {out_path.name} (built earlier)")
        return 0
    print(f"[info] building {out_path.name} from {base.name}")
    record = _record_path(out_path)
    if record.exists():
        record.unlink()
    build(base, out_path)
    record.write_text(inputs_record(base))
    print(f"[done] {out_path.name}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
