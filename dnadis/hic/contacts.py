"""A binned Hi-C contact index from a query-name-sorted BAM.

The BAM holds Hi-C pairs aligned to an assembly's contigs (bwa-mem ``-5SP``,
samblaster-marked, query-name sorted, as YaHS reads them).  One pass over it
takes each pair's primary R1 and R2 (adjacent by name), drops pairs with an
unmapped or duplicate-marked mate, lifts both mates through an AGP lift to the
input sequences (``agp.Lift``) and counts them in two classes:

* ``unique``: both mates at MAPQ >= ``min_mapq``;
* ``low``: the rest.  Pairs in near-identical homeologous or haplotype copies
  land here, so a join they cannot place reads as uninformative rather than
  unsupported.

Two layouts per class:

* ``cis``: per input sequence, contacts between fine bins i and i + d for
  d <= D (``max_cis`` / ``fine_bin``), one ``(n_bins, D + 1)`` block per
  sequence stacked into one int32 array (``cis_offsets`` gives each block's
  first row).  Crossing counts for any point and window up to ``max_cis``
  come from prefix sums along each diagonal (``evidence.py``).
* ``coarse``: every pair, cis and trans, on one global axis of coarse bins,
  as the sorted keys ``i * G + j`` (i <= j) of the upper triangle and their
  counts.

The index is cached next to its record (``*.json``: BAM path, size and mtime,
AGP digests, input sequences, settings, ``HIC_INDEX_VERSION``) and rebuilt
whenever the record differs.
"""
from __future__ import annotations

import hashlib
import json
import time
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

from dnadis.hic.agp import Lift
from dnadis.utils.logging_config import get_logger

logger = get_logger("hic")

# Bump when a change can alter the index for the same inputs.
HIC_INDEX_VERSION = 1
CLASSES = ("unique", "low")
_CHUNK_PAIRS = 2_000_000
_FLAG_UNMAPPED, _FLAG_MATE_UNMAPPED, _FLAG_REVERSE = 0x4, 0x8, 0x10
_FLAG_R1, _FLAG_R2 = 0x40, 0x80
_FLAG_SECONDARY, _FLAG_DUP, _FLAG_SUPPLEMENTARY = 0x100, 0x400, 0x800


@dataclass
class IndexParams:
    min_mapq: int = 10
    fine_bin: int = 5_000
    max_cis: int = 1_000_000
    coarse_bin: int = 100_000

    @property
    def diagonals(self) -> int:
        return self.max_cis // self.fine_bin


@dataclass
class PairStats:
    pairs: int = 0          # name groups with a primary R1 and R2
    duplicate: int = 0
    unmapped: int = 0       # either mate unmapped
    unplaced: int = 0       # either mate outside the lifted objects
    unique: int = 0
    low: int = 0
    unique_cis: int = 0
    unique_trans: int = 0
    seconds: float = 0.0


@dataclass
class ContactIndex:
    names: List[str]
    lengths: List[int]
    params: IndexParams
    cis: Dict[str, np.ndarray]                  # class -> (rows, D + 1) int32
    cis_offsets: np.ndarray                     # per sequence first row; last = rows
    coarse_offsets: np.ndarray                  # per sequence first coarse bin; last = G
    coarse_keys: Dict[str, np.ndarray]          # class -> sorted int64 keys
    coarse_counts: Dict[str, np.ndarray]        # class -> int64 counts
    stats: PairStats = field(default_factory=PairStats)

    @property
    def n_coarse(self) -> int:
        return int(self.coarse_offsets[-1])

    def seq_index(self, name: str) -> int:
        return self.names.index(name)

    def cis_block(self, name: str, cls: str = "unique") -> np.ndarray:
        i = self.seq_index(name)
        return self.cis[cls][self.cis_offsets[i]:self.cis_offsets[i + 1]]

    def coarse_dense(self, cls: str = "unique") -> np.ndarray:
        """The symmetric coarse matrix (G x G, int64); for evidence on ends and
        trans partners."""
        g = self.n_coarse
        m = np.zeros((g, g), dtype=np.int64)
        k, c = self.coarse_keys[cls], self.coarse_counts[cls]
        i, j = k // g, k % g
        m[i, j] += c
        off = i != j
        m[j[off], i[off]] += c[off]
        return m

    # ------------------------------------------------------------- storage
    def save(self, path: Path) -> None:
        path = Path(path)
        path.parent.mkdir(parents=True, exist_ok=True)
        tmp = path.with_name(path.name + ".tmp.npz")
        arrays = {"cis_offsets": self.cis_offsets, "coarse_offsets": self.coarse_offsets,
                  "lengths": np.array(self.lengths, dtype=np.int64)}
        for cls in CLASSES:
            arrays[f"cis_{cls}"] = self.cis[cls]
            arrays[f"coarse_keys_{cls}"] = self.coarse_keys[cls]
            arrays[f"coarse_counts_{cls}"] = self.coarse_counts[cls]
        np.savez_compressed(tmp, **arrays)
        meta = {"names": self.names, "params": asdict(self.params),
                "stats": asdict(self.stats)}
        tmp_meta = path.with_name(path.name + ".meta.json.tmp")
        tmp_meta.write_text(json.dumps(meta))
        tmp.replace(path)
        tmp_meta.replace(path.with_name(path.name + ".meta.json"))

    @classmethod
    def load(cls, path: Path) -> "ContactIndex":
        path = Path(path)
        meta = json.loads(path.with_name(path.name + ".meta.json").read_text())
        with np.load(path) as z:
            return cls(
                names=list(meta["names"]), lengths=[int(x) for x in z["lengths"]],
                params=IndexParams(**meta["params"]),
                cis={c: z[f"cis_{c}"] for c in CLASSES},
                cis_offsets=z["cis_offsets"], coarse_offsets=z["coarse_offsets"],
                coarse_keys={c: z[f"coarse_keys_{c}"] for c in CLASSES},
                coarse_counts={c: z[f"coarse_counts_{c}"] for c in CLASSES},
                stats=PairStats(**meta["stats"]),
            )


# ---------------------------------------------------------------------------
# Building
# ---------------------------------------------------------------------------
class _Accumulator:
    def __init__(self, names: Sequence[str], lengths: Sequence[int], p: IndexParams):
        self.p = p
        self.lengths = np.array(lengths, dtype=np.int64)
        nb = (self.lengths + p.fine_bin - 1) // p.fine_bin
        self.cis_offsets = np.zeros(len(names) + 1, dtype=np.int64)
        self.cis_offsets[1:] = np.cumsum(nb)
        cb = (self.lengths + p.coarse_bin - 1) // p.coarse_bin
        self.coarse_offsets = np.zeros(len(names) + 1, dtype=np.int64)
        self.coarse_offsets[1:] = np.cumsum(cb)
        self.width = p.diagonals + 1
        rows = int(self.cis_offsets[-1])
        self.cis = {c: np.zeros(rows * self.width, dtype=np.int32) for c in CLASSES}
        self.coarse_parts: Dict[str, List[Tuple[np.ndarray, np.ndarray]]] = {c: [] for c in CLASSES}
        self.coarse_pending = {c: 0 for c in CLASSES}

    def add(self, oa, pa, ob, pb, unique, stats: PairStats) -> None:
        p = self.p
        for cls, sel in (("unique", unique), ("low", ~unique)):
            a, xa, b, xb = oa[sel], pa[sel], ob[sel], pb[sel]
            setattr(stats, cls, getattr(stats, cls) + int(len(a)))
            cis = a == b
            if cls == "unique":
                stats.unique_cis += int(cis.sum())
                stats.unique_trans += int((~cis).sum())
            lo = np.minimum(xa[cis], xb[cis])
            hi = np.maximum(xa[cis], xb[cis])
            seq = a[cis]
            blo, bhi = lo // p.fine_bin, hi // p.fine_bin
            d = bhi - blo
            keep = d <= p.diagonals
            idx = (self.cis_offsets[seq[keep]] + blo[keep]) * self.width + d[keep]
            if len(idx):
                self.cis[cls] += np.bincount(idx, minlength=len(self.cis[cls])).astype(np.int32)
            g = self.coarse_offsets[-1]
            ga = self.coarse_offsets[a] + xa // p.coarse_bin
            gb = self.coarse_offsets[b] + xb // p.coarse_bin
            key = np.minimum(ga, gb) * g + np.maximum(ga, gb)
            if len(key):
                k, c = np.unique(key, return_counts=True)
                self.coarse_parts[cls].append((k, c))
                self.coarse_pending[cls] += len(k)
                if self.coarse_pending[cls] > 20_000_000:
                    self._compact(cls)

    def _compact(self, cls: str) -> None:
        parts = self.coarse_parts[cls]
        if len(parts) <= 1:
            return
        k = np.concatenate([x for x, _ in parts])
        c = np.concatenate([y for _, y in parts])
        uk, inv = np.unique(k, return_inverse=True)
        self.coarse_parts[cls] = [(uk, np.bincount(inv, weights=c).astype(np.int64))]
        self.coarse_pending[cls] = len(uk)

    def finish(self, names, stats: PairStats) -> ContactIndex:
        keys, counts = {}, {}
        for cls in CLASSES:
            self._compact(cls)
            parts = self.coarse_parts[cls]
            keys[cls] = parts[0][0].astype(np.int64) if parts else np.zeros(0, dtype=np.int64)
            counts[cls] = parts[0][1].astype(np.int64) if parts else np.zeros(0, dtype=np.int64)
        return ContactIndex(
            names=list(names), lengths=[int(x) for x in self.lengths], params=self.p,
            cis={c: self.cis[c].reshape(-1, self.width) for c in CLASSES},
            cis_offsets=self.cis_offsets, coarse_offsets=self.coarse_offsets,
            coarse_keys=keys, coarse_counts=counts, stats=stats)


def check_name_grouped(header: dict, path) -> None:
    """Raise ValueError for a BAM whose pairs are not next to each other."""
    hd = header.get("HD", {}) if isinstance(header, dict) else {}
    so, go = hd.get("SO", ""), hd.get("GO", "")
    if so == "coordinate":
        raise ValueError(f"{path} is coordinate-sorted; Hi-C pairs must be next to each other "
                         f"(query-name sorted, as YaHS reads them: samtools sort -n)")
    if so not in ("queryname", "unsorted", "") or (so == "unsorted" and go not in ("query", "")):
        logger.warning(f"{path}: header SO:{so} GO:{go}; reading mates as adjacent records")


def iter_pairs(records, stats: PairStats):
    """(ref_id, pos, mapq) of R1 and R2 for every name group with a primary R1
    and R2, neither unmapped nor duplicate-marked.  *records* yield pysam
    alignments in name order; positions are 5' ends."""
    name = None
    r1 = r2 = None
    unmapped = dup = False
    for r in records:
        f = r.flag
        if f & (_FLAG_SECONDARY | _FLAG_SUPPLEMENTARY):
            continue
        q = r.query_name
        if q != name:
            if r1 is not None and r2 is not None:
                stats.pairs += 1
                if unmapped:
                    stats.unmapped += 1
                elif dup:
                    stats.duplicate += 1
                else:
                    yield r1, r2
            name, r1, r2, unmapped, dup = q, None, None, False, False
        if f & (_FLAG_UNMAPPED | _FLAG_MATE_UNMAPPED):
            unmapped = True
            rec = (-1, -1, 0)
        else:
            pos = r.reference_end - 1 if f & _FLAG_REVERSE else r.reference_start
            rec = (r.reference_id, pos, r.mapping_quality)
        dup = dup or bool(f & _FLAG_DUP)
        if f & _FLAG_R2:
            r2 = rec
        else:
            r1 = rec
    if r1 is not None and r2 is not None:
        stats.pairs += 1
        if unmapped:
            stats.unmapped += 1
        elif dup:
            stats.duplicate += 1
        else:
            yield r1, r2


def build_index(bam_path: Path, lift: Lift, lengths: Sequence[int], params: IndexParams,
                threads: int = 4, records=None) -> ContactIndex:
    """Stream *bam_path* once into a ``ContactIndex`` over ``lift.objects``
    (*lengths* in the same order).  *records* replaces the BAM (tests)."""
    t0 = time.time()
    stats = PairStats()
    acc = _Accumulator(lift.objects, lengths, params)
    bam = None
    if records is None:
        import pysam

        bam = pysam.AlignmentFile(str(bam_path), "rb", threads=max(1, threads),
                                  check_sq=False)
        check_name_grouped(bam.header.to_dict(), bam_path)
        records = bam.fetch(until_eof=True)
    buf: List[List[int]] = [[] for _ in range(6)]

    def flush():
        if not buf[0]:
            return
        ra, pa, qa, rb, pb, qb = (np.array(x, dtype=np.int64) for x in buf)
        for x in buf:
            x.clear()
        oa, xa = lift.lift(ra, pa)
        ob, xb = lift.lift(rb, pb)
        placed = (oa >= 0) & (ob >= 0)
        stats.unplaced += int((~placed).sum())
        unique = np.minimum(qa, qb)[placed] >= params.min_mapq
        acc.add(oa[placed], xa[placed], ob[placed], xb[placed], unique, stats)

    try:
        for (ra, pa, qa), (rb, pb, qb) in iter_pairs(records, stats):
            buf[0].append(ra); buf[1].append(pa); buf[2].append(qa)
            buf[3].append(rb); buf[4].append(pb); buf[5].append(qb)
            if len(buf[0]) >= _CHUNK_PAIRS:
                flush()
                logger.debug(f"{stats.pairs:,} pairs read")
        flush()
    finally:
        if bam is not None:
            bam.close()
    stats.seconds = round(time.time() - t0, 1)
    return acc.finish(lift.objects, stats)


# ---------------------------------------------------------------------------
# Cache
# ---------------------------------------------------------------------------
def _stamp(path: Path) -> Dict[str, object]:
    st = Path(path).stat()
    return {"path": str(Path(path).resolve()), "size": st.st_size, "mtime_ns": st.st_mtime_ns}


def objects_digest(names: Sequence[str], lengths: Sequence[int]) -> str:
    h = hashlib.sha1()
    for n, l in zip(names, lengths):
        h.update(f"{n}\t{l}\n".encode())
    return h.hexdigest()


def index_record(bam: Path, agp_sha1s: Sequence[str], names: Sequence[str],
                 lengths: Sequence[int], params: IndexParams) -> dict:
    return {"version": HIC_INDEX_VERSION, "bam": _stamp(bam), "agps": list(agp_sha1s),
            "objects": objects_digest(names, lengths), "params": asdict(params)}


def cache_current(cache: Path, bam: Path, lift: Lift, lengths: Sequence[int],
                  agp_sha1s: Sequence[str], params: IndexParams) -> bool:
    """Whether the index at *cache* was built from these inputs."""
    cache = Path(cache)
    rec_path = cache.with_name(cache.name + ".json")
    if not (cache.exists() and rec_path.exists()):
        return False
    try:
        return json.loads(rec_path.read_text()) == index_record(
            bam, agp_sha1s, lift.objects, lengths, params)
    except (OSError, ValueError, KeyError):
        return False


def load_or_build(cache: Path, bam: Path, lift: Lift, lengths: Sequence[int],
                  agp_sha1s: Sequence[str], params: IndexParams, threads: int = 4,
                  label: str = "") -> ContactIndex:
    """The cached index at *cache* when its record matches, else a new one
    (written to *cache* with its record)."""
    cache = Path(cache)
    rec_path = cache.with_name(cache.name + ".json")
    want = index_record(bam, agp_sha1s, lift.objects, lengths, params)
    if cache.exists() and rec_path.exists():
        try:
            if json.loads(rec_path.read_text()) == want:
                logger.info(f"{label}: Hi-C contact index reused from {cache}")
                return ContactIndex.load(cache)
        except (OSError, ValueError, KeyError) as e:
            logger.warning(f"{label}: cached Hi-C index unreadable ({e}); rebuilding")
    logger.info(f"{label}: building the Hi-C contact index from {bam}")
    idx = build_index(bam, lift, lengths, params, threads)
    s = idx.stats
    logger.info(
        f"{label}: {s.pairs:,} Hi-C pairs: {s.duplicate:,} duplicates, {s.unmapped:,} with an "
        f"unmapped mate, {s.unplaced:,} outside the input sequences, {s.unique:,} at MAPQ >= "
        f"{params.min_mapq} ({s.unique_cis:,} cis, {s.unique_trans:,} trans), {s.low:,} below "
        f"({s.seconds:.0f} s)")
    idx.save(cache)
    rec_path.write_text(json.dumps(want, indent=1))
    return idx
