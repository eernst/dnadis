#!/usr/bin/env python3
"""Own-assembly redundancy evidence for non-chromosome contigs.

Aligns every contig that is not chromosome-length (and not already called
organelle or rDNA) to the assembly's chromosome-length contigs with a
permissive preset (asm20), and records for each contig the target region
that best explains it: the largest collinear stretch of the contig matched
within one window of one target, with gap-compressed identity.

This separates contigs whose sequence is already in an assembled chromosome
(allelic copies, duplicated copies, assembly duplicates) from unique sequence
that only shares dispersed repeats with the chromosomes: repeat hits scatter
across a target and never fill one window.  Read depth of the contig and of
its matched region (``target_depth_ratio``) then tells those redundant cases
apart, and reads at the bases where the two copies differ tell allelic copies
from assembly duplicates (:func:`site_support`, :func:`classify_copy`).
"""
from __future__ import annotations

import gzip
import statistics
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Set, Tuple
import re

from dnadis.alignment.external_tools import run_minimap2
from dnadis.utils.io_utils import (
    merge_intervals,
    open_maybe_gzip,
    output_is_current,
    replace_if_changed,
)
from dnadis.utils.logging_config import get_logger
from dnadis.utils.sequence_utils import write_filtered_fasta

logger = get_logger("redundancy")

# Target window for one collinear stretch: the contig's length times this
# factor plus a fixed allowance, so insertions/deletions between the copies
# fit while dispersed repeat hits on the same target do not add up.
_WINDOW_FACTOR = 1.5
_WINDOW_PAD = 20_000

# is_own_assembly_copy() thresholds.  The haplotig arm rests on depth: both
# copies at <= 0.75 of the depth of the chromosome contig the copy matches
# (midway between one and two haplotypes), or of single-copy depth when that
# contig is lower or its depth unknown.  Its default identity floor only excludes unrelated sequence;
# asm20 rarely aligns half a contig collinearly below it, and haplotypes of a
# heterozygous hybrid can differ by 4-8%.  Single-copy loci that are not
# haplotypes of each other (X/Y gametologs in the heterogametic sex, paralogs
# in a set assembled apart from a collapsed one) also sit at half depth, so
# callers that cannot tie the copy to the contig's own chromosome pass a
# higher floor.
REDUNDANT_MIN_COV = 0.50
DUPLICATE_MIN_IDENTITY = 0.999
HAPLOTIG_MIN_IDENTITY = 0.90
HAPLOTIG_MAX_DEPTH_RATIO = 0.75

# classify_copy() thresholds (copy classes of non-chromosome contigs).  A
# contig is a copy when one window of a chromosome-length contig covers at
# least COPY_MIN_COV of it at COPY_MIN_IDENTITY or more; below that it shares
# only part of its sequence (or only repeats) with the chromosomes.  An allelic
# pair carries both haplotypes' reads between its two copies, so the contig and
# its region add up to about one chromosomal depth; a contig at haplotype
# depth whose region is at full depth is a third copy.  The defaults for the
# identity floor and the depth sum are the CLI defaults
# (--haplotig-min-identity, --haplotig-max-depth-sum).
COPY_MIN_COV = 0.80
COPY_MIN_IDENTITY = 0.90
FALSE_DUPLICATION_MAX_DEPTH_RATIO = 0.30
HAPLOTYPIC_MIN_IDENTITY = 0.97
HAPLOTYPIC_MAX_DEPTH_SUM = 1.30

# site_support() thresholds: at each base where the copies differ, the reads
# of both copies are pooled (a read lands on whichever copy it matches better
# locally, so reads of one haplotype do not stay on one copy).  A site is
# allelic when both bases are carried by a fair share of the pooled reads, an
# assembly error when one base is carried by almost none.
SITE_MIN_READS = 6
SITE_ALLELIC_MIN_FRAC = 0.25
SITE_ERROR_MAX_FRAC = 0.10
SITE_MIN_INFORMATIVE = 3
SITE_VERDICT_MIN_FRAC = 0.6
SITE_MAX_PER_PAIR = 200

_COMPLEMENT = str.maketrans("ACGTacgt", "TGCAtgca")
_CS_OPS = re.compile(r"(:[0-9]+|\*[a-z][a-z]|[=+\-~][A-Za-z0-9]+)")


@dataclass(frozen=True)
class DiffSite:
    """A base where a contig and its matched region differ (a substitution).

    ``query_base`` is the contig's base on the contig's forward strand,
    ``target_base`` the region's base on the target's forward strand.
    """

    query_pos: int   # 0-based
    target_pos: int  # 0-based
    query_base: str
    target_base: str
    reverse: bool    # contig aligned to the minus strand of the target


@dataclass
class RedundancyHit:
    """Best-explaining region of one contig on one chromosome-length contig."""

    target: str
    coverage: float           # fraction of the contig aligned within the window
    identity: Optional[float]  # gap-compressed (1 - de), weighted by block length
    target_start: int
    target_end: int
    n_alignments: int
    # Up to SITE_MAX_PER_PAIR substitutions, evenly spaced along the window's
    # alignments (the ones the reads are counted at); n_sites and
    # sites_digest describe all of them (the read-test cache key).
    sites: Tuple[DiffSite, ...] = ()
    n_sites: int = 0
    sites_digest: str = ""


@dataclass
class SiteSupport:
    """Pooled read support at the substitutions between a contig and its region."""

    n_sites: int = 0       # substitutions tested
    n_allelic: int = 0     # both bases carried by the reads
    n_error: int = 0       # one base carried by almost no read
    n_ambiguous: int = 0
    n_low_depth: int = 0

    @property
    def verdict(self) -> Optional[str]:
        """``allelic``, ``error`` or None when the sites do not decide."""
        informative = self.n_allelic + self.n_error
        if informative < SITE_MIN_INFORMATIVE:
            return None
        if self.n_allelic >= SITE_VERDICT_MIN_FRAC * informative:
            return "allelic"
        if self.n_error >= SITE_VERDICT_MIN_FRAC * informative:
            return "error"
        return None

    def as_text(self) -> str:
        """``allelic/error/ambiguous/low-depth`` counts, as written to TSV."""
        return f"{self.n_allelic}/{self.n_error}/{self.n_ambiguous}/{self.n_low_depth}"


@dataclass
class _Aln:
    qs: int
    qe: int
    ts: int
    te: int
    blen: int
    de: Optional[float]
    reverse: bool = False
    cs: str = ""


def _parse_paf(paf: Path) -> Dict[str, Tuple[int, Dict[str, List[_Aln]]]]:
    """query -> (query length, {target: primary alignments})."""
    out: Dict[str, Tuple[int, Dict[str, List[_Aln]]]] = {}
    with open_maybe_gzip(paf, "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 12:
                continue
            tags = {t[:2]: t[5:] for t in f[12:]}
            if tags.get("tp", "P") != "P":
                continue
            try:
                de = float(tags["de"]) if "de" in tags else None
                aln = _Aln(int(f[2]), int(f[3]), int(f[7]), int(f[8]), int(f[10]), de,
                           reverse=f[4] == "-", cs=tags.get("cs", ""))
                qlen = int(f[1])
            except ValueError:
                continue
            entry = out.setdefault(f[0], (qlen, defaultdict(list)))
            entry[1][f[5]].append(aln)
    return out


def _best_window(alns: List[_Aln], qlen: int) -> Tuple[float, List[_Aln]]:
    """Largest query coverage by alignments within one target window."""
    window = _WINDOW_FACTOR * qlen + _WINDOW_PAD
    alns = sorted(alns, key=lambda a: a.ts)
    best_cov, best_set = 0.0, []
    for i, first in enumerate(alns):
        members = [a for a in alns[i:] if a.ts < first.ts + window]
        _, covered = merge_intervals([(a.qs, a.qe) for a in members])
        cov = covered / qlen if qlen else 0.0
        if cov > best_cov:
            best_cov, best_set = cov, members
    return best_cov, best_set


def _gap_compressed_identity(alns: Iterable[_Aln]) -> Optional[float]:
    with_de = [a for a in alns if a.de is not None]
    total = sum(a.blen for a in with_de)
    if not total:
        return None
    return 1.0 - sum(a.de * a.blen for a in with_de) / total


def _diff_sites(aln: _Aln) -> List[DiffSite]:
    """Substitutions of one alignment, from its ``cs`` tag (short or long form).

    minimap2 writes ``cs`` along the target's forward strand; on a minus-strand
    alignment the query bases are reverse-complemented and the query position
    runs down from the alignment end.
    """
    out: List[DiffSite] = []
    t = aln.ts
    q_off = 0  # bases of query consumed, along the target
    for op in _CS_OPS.findall(aln.cs):
        kind, body = op[0], op[1:]
        if kind == ":":
            n = int(body)
            t += n
            q_off += n
        elif kind == "=":
            t += len(body)
            q_off += len(body)
        elif kind == "*":
            tb, qb = body[0].upper(), body[1].upper()
            if aln.reverse:
                qpos = aln.qe - 1 - q_off
                qb = qb.translate(_COMPLEMENT)
            else:
                qpos = aln.qs + q_off
            if tb in "ACGT" and qb in "ACGT":
                out.append(DiffSite(qpos, t, qb, tb, aln.reverse))
            t += 1
            q_off += 1
        elif kind == "+":
            q_off += len(body)
        elif kind == "-":
            t += len(body)
        elif kind == "~":  # intron (spliced alignment); not used with asm presets
            m = re.match(r"[a-z]{2}([0-9]+)[a-z]{2}", body)
            if m:
                t += int(m.group(1))
    return out


def _sites_digest(sites: Iterable[DiffSite]) -> str:
    import hashlib
    h = hashlib.sha1()
    for s in sites:
        h.update(f"{s.query_pos},{s.target_pos},{s.query_base}{s.target_base}{int(s.reverse)};".encode())
    return h.hexdigest()[:16]


def _evenly_spaced(sites: List[DiffSite], n: int = SITE_MAX_PER_PAIR) -> Tuple[DiffSite, ...]:
    if len(sites) <= n:
        return tuple(sites)
    step = len(sites) / n
    return tuple(sites[int(i * step)] for i in range(n))


def parse_redundancy_paf(paf: Path) -> Dict[str, Dict[str, RedundancyHit]]:
    """Per contig, the best window on each target contig it aligns to.

    Only the substitutions the read test uses are kept (:func:`_evenly_spaced`):
    divergent copies differ at millions of bases, and the hits go from the
    phase-6 job to the main process.
    """
    result: Dict[str, Dict[str, RedundancyHit]] = {}
    for query, (qlen, by_target) in _parse_paf(paf).items():
        per_target: Dict[str, RedundancyHit] = {}
        for target, alns in by_target.items():
            cov, members = _best_window(alns, qlen)
            if not members:
                continue
            sites = [s for a in members for s in _diff_sites(a)]
            per_target[target] = RedundancyHit(
                target=target,
                coverage=cov,
                identity=_gap_compressed_identity(members),
                target_start=min(a.ts for a in members),
                target_end=max(a.te for a in members),
                n_alignments=len(members),
                sites=_evenly_spaced(sites),
                n_sites=len(sites),
                sites_digest=_sites_digest(sites),
            )
        if per_target:
            result[query] = per_target
    return result


def is_own_assembly_copy(
    cov: Optional[float],
    identity: Optional[float],
    depth_ratio: Optional[float],
    target_depth_ratio: Optional[float],
    haplotig_min_identity: float = HAPLOTIG_MIN_IDENTITY,
    host_depth_ratio: Optional[float] = None,
) -> bool:
    """True when a contig is a second copy of sequence in its assembly's
    chromosome-length contigs.

    The contig must be covered at least ``REDUNDANT_MIN_COV`` by one window of
    a chromosome-length contig.  It is then a copy when the two are
    near-identical (reads cannot tell them apart), or when both it and the
    matched region sit at about half the depth of the matched chromosome
    contig (two haplotypes of one locus, which can differ by several percent)
    at no less than *haplotig_min_identity*.  A homeologous region of a
    polyploid aligns at similar identity but at full depth, so it is kept.
    Without depth only near-identical copies are called.

    Depth ratios are over single-copy depth.  *host_depth_ratio* is the
    matched chromosome contig's ``depth_ratio``: where the assembler kept one
    of two copies of a chromosome, that contig is at ~2x, and where it did
    assemble the two apart, both sit at ~1x, half its depth.  Below 1 or
    unknown, single-copy depth is used.  The limit follows the whole
    contig's median: where a contig is collapsed over only part of its
    length, a full-depth extra copy of one of its single-copy regions also
    passes.
    """
    if cov is None or identity is None or cov < REDUNDANT_MIN_COV:
        return False
    if identity >= DUPLICATE_MIN_IDENTITY:
        return True
    limit = HAPLOTIG_MAX_DEPTH_RATIO * max(1.0, host_depth_ratio or 1.0)
    return (
        identity >= haplotig_min_identity
        and depth_ratio is not None and depth_ratio <= limit
        and target_depth_ratio is not None and target_depth_ratio <= limit
    )


def best_hit(per_target: Dict[str, RedundancyHit]) -> RedundancyHit:
    """The target window covering the most of the contig (identity breaks ties)."""
    return max(per_target.values(), key=lambda h: (h.coverage, h.identity or 0.0))


def detect_redundancy(
    query_fasta: Path,
    chromosome_contigs: Set[str],
    candidate_contigs: Set[str],
    work_dir: Path,
    threads: int = 1,
) -> Dict[str, Dict[str, RedundancyHit]]:
    """Align candidate contigs to chromosome-length contigs; return best windows.

    Input FASTAs are rewritten only when their content changes, and the PAF is
    reused only while it is newer than both, so a rerun with unchanged
    classes reuses the alignment.
    """
    if not chromosome_contigs or not candidate_contigs:
        return {}
    work_dir.mkdir(parents=True, exist_ok=True)
    anchors_fa = work_dir / "chromosome_contigs.fa"
    candidates_fa = work_dir / "candidates.fa"
    for names, final in ((chromosome_contigs, anchors_fa), (candidate_contigs, candidates_fa)):
        tmp = final.with_name(final.name + ".tmp")
        write_filtered_fasta(query_fasta, tmp, names)
        replace_if_changed(tmp, final)

    paf = work_dir / "candidates_vs_chrs.paf.gz"
    if paf.exists() and (not output_is_current(paf, anchors_fa, candidates_fa)
                         or not _paf_has_cs(paf)):
        paf.unlink()
    ok = run_minimap2(
        ref=anchors_fa,
        qry=candidates_fa,
        paf_out=paf,
        threads=threads,
        preset="asm20",
        extra_args=["-c", "--cs"],
        gzip_output=True,
        err_path=work_dir / "candidates_vs_chrs.err",
    )
    if not ok:
        logger.warning("Redundancy alignment failed; no redundancy evidence")
        return {}
    hits = parse_redundancy_paf(paf)
    logger.done(
        f"Redundancy evidence: {len(hits)}/{len(candidate_contigs)} contigs "
        f"align to {len(chromosome_contigs)} chromosome-length contigs"
    )
    return hits


def _paf_has_cs(paf: Path) -> bool:
    """True when the PAF's first record carries a ``cs`` tag (or it is empty)."""
    try:
        with open_maybe_gzip(paf, "rt") as fh:
            line = fh.readline()
    except OSError:
        return False
    return not line or "\tcs:Z:" in line


def site_support(bam, contig: str, hit: RedundancyHit) -> SiteSupport:
    """Pool the reads of *contig* and of its matched region at each substitution.

    *bam* is an open ``pysam.AlignmentFile`` of the reads on the whole
    assembly.  At each site, the reads carrying the contig's base and those
    carrying the region's base are counted on both copies (on the contig's
    strand for the contig, the target's for the region).  Up to
    ``SITE_MAX_PER_PAIR`` sites, evenly spaced, are tested.
    """
    sites = _evenly_spaced(list(hit.sites))
    res = SiteSupport()
    idx = {"A": 0, "C": 1, "G": 2, "T": 3}
    on_query = _base_counts(bam, contig, [s.query_pos for s in sites])
    on_target = _base_counts(bam, hit.target, [s.target_pos for s in sites])
    for s in sites:
        cq = on_query[s.query_pos]
        ct = on_target[s.target_pos]
        if cq is None or ct is None:
            res.n_low_depth += 1
            res.n_sites += 1
            continue
        # Bases on the target strand: the contig's own base and the region's.
        q_on_t = s.query_base.translate(_COMPLEMENT) if s.reverse else s.query_base
        t_on_q = s.target_base.translate(_COMPLEMENT) if s.reverse else s.target_base
        n_q = cq[idx[s.query_base]] + ct[idx[q_on_t]]
        n_t = cq[idx[t_on_q]] + ct[idx[s.target_base]]
        res.n_sites += 1
        total = n_q + n_t
        if total < SITE_MIN_READS:
            res.n_low_depth += 1
            continue
        minor = min(n_q, n_t) / total
        if minor >= SITE_ALLELIC_MIN_FRAC:
            res.n_allelic += 1
        elif minor <= SITE_ERROR_MAX_FRAC:
            res.n_error += 1
        else:
            res.n_ambiguous += 1
    return res


# Sites closer than this are counted in one count_coverage call.
_SITE_SPAN_GAP = 20_000


def _base_counts(bam, contig: str, positions: Iterable[int],
                 ) -> Dict[int, Optional[Tuple[int, int, int, int]]]:
    """A/C/G/T read counts (primary and supplementary reads) at *positions*;
    None where *contig* is not in the alignment.

    One ``count_coverage`` call per stretch of positions less than
    ``_SITE_SPAN_GAP`` apart: each call walks every read overlapping it along
    the read's whole length, so one call per site cost 3-25x more with long
    reads.
    """
    out: Dict[int, Optional[Tuple[int, int, int, int]]] = {}
    pos = sorted(set(positions))
    i = 0
    while i < len(pos):
        j = i
        while j + 1 < len(pos) and pos[j + 1] - pos[j] <= _SITE_SPAN_GAP:
            j += 1
        start, end = pos[i], pos[j] + 1
        try:
            a, c, g, t = bam.count_coverage(contig, start, end, quality_threshold=0)
        except (ValueError, KeyError):
            a = None
        for p in pos[i:j + 1]:
            k = p - start
            out[p] = None if a is None else (a[k], c[k], g[k], t[k])
        i = j + 1
    return out


def classify_copy(
    cov: Optional[float],
    identity: Optional[float],
    depth_ratio: Optional[float],
    target_depth_ratio: Optional[float],
    verdict: Optional[str] = None,
    min_identity: float = HAPLOTYPIC_MIN_IDENTITY,
    max_depth_sum: float = HAPLOTYPIC_MAX_DEPTH_SUM,
    has_depth: bool = True,
    host_depth_ratio: Optional[float] = None,
) -> Optional[str]:
    """Copy class of a contig from its best window and read depth.

    Returns ``haplotypic_duplication``, ``false_duplication``, ``extra_copy``
    or ``redundant``, or None when the contig is not a copy (coverage below
    ``COPY_MIN_COV`` or identity below ``COPY_MIN_IDENTITY``).

    - Without read depth (*has_depth* False): ``false_duplication`` at
      ≥ ``DUPLICATE_MIN_IDENTITY`` (no read can tell such copies apart),
      otherwise ``redundant``.
    - Contig at ≥ ``HAPLOTIG_MAX_DEPTH_RATIO``: ``extra_copy`` (a segmental
      duplication, an extra homeolog, or collapsed repeat at ≥ 1.5×).
    - Contig below ``FALSE_DUPLICATION_MAX_DEPTH_RATIO``: the reads went to
      the other copy, ``false_duplication``.
    - In between, the reads at the substitutions decide (*verdict*): an
      assembly-error verdict is ``false_duplication``; an allelic verdict, or
      none at < ``DUPLICATE_MIN_IDENTITY``, is ``haplotypic_duplication`` when
      identity ≥ *min_identity* and contig + region depth ≤ *max_depth_sum*,
      else ``extra_copy`` (a copy at haplotype dosage beside a full-depth
      region: a third copy, or a paralog).  No verdict at
      ≥ ``DUPLICATE_MIN_IDENTITY`` is ``false_duplication``.

    Depth ratios are over single-copy depth, divided here by
    *host_depth_ratio*, the matched chromosome contig's ``depth_ratio``
    (floor 1, as in :func:`is_own_assembly_copy`): where the assembler kept
    one of two copies of a chromosome, that contig is at ~2x, and a haplotig
    of it at ~1x.
    """
    if cov is None or identity is None or cov < COPY_MIN_COV or identity < COPY_MIN_IDENTITY:
        return None
    if not has_depth or depth_ratio is None:
        return "false_duplication" if identity >= DUPLICATE_MIN_IDENTITY else "redundant"
    scale = max(1.0, host_depth_ratio or 1.0)
    depth_ratio /= scale
    if target_depth_ratio is not None:
        target_depth_ratio /= scale
    if depth_ratio > HAPLOTIG_MAX_DEPTH_RATIO:
        return "extra_copy"
    if depth_ratio < FALSE_DUPLICATION_MAX_DEPTH_RATIO or verdict == "error":
        return "false_duplication"
    if verdict is None and identity >= DUPLICATE_MIN_IDENTITY:
        return "false_duplication"
    if target_depth_ratio is None:
        return "redundant"
    if identity >= min_identity and depth_ratio + target_depth_ratio <= max_depth_sum:
        return "haplotypic_duplication"
    return "extra_copy"


def region_depth_median(
    regions_bed_gz: Path, regions: Dict[str, List[Tuple[int, int]]],
) -> Dict[Tuple[str, int, int], float]:
    """Median window depth over each (contig, start, end) region.

    Reads mosdepth ``*.regions.bed.gz`` once; windows are assigned to a
    region by their start position.
    """
    wanted: Dict[str, List[Tuple[int, int]]] = defaultdict(list)
    for contig, ivs in regions.items():
        wanted[contig].extend(ivs)
    values: Dict[Tuple[str, int, int], List[float]] = defaultdict(list)
    with gzip.open(regions_bed_gz, "rt") as fh:
        for line in fh:
            f = line.split("\t")
            ivs = wanted.get(f[0])
            if not ivs:
                continue
            ws, depth = int(f[1]), float(f[3])
            for s, e in ivs:
                if s <= ws < e:
                    values[(f[0], s, e)].append(depth)
    return {k: statistics.median(v) for k, v in values.items() if v}


def _pair_key(hit: RedundancyHit) -> str:
    """Identity of one contig-region pair and all its sites, for the cache."""
    n = hit.n_sites or len(hit.sites)
    digest = hit.sites_digest or _sites_digest(hit.sites)
    return f"{hit.target}:{hit.target_start}-{hit.target_end}:{n}:{digest}"


def _bam_stamp(bam_path: Optional[Path]) -> Optional[str]:
    if bam_path is None or not bam_path.exists():
        return None
    st = bam_path.stat()
    return f"{bam_path.resolve()}:{st.st_size}:{int(st.st_mtime)}"


def pair_site_support(
    pairs: Dict[str, RedundancyHit],
    bam_path: Optional[Path],
    cache_path: Path,
    reference: Optional[Path] = None,
) -> Dict[str, SiteSupport]:
    """Pooled read support for each contig's best window (see :func:`site_support`).

    Results are cached in *cache_path* per pair (keyed by the window and its
    sites) and per alignment file, so a rerun after the alignment was removed
    reuses the pairs it already tested.  Pairs not in the cache are tested
    only when *bam_path* exists; others get no support (and no verdict).
    """
    import json

    cache: Dict = {}
    if cache_path.exists():
        try:
            cache = json.loads(cache_path.read_text())
        except (OSError, ValueError):
            cache = {}
    stamp = _bam_stamp(bam_path)
    if stamp is not None and cache.get("alignment") not in (None, stamp):
        cache = {}  # realigned reads: earlier counts no longer apply
    cached_pairs: Dict = cache.get("pairs", {})

    out: Dict[str, SiteSupport] = {}
    todo: Dict[str, RedundancyHit] = {}
    for contig, hit in pairs.items():
        if not hit.sites:
            continue
        entry = cached_pairs.get(contig)
        if entry and entry.get("key") == _pair_key(hit):
            out[contig] = SiteSupport(*entry["counts"])
        else:
            todo[contig] = hit
    if todo and stamp is not None:
        try:
            import pysam
        except ImportError:
            logger.warning("pysam not installed; copy pairs are not tested with reads")
            return out
        kwargs = {"reference_filename": str(reference)} if reference else {}
        try:
            with pysam.AlignmentFile(str(bam_path), **kwargs) as bam:
                for contig, hit in todo.items():
                    sup = site_support(bam, contig, hit)
                    out[contig] = sup
                    cached_pairs[contig] = {
                        "key": _pair_key(hit),
                        "counts": [sup.n_sites, sup.n_allelic, sup.n_error,
                                   sup.n_ambiguous, sup.n_low_depth],
                    }
        except (OSError, ValueError, KeyError) as e:
            logger.warning(f"Copy pairs not tested with reads: cannot read {bam_path}: {e}")
            return {c: s for c, s in out.items() if c not in todo}
        cache = {"alignment": stamp, "pairs": cached_pairs}
        tmp = cache_path.with_name(cache_path.name + ".tmp")
        tmp.write_text(json.dumps(cache))
        tmp.replace(cache_path)
    elif todo:
        logger.warning(
            f"{len(todo)} copy pair(s) not tested with reads: they are new since "
            f"the run that tested the others and removed the read alignment "
            f"(remove the read_depth folder to realign, or use --keep-depth-bam)"
        )
    return out
