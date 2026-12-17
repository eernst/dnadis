"""Copy classes of non-chromosome contigs: difference sites, pooled read
support, class rule, INSDC roles, heterozygosity."""
from __future__ import annotations

import gzip
from types import SimpleNamespace

import pytest

from dnadis.classification.copies import apply_copy_classes, insdc_role
from dnadis.detection.redundancy import (
    DiffSite,
    RedundancyHit,
    SiteSupport,
    _Aln,
    _diff_sites,
    classify_copy,
    parse_redundancy_paf,
    site_support,
)


def test_diff_sites_plus_strand():
    # 10 matches, T(target)->C(query), 5 matches, 2-bp insertion in the query,
    # 3 matches, 1-bp deletion, G->A
    aln = _Aln(qs=100, qe=124, ts=1000, te=1022, blen=22, de=0.01,
               cs=":10*tc:5+ag:3-c*ga")
    sites = _diff_sites(aln)
    assert sites == [
        DiffSite(110, 1010, "C", "T", False),
        DiffSite(121, 1020, "A", "G", False),
    ]


def test_diff_sites_minus_strand_long_form():
    # Query on the minus strand: query positions run down from qe, query
    # bases are complemented back to the query's forward strand.
    aln = _Aln(qs=0, qe=20, ts=500, te=520, blen=20, de=0.0, reverse=True,
               cs="=ACGTA*ag=ACGTACGTACGTAC")
    (s,) = _diff_sites(aln)
    assert (s.query_pos, s.target_pos) == (14, 505)
    assert (s.target_base, s.query_base) == ("A", "C")  # g complemented
    assert s.reverse


def test_parse_paf_keeps_sites(tmp_path):
    paf = tmp_path / "x.paf"
    paf.write_text(
        "q1\t1000\t0\t1000\t+\tchr1\t50000\t2000\t3000\t999\t1000\t60\t"
        "tp:A:P\tde:f:0.001\tcs:Z::500*ag:499\n"
    )
    hit = parse_redundancy_paf(paf)["q1"]["chr1"]
    assert hit.coverage == 1.0
    assert hit.sites == (DiffSite(500, 2500, "G", "A", False),)


def test_parse_paf_keeps_the_tested_sites_and_keys_all(tmp_path):
    import hashlib
    from dnadis.detection.redundancy import SITE_MAX_PER_PAIR, _pair_key
    n = 3 * SITE_MAX_PER_PAIR
    cs = ":4*ag" * n + ":10"
    qlen = 5 * n + 10
    paf = tmp_path / "x.paf"
    paf.write_text(
        f"q1\t{qlen}\t0\t{qlen}\t+\tchr1\t100000\t0\t{qlen}\t{qlen - n}\t{qlen}\t60\t"
        f"tp:A:P\tde:f:0.2\tcs:Z:{cs}\n"
    )
    hit = parse_redundancy_paf(paf)["q1"]["chr1"]
    assert len(hit.sites) == SITE_MAX_PER_PAIR and hit.n_sites == n
    assert hit.sites[1].query_pos == 4 + 3 * 5  # every third site
    # The cache key covers every site, as it did before sites were thinned
    h = hashlib.sha1()
    for i in range(n):
        q = 4 + 5 * i
        h.update(f"{q},{q},GA0;".encode())
    assert _pair_key(hit) == f"chr1:0-{qlen}:{n}:{h.hexdigest()[:16]}"


class _FakeBam:
    """count_coverage() from per-(contig, pos) A/C/G/T counts."""

    def __init__(self, counts, contigs=("ctg", "chr1")):
        self.counts = counts
        self.contigs = contigs
        self.calls = []

    def count_coverage(self, contig, start, stop, quality_threshold=0):
        if contig not in self.contigs:
            raise KeyError(contig)
        self.calls.append((contig, start, stop))
        cols = [self.counts.get((contig, p), (0, 0, 0, 0)) for p in range(start, stop)]
        return tuple([col[i] for col in cols] for i in range(4))


def _hit(sites, target="chr1"):
    return RedundancyHit(target, 1.0, 0.998, 0, 10_000, 1, sites=tuple(sites))


def test_site_support_pools_reads_of_both_copies():
    # Assembly error in the copy: reads on both copies carry the region's base
    # (T), even the reads placed on the copy.
    err = [DiffSite(100 * i, 5000 + 100 * i, "C", "T", False) for i in range(5)]
    bam = _FakeBam({**{("ctg", s.query_pos): (0, 0, 0, 12) for s in err},
                    **{("chr1", s.target_pos): (0, 0, 0, 10) for s in err}})
    sup = site_support(bam, "ctg", _hit(err))
    assert (sup.n_error, sup.n_allelic, sup.verdict) == (5, 0, "error")

    # Allelic pair: each copy's reads carry its own base.
    bam = _FakeBam({**{("ctg", s.query_pos): (0, 11, 0, 0) for s in err},
                    **{("chr1", s.target_pos): (0, 0, 0, 10) for s in err}})
    sup = site_support(bam, "ctg", _hit(err))
    assert (sup.n_allelic, sup.verdict) == (5, "allelic")
    assert sup.as_text() == "5/0/0/0"


def test_site_support_minus_strand_bases():
    # Contig on the minus strand: its base C (forward) is G on the target strand.
    sites = [DiffSite(10 * i, 900 - 10 * i, "C", "A", True) for i in range(3)]
    # Reads on the contig carry C (own base) and reads on the region carry A.
    bam = _FakeBam({**{("ctg", s.query_pos): (0, 9, 0, 0) for s in sites},
                    **{("chr1", s.target_pos): (9, 0, 0, 0) for s in sites}})
    assert site_support(bam, "ctg", _hit(sites)).verdict == "allelic"
    # Reads on the contig carry T (= the region's A on the contig strand): error.
    bam = _FakeBam({**{("ctg", s.query_pos): (0, 0, 0, 9) for s in sites},
                    **{("chr1", s.target_pos): (9, 0, 0, 0) for s in sites}})
    assert site_support(bam, "ctg", _hit(sites)).verdict == "error"


def test_base_counts_one_call_per_stretch_of_sites():
    from dnadis.detection.redundancy import _base_counts
    bam = _FakeBam({("chr1", 10): (1, 2, 3, 4), ("chr1", 900): (0, 5, 0, 0),
                    ("chr1", 50_000): (7, 0, 0, 0)})
    got = _base_counts(bam, "chr1", [900, 10, 50_000, 10])
    assert got == {10: (1, 2, 3, 4), 900: (0, 5, 0, 0), 50_000: (7, 0, 0, 0)}
    assert bam.calls == [("chr1", 10, 901), ("chr1", 50_000, 50_001)]
    assert _base_counts(bam, "missing", [5]) == {5: None}


def test_site_support_needs_reads_and_sites():
    sites = [DiffSite(1, 1, "C", "T", False), DiffSite(2, 2, "C", "T", False)]
    bam = _FakeBam({("ctg", 1): (0, 0, 0, 2), ("chr1", 1): (0, 0, 0, 1)})
    sup = site_support(bam, "ctg", _hit(sites))
    assert sup.n_low_depth == 2 and sup.verdict is None
    assert SiteSupport(n_sites=5, n_allelic=2, n_error=2).verdict is None


@pytest.mark.parametrize("args,expected", [
    # not a copy
    ((0.5, 0.999, 0.5, 0.5), None),
    ((0.95, 0.85, 0.5, 0.5), None),
    # no read depth
    ((0.95, 0.9995, None, None, None, False), "false_duplication"),
    ((0.95, 0.98, None, None, None, False), "redundant"),
    # full depth: extra copy
    ((0.95, 0.98, 1.02, 1.0), "extra_copy"),
    # reads went to the other copy
    ((0.95, 0.98, 0.1, 0.9), "false_duplication"),
    # allelic pair by depth
    ((0.95, 0.985, 0.5, 0.55), "haplotypic_duplication"),
    ((0.95, 0.985, 0.5, 0.55, "error"), "false_duplication"),
    # third copy at haplotype dosage
    ((0.95, 0.985, 0.55, 1.0), "extra_copy"),
    # divergent copy (a paralog): below the identity floor
    ((0.95, 0.93, 0.45, 0.85), "extra_copy"),
    # near-identical at half depth: reads decide
    ((0.95, 0.9995, 0.5, 0.5), "false_duplication"),
    ((0.95, 0.9995, 0.5, 0.5, "allelic"), "haplotypic_duplication"),
    # no region depth
    ((0.95, 0.985, 0.5, None), "redundant"),
])
def test_classify_copy(args, expected):
    cov, ident, d, t, *rest = args
    verdict = rest[0] if rest else None
    has_depth = rest[1] if len(rest) > 1 else True
    assert classify_copy(cov, ident, d, t, verdict=verdict, has_depth=has_depth) == expected


def test_classify_copy_thresholds_are_options():
    assert classify_copy(0.95, 0.95, 0.5, 0.5) == "extra_copy"
    assert classify_copy(0.95, 0.95, 0.5, 0.5, min_identity=0.94) == "haplotypic_duplication"
    assert classify_copy(0.95, 0.985, 0.5, 0.85) == "extra_copy"
    assert classify_copy(0.95, 0.985, 0.5, 0.85, max_depth_sum=1.4) == "haplotypic_duplication"


def test_classify_copy_scales_by_a_collapsed_host():
    """A haplotig of a contig holding two collapsed copies (~2x) sits at
    ~1x, with its region at ~1x: halved, an allelic pair."""
    assert classify_copy(0.95, 0.985, 1.0, 1.0) == "extra_copy"
    assert classify_copy(0.95, 0.985, 1.0, 1.0,
                         host_depth_ratio=2.0) == "haplotypic_duplication"
    # A host below 1x does not raise the limits
    assert classify_copy(0.95, 0.985, 0.5, 0.55,
                         host_depth_ratio=0.8) == "haplotypic_duplication"


def _clf(name, cls, **kw):
    base = dict(original_name=name, classification=cls, redundancy_cov=None,
                redundancy_identity=None, depth_ratio=None, target_depth_ratio=None,
                copy_sites=None, copy_verdict=None, classification_confidence="low",
                new_name=None, redundancy_target=None, assigned_ref_id=None)
    base.update(kw)
    return SimpleNamespace(**base)


def test_apply_copy_classes():
    clfs = [
        _clf("hap", "chrom_debris", redundancy_cov=1.0, redundancy_identity=0.99,
             depth_ratio=0.5, target_depth_ratio=0.5),
        _clf("dup_noreads_window", "chrom_debris"),
        _clf("frag_hap", "chrom_fragment", redundancy_cov=0.9, redundancy_identity=0.99,
             depth_ratio=0.5, target_depth_ratio=0.55, assigned_ref_id="chrX",
             redundancy_target="chrX"),
        # Half-depth gametolog of the X contig, placed on chrY: kept
        _clf("frag_gametolog", "chrom_fragment", redundancy_cov=0.9, redundancy_identity=0.99,
             depth_ratio=0.5, target_depth_ratio=0.5, assigned_ref_id="chrY",
             redundancy_target="chrX"),
        _clf("frag_homeolog", "chrom_fragment", redundancy_cov=0.9, redundancy_identity=0.97,
             depth_ratio=1.0, target_depth_ratio=1.0),
        _clf("unique", "debris"),
        _clf("nothing", "unclassified"),
        _clf("chr", "chrom_assigned", redundancy_cov=1.0, redundancy_identity=1.0),
        _clf("ptgX", "chrom_assigned", new_name="chrX", assigned_ref_id="chrX", depth_ratio=0.5),
        _clf("err", "unclassified", redundancy_cov=1.0, redundancy_identity=0.998,
             depth_ratio=0.5, target_depth_ratio=0.56),
    ]
    support = {"err": SiteSupport(n_sites=17, n_error=16, n_ambiguous=1)}
    moves = apply_copy_classes(clfs, support=support, has_depth=True)
    by = {c.original_name: c.classification for c in clfs}
    assert by == {
        "hap": "haplotypic_duplication",
        "dup_noreads_window": "redundant",
        "frag_hap": "haplotypic_duplication",
        "frag_gametolog": "chrom_fragment",
        "frag_homeolog": "chrom_fragment",
        "unique": "unplaced",
        "nothing": "unplaced",
        "chr": "chrom_assigned",
        "ptgX": "chrom_assigned",
        "err": "false_duplication",
    }
    assert clfs[-1].copy_sites == "0/16/1/0" and clfs[-1].copy_verdict == "error"
    conf = {c.original_name: c.classification_confidence for c in clfs}
    assert (conf["err"], conf["hap"], conf["dup_noreads_window"]) == ("high", "medium", "low")
    assert moves[("chrom_fragment", "chrom_fragment")] == 2


def test_copy_classes_without_depth_are_low_confidence():
    dup = _clf("dup", "chrom_debris", redundancy_cov=1.0, redundancy_identity=0.9995)
    apply_copy_classes([dup], has_depth=False)
    assert (dup.classification, dup.classification_confidence) == ("false_duplication", "low")


def test_apply_copy_classes_follows_the_host_by_new_name():
    host = _clf("ptg1", "chrom_assigned", new_name="chr1A", depth_ratio=2.0)
    hap = _clf("ptg2", "chrom_debris", redundancy_cov=1.0, redundancy_identity=0.99,
               depth_ratio=1.0, target_depth_ratio=1.0, redundancy_target="chr1A")
    apply_copy_classes([host, hap], has_depth=True)
    assert hap.classification == "haplotypic_duplication"
    host.depth_ratio = 1.0
    hap.classification = "chrom_debris"
    apply_copy_classes([host, hap], has_depth=True)
    assert hap.classification == "extra_copy"


@pytest.mark.parametrize("cls,scale,role", [
    ("chrom_assigned", True, "chromosome"),
    ("chrom_assigned", False, "unlocalized"),
    ("chrom_fragment", False, "unlocalized"),
    ("organelle_complete", False, "organelle"),
    ("organelle_partial", False, "organelle"),
    ("organelle_fragment", False, "removed"),
    ("haplotypic_duplication", False, "removed"),
    ("false_duplication", False, "removed"),
    ("cobiont", False, "removed"),
    ("extra_copy", False, "unplaced"),
    ("redundant", False, "unplaced"),
    ("unplaced", False, "unplaced"),
    ("chrom_unassigned", True, "unplaced"),
    ("rDNA", False, "unplaced"),
    ("circular_element", False, "unplaced"),
])
def test_insdc_role(cls, scale, role):
    assert insdc_role(cls, scale) == role


def _write_bam(pysam, path, contig_len, reads):
    """Reads as (start, seq) or (start, seq, flag, mapq)."""
    header = {"HD": {"VN": "1.6", "SO": "coordinate"},
              "SQ": [{"SN": "chr1", "LN": contig_len}]}
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        for i, (start, seq, *rest) in enumerate(sorted(reads)):
            flag, mapq = rest if rest else (0, 60)
            a = pysam.AlignedSegment()
            a.query_name = f"r{i}"
            a.query_sequence = seq
            a.flag = flag
            a.reference_id = 0
            a.reference_start = start
            a.cigartuples = [(0, len(seq))]
            a.mapping_quality = mapq
            a.query_qualities = pysam.qualitystring_to_array("I" * len(seq))
            out.write(a)
    pysam.index(str(path))


def _sub(seq, pos):
    """*seq* with another base at *pos*."""
    return seq[:pos] + ("T" if seq[pos] != "T" else "A") + seq[pos + 1:]


def _two_allele_bam(pysam, tmp_path):
    """Reads with one two-allele site and the artifacts the rules leave out,
    over 3 kb of chr1 at single-copy depth 21."""
    import random
    rng = random.Random(3)
    ref = "".join(rng.choice("ACGT") for _ in range(2_000)) + "ATT" * 40 \
        + "".join(rng.choice("ACGT") for _ in range(880))
    rev = 0x10
    alt = _sub(ref, 500)
    reads = []
    for k in range(5):
        # a second allele at 500 on both strands
        reads += [(0, ref), (0, ref, rev, 60), (0, alt), (0, alt, rev, 60)]
    # a basecalling error at 1500 on reverse reads only
    reads = [(st, _sub(sq, 1500), *r) if r and r[0] & rev else (st, sq, *r)
             for st, sq, *r in reads]
    # a microsatellite miscalled on the reverse reads: each strand carries
    # one base at 2050
    reads = [(st, _sub(sq, 2050) if r and r[0] & rev else sq, *r) for st, sq, *r in reads]
    # a second base at 800 on reads placed with MAPQ 0, at 1000 on
    # supplementary pieces: neither counted
    reads += [(0, _sub(ref, 800), f, 0) for f in (0, rev) for _ in range(5)]
    reads += [(0, _sub(ref, 1000), f | 0x800, 60) for f in (0, rev) for _ in range(5)]
    # a sequencing error carried by one read only
    reads.append((0, _sub(ref, 1200)))
    bam = tmp_path / "r.bam"
    _write_bam(pysam, bam, len(ref), reads)
    bed = tmp_path / "depth.regions.bed.gz"
    with gzip.open(bed, "wt") as fh:
        fh.write("chr1\t0\t1000\t21\nchr1\t1000\t2000\t21\nchr1\t2000\t3000\t21\n")
    return bam, bed


def test_heterozygosity_counts_two_allele_sites(tmp_path):
    pysam = pytest.importorskip("pysam")
    from dnadis.analysis.heterozygosity import estimate_heterozygosity
    bam, bed = _two_allele_bam(pysam, tmp_path)
    est = estimate_heterozygosity(bam, bed, ["chr1"], baseline=21.0)
    # the adjacent windows are read as one stretch
    assert (est.het_sites, est.strand_biased, est.callable_bp, est.windows) == (1, 2, 3_000, 1)
    assert est.per_contig == {"chr1": (1, 3_000)}
    # windows away from single-copy depth are left out
    assert estimate_heterozygosity(bam, bed, ["chr1"], baseline=60.0) is None


def test_heterozygosity_in_processes_matches_one(tmp_path, monkeypatch):
    """Stretches counted in several processes add up to the same estimate."""
    pysam = pytest.importorskip("pysam")
    from dnadis.analysis import heterozygosity as H
    bam, bed = _two_allele_bam(pysam, tmp_path)
    cut = H.sample_blocks
    monkeypatch.setattr(H, "sample_blocks", lambda w, t: cut(w, t, block_bp=400))
    one = H.estimate_heterozygosity(bam, bed, ["chr1"], baseline=21.0)
    many = H.estimate_heterozygosity(bam, bed, ["chr1"], baseline=21.0, threads=3)
    assert one.windows == many.windows == 8
    assert (many.het_sites, many.strand_biased, many.callable_bp) == (1, 2, 3_000)
    assert many == one

    def broken(*a, **k):
        from concurrent.futures.process import BrokenProcessPool
        raise BrokenProcessPool("worker failed to start")
    monkeypatch.setattr(H, "_count_in_processes", broken)
    assert H.estimate_heterozygosity(bam, bed, ["chr1"], baseline=21.0, threads=3) == one


def test_heterozygosity_worker_error_gives_no_estimate(tmp_path, monkeypatch):
    """An alignment the worker processes cannot read gives no estimate, and
    the processes take contiguous runs of the stretches."""
    pysam = pytest.importorskip("pysam")
    from dnadis.analysis import heterozygosity as H
    bam, bed = _two_allele_bam(pysam, tmp_path)
    cut = H.sample_blocks
    monkeypatch.setattr(H, "sample_blocks", lambda w, t: cut(w, t, block_bp=400))
    assert H.estimate_heterozygosity(tmp_path / "missing.bam", bed, ["chr1"],
                                     baseline=21.0, threads=2) is None

    seen = []

    def record(bam_path, reference, blocks, min_depth):
        seen.append(list(blocks))
        return H._count_blocks(bam_path, reference, blocks, min_depth)

    class Pool:
        def __init__(self, max_workers, mp_context):
            pass

        def submit(self, fn, *a):
            from concurrent.futures import Future
            f = Future()
            f.set_result(record(*a))
            return f

        def shutdown(self, wait=True, cancel_futures=False):
            pass

    import concurrent.futures
    monkeypatch.setattr(concurrent.futures, "ProcessPoolExecutor", Pool)
    one = H.estimate_heterozygosity(bam, bed, ["chr1"], baseline=21.0)
    assert H.estimate_heterozygosity(bam, bed, ["chr1"], baseline=21.0, threads=2) == one
    # 8 stretches, 2 processes x CHUNKS_PER_WORKER runs, in genome order
    assert [len(c) for c in seen] == [1] * 8
    assert [c[0][1] for c in seen] == sorted(c[0][1] for c in seen)
    seen.clear()
    monkeypatch.setattr(H, "CHUNKS_PER_WORKER", 2)
    H.estimate_heterozygosity(bam, bed, ["chr1"], baseline=21.0, threads=3)
    assert [len(c) for c in seen] == [2, 2, 1, 1, 1, 1]
    assert [b for c in seen for b in c] == cut(H.single_copy_windows(bed, ["chr1"], 21.0),
                                               H.TARGET_BP, block_bp=400)


def test_heterozygosity_job_threads():
    from dnadis.cli import heterozygosity_job
    from dnadis.utils.distributed import ClusterConfig
    assert heterozygosity_job(False, None, 12) == (None, 12)
    spec, threads = heterozygosity_job(True, ClusterConfig(enabled=True), 12)
    assert spec.cores == threads == 8 and spec.job_name == "heterozygosity"
    spec, threads = heterozygosity_job(True, ClusterConfig(enabled=True, max_threads=4), 12)
    assert spec.cores == threads == 4


def test_strand_balance_and_fisher_exact():
    from dnadis.analysis.heterozygosity import fisher_exact, strand_balanced
    assert fisher_exact(3, 1, 1, 3) == pytest.approx(0.4857, abs=1e-4)
    assert fisher_exact(10, 0, 0, 10) == pytest.approx(1.08e-5, rel=0.01)
    assert fisher_exact(0, 0, 3, 4) == 1.0
    # minor base on reverse reads only
    assert not strand_balanced((18, 5), (0, 10))
    # on both strands, but nearly all reverse where the first base is not
    assert not strand_balanced((14, 3), (1, 13))
    # each strand's reads carry mostly one base: the first base on one strand only
    assert not strand_balanced((0, 13), (6, 4))
    # both bases on both strands but split by strand
    assert not strand_balanced((2, 20), (20, 2))
    assert strand_balanced((8, 13), (7, 5))
    assert strand_balanced((14, 14), (2, 9))


def test_old_heterozygosity_record_is_not_reused(tmp_path):
    import json
    from dnadis.analysis.heterozygosity import RULES_VERSION, cached_heterozygosity
    rec = tmp_path / "heterozygosity.json"
    rec.write_text(json.dumps({"key": "k", "het_sites": 293, "callable_bp": 8_524_853,
                               "windows": 264}))
    assert cached_heterozygosity(rec) is None
    rec.write_text(json.dumps({"key": "k", "rules": RULES_VERSION, "het_sites": 4,
                               "callable_bp": 8_000_000, "windows": 260, "strand_biased": 13}))
    est = cached_heterozygosity(rec)
    assert (est.het_sites, est.strand_biased) == (4, 13)


def test_heterozygosity_record_of_another_sample_size_is_noted(tmp_path, monkeypatch):
    import json
    from dnadis.analysis import heterozygosity as H
    notes = []
    monkeypatch.setattr(H.logger, "info", notes.append)
    rec = tmp_path / "heterozygosity.json"
    base = {"key": "k", "rules": H.RULES_VERSION, "het_sites": 4, "callable_bp": 8_000_000,
            "windows": 260}
    rec.write_text(json.dumps(base))
    assert H.cached_heterozygosity(rec).het_sites == 4
    assert len(notes) == 1 and "sample of 10 Mb (now 50 Mb)" in notes[0]
    rec.write_text(json.dumps({**base, "target_bp": H.TARGET_BP}))
    assert H.cached_heterozygosity(rec).het_sites == 4
    assert len(notes) == 1


def test_heterozygosity_record_from_older_rules_is_recomputed(tmp_path):
    pysam = pytest.importorskip("pysam")
    import json
    import random
    from dnadis.analysis import heterozygosity as H
    rng = random.Random(9)
    ref = "".join(rng.choice("ACGT") for _ in range(1_000))
    alt = _sub(ref, 400)
    reads = [(0, sq, f, 60) for sq in (ref, alt) for f in (0, 0x10) for _ in range(5)]
    bam = tmp_path / "r.bam"
    _write_bam(pysam, bam, len(ref), reads)
    bed = tmp_path / "depth.regions.bed.gz"
    with gzip.open(bed, "wt") as fh:
        fh.write("chr1\t0\t1000\t20\n")
    rec = tmp_path / "heterozygosity.json"
    old_key = H._cache_key(bam, ["chr1"], 20.0).split("|")
    rec.write_text(json.dumps({"key": "|".join(old_key[:5]), "het_sites": 99,
                               "callable_bp": 1_000, "windows": 1}))
    est = H.estimate_heterozygosity_cached(bam, bed, ["chr1"], 20.0, rec)
    assert (est.het_sites, est.callable_bp) == (1, 1_000)
    d = json.loads(rec.read_text())
    assert d["rules"] == H.RULES_VERSION and d["het_sites"] == 1
    assert d["target_bp"] == H.TARGET_BP
    assert H.cached_heterozygosity(rec).het_sites == 1


def test_sample_blocks_joins_adjacent_windows_and_spaces_them():
    from dnadis.analysis.heterozygosity import sample_blocks
    w = [("a", i * 1000, (i + 1) * 1000) for i in range(250)]
    w += [("a", 300_000, 301_000), ("b", 301_000, 302_000)]
    blocks = sample_blocks(w, target_bp=10_000_000, block_bp=100_000)
    assert blocks == [("a", 0, 100_000), ("a", 100_000, 200_000),
                      ("a", 200_000, 250_000), ("a", 300_000, 301_000),
                      ("b", 301_000, 302_000)]
    # every other stretch for about half the bases
    assert sample_blocks(w, target_bp=126_000, block_bp=100_000) == blocks[::2]


# --- Depth cache and the copy read test -------------------------------------

def _depth_cache_case(tmp_path, monkeypatch):
    """A valid depth cache over FASTQ reads; realignment raises _Realign."""
    from dnadis.analysis import read_depth as rd

    class _Realign(Exception):
        pass

    reads = tmp_path / "reads.fastq.gz"
    reads.write_bytes(b"")
    work = tmp_path / "read_depth"
    work.mkdir()
    monkeypatch.setattr(rd, "check_depth_cache", lambda *a, **k: True)
    monkeypatch.setattr(rd, "parse_mosdepth_regions", lambda *a, **k: {"cached": True})
    monkeypatch.setattr(rd, "depth_alignment", lambda r, w: None)

    def _realign(p):
        raise _Realign()
    monkeypatch.setattr(rd, "detect_read_format", _realign)

    def run():
        return rd.calculate_depth_metrics(
            reads=reads, assembly=tmp_path / "asm.fa", contig_lengths={},
            work_dir=work, threads=1, target_coverage=None, keep_bam=True,
        )
    return rd, reads, work, run, _Realign


def test_depth_cache_without_alignment_or_read_tests_realigns(tmp_path, monkeypatch):
    # A depth cache from before the read test: the alignment was removed.
    rd, reads, work, run, _Realign = _depth_cache_case(tmp_path, monkeypatch)
    with pytest.raises(_Realign):
        run()


def test_depth_cache_reused_with_alignment(tmp_path, monkeypatch):
    rd, reads, work, run, _ = _depth_cache_case(tmp_path, monkeypatch)
    monkeypatch.setattr(rd, "depth_alignment", lambda r, w: work / "aligned_reads.sorted.bam")
    assert run() == {"cached": True}


def test_depth_cache_reused_after_read_tests(tmp_path, monkeypatch):
    rd, reads, work, run, _ = _depth_cache_case(tmp_path, monkeypatch)
    rd.mark_read_tests_done(work)
    assert run() == {"cached": True}


def test_recomputed_depth_clears_read_tests_record(tmp_path, monkeypatch):
    rd, reads, work, run, _Realign = _depth_cache_case(tmp_path, monkeypatch)
    rd.mark_read_tests_done(work)
    monkeypatch.setattr(rd, "check_depth_cache", lambda *a, **k: False)
    with pytest.raises(_Realign):
        run()
    assert not (work / rd.READ_TESTS_MARKER).exists()


def test_read_tests_available(tmp_path):
    from dnadis.analysis import read_depth as rd
    reads = tmp_path / "reads.fastq"
    reads.write_text("@r\nACGT\n+\nIIII\n")
    work = tmp_path / "read_depth"
    work.mkdir()
    assert not rd.read_tests_available(reads, work)
    bam = work / "aligned_reads.sorted.bam"
    bam.write_bytes(b"x")
    assert not rd.read_tests_available(reads, work)  # not indexed
    (work / "aligned_reads.sorted.bam.bai").write_bytes(b"x")
    assert rd.read_tests_available(reads, work)
    rd.remove_depth_alignment(work)
    assert not rd.read_tests_available(reads, work)
    rd.mark_read_tests_done(work)
    assert rd.read_tests_available(reads, work)


def test_renaming_moves_redundancy_target_to_the_new_name():
    from dnadis.classification.classifier import assign_contig_names
    from dnadis.models import ContigClassification

    def clf(name, cls, ident):
        c = ContigClassification(
            original_name=name, new_name="", classification=cls, reversed=False,
            cobiont_taxid=None, cobiont_sci=None, assigned_ref_id="chr1",
            ref_gene_proportion=None, contig_len=lengths[name])
        c.seq_identity_vs_ref = ident
        return c
    lengths = {"big": 10_000_000, "f_hi": 100_000, "f_lo": 3_000_000, "other": 50_000}
    big = clf("big", "chrom_assigned", 0.99)
    big.is_chromosome_scale = True
    f_hi = clf("f_hi", "chrom_fragment", 0.995)
    f_lo = clf("f_lo", "chrom_assigned", 0.98)  # demoted piece of a split copy
    other = clf("other", "unplaced", None)
    assign_contig_names([big, f_hi, f_lo, other], lengths, None)
    other.redundancy_target = f_lo.new_name
    old = f_lo.new_name
    f_hi.classification = "haplotypic_duplication"
    assign_contig_names([big, f_hi, f_lo, other], lengths, None, overwrite=True)
    assert f_lo.new_name != old
    assert other.redundancy_target == f_lo.new_name


def test_unreadable_alignment_gives_no_read_evidence(tmp_path):
    pytest.importorskip("pysam")
    from dnadis.analysis.heterozygosity import estimate_heterozygosity
    from dnadis.detection.redundancy import pair_site_support
    bam = tmp_path / "broken.bam"
    bam.write_bytes(b"not an alignment")
    bed = tmp_path / "depth.regions.bed.gz"
    with gzip.open(bed, "wt") as fh:
        fh.write("chr1\t0\t1000\t20\n")
    assert estimate_heterozygosity(bam, bed, ["chr1"], baseline=20.0) is None
    hit = _hit([DiffSite(1, 1, "C", "T", False)])
    assert pair_site_support({"ctg": hit}, bam, tmp_path / "copy_sites.json") == {}
    assert not (tmp_path / "copy_sites.json").exists()


def test_heterozygosity_record_without_per_contig_counts_is_recomputed(tmp_path):
    """A record of the same alignment from before per-contig counts were kept
    is recomputed while the alignment exists; once it is gone, the record's
    assembly estimate is still served, without per-contig counts."""
    pysam = pytest.importorskip("pysam")
    import json
    import random
    from dnadis.analysis import heterozygosity as H
    rng = random.Random(11)
    ref = "".join(rng.choice("ACGT") for _ in range(1_000))
    alt = _sub(ref, 300)
    reads = [(0, sq, f, 60) for sq in (ref, alt) for f in (0, 0x10) for _ in range(5)]
    bam = tmp_path / "r.bam"
    _write_bam(pysam, bam, len(ref), reads)
    bed = tmp_path / "depth.regions.bed.gz"
    with gzip.open(bed, "wt") as fh:
        fh.write("chr1\t0\t1000\t20\n")
    rec = tmp_path / "heterozygosity.json"
    old = {"key": H._cache_key(bam, ["chr1"], 20.0), "rules": H.RULES_VERSION,
           "het_sites": 7, "callable_bp": 1_000, "windows": 1}
    rec.write_text(json.dumps(old))
    assert H.cached_heterozygosity(rec).per_contig == {}
    est = H.estimate_heterozygosity_cached(bam, bed, ["chr1"], 20.0, rec)
    assert est.het_sites == 1 and est.per_contig == {"chr1": (1, 1_000)}
    assert H.cached_heterozygosity(rec).per_contig == {"chr1": (1, 1_000)}
