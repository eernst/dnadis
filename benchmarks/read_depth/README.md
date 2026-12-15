# Read-depth phase: speed benchmark (maize L53)

What the read-depth phase (phase 2; phase 13 when benchmarked) costs, piece by piece, and which changes speed it up
without changing what dnadis reports beyond sampling noise.

## Outcome

| | Before | After (defaults) |
|---|---|---|
| Mapper | `-x lr:hqae` | `-x lr:hqae --rmq=no -U50,200` (`--no-depth-fast-chaining` restores lr:hqae) |
| Read depth, all reads, 32 threads | 3 h 18 min | ~1 h 32 min (mapping 74 min, sort tail 13 min, index + mosdepth 4 min) |
| Mapping CPU, all reads | 344,207 s | 125,327 s (2.75× less) |
| Depth vs before | — | largest per-contig `depth_ratio` Δ 0.20, median 0.4%; no `depth_ratio` or `target_depth_ratio` moves across 0.75 |
| Subsampling (`--depth-target-coverage`) | rasusa: 45 min pass + temporary FASTQ | streamed Bernoulli sampler (default) or head; no temporary file, no added wall time; rasusa dropped from the dependencies |

Base-level alignment and the BAM stay: chaining-only depth (PAF) was faster
still but wrong by tens of percent on repeat-rich scaffolds, and the BAM is the
read evidence for the misjoin check.

## Setup

- Assembly: `l53-cshl-1.0.polished.fa.gz` (maize L53, 2.43 Gb, 99 contigs:
  10 chromosomes, 89 unplaced scaffolds).
- Reads: ONT R10.4.1 SUP v5.2.0, ULK libraries from 4 runs, reads ≥ 5 kb,
  merged into one BGZF FASTQ in run order: 116.4 Gb, 3.93 M reads (46× by
  mapped bases), 82 GB compressed.
- One SLURM `cpuq` node per case, 32 threads, mm2plus 1.3 (minimap2 2.31 for
  one case), `samtools sort -@8 -m 2G`, mosdepth `--by 1000 -t 4`.
- Today's path (all reads, `-x lr:hqae -a | samtools sort`, mosdepth): the phase
  took 3 h 18 min; the mapper alone took 11,052 s wall and 344,207 CPU-s,
  peak RSS 16 GB.
- Reference for agreement: that run's `depth.regions.bed.gz` and
  `contig_summary.tsv`. The polished assembly was regenerated between that run
  and the benchmarks (polish guard reverts; 33 contigs changed length by 1 bp
  to 2.2 kb, 9.9 kb in all). Windows are paired by contig and index, so the
  per-window statistics against the reference are blurred by those shifts
  (window correlations against it are not reported); per-contig medians are
  not. Comparisons between benchmark cases (same assembly) are exact and are
  the main evidence.

Scripts: `run_case.sh` (one case; the name selects sampling, coverage and
mapper settings), `io_costs.sh` (decompression and sampling alone),
`compare.py` (depth agreement), `bam_clips.py` + `clip_agree.py`
(misjoin clip evidence), `paf_depth.py` (window depth from PAF, for the
rejected chaining-only cases).

Mapper settings compared:

| Name | Arguments |
|------|-----------|
| lr:hqae | `-x lr:hqae` (before) |
| hqae-fast | `-x lr:hqae --rmq=no -U50,200` (plain DP chaining, occurrence cap 200 instead of 500; now the default) |
| hifi-k25 | `-x map-hifi -k25 -w51 -U50,200` (lr:hqae's seeds, map-hifi chaining) |
| hifi-k25 U100 | as hifi-k25 with `-U50,100` |

"sam" cases align (`-a`), sort, index and run mosdepth; "paf" cases map
without base-level alignment (`--secondary=no`) and accumulate primary
intervals into windows (`paf_depth.py`).

## Time per piece (15×, the same 36.5 Gb head sample)

| Piece | Wall (s) | CPU (s) | Notes |
|-------|---------:|--------:|-------|
| Decompress whole file, `bgzip -@4 -dc` | 139 | 735 | 233 GB out; `-@8`: 71 s |
| Decompress whole file, `gzip -dc` | 1,830 | 1,823 | what a single-threaded reader costs |
| Head 15× (decompress + sampler) | 55 | 293 | stops after 31% of the file |
| Bernoulli 15× (decompress + sampler) | 163 | 861 | reads the whole file |
| rasusa 15× (old path, before mapping) | 2,699 | — | writes a temporary FASTQ; removed |
| Map, lr:hqae, `-a` | 2,749–3,051 | 83,584–93,951 | two runs, same reads: ±6% node noise |
| Map, hqae-fast, `-a` | 1,253 | 33,943 | 2.5× less CPU than lr:hqae |
| Map, hifi-k25, `-a` | 869 | 23,647 | |
| Map, lr:hqae, PAF | 2,659 | 82,557 | so `-a` costs 1–14% of lr:hqae mapping |
| Map, lr:hqae, PAF, minimap2 2.31 | 2,995 | 92,892 | mm2plus is ~10% faster |
| Map, hifi-k25, PAF | 535 | 15,639 | |
| Map, hifi-k25 U100, PAF | 199 | 5,519 | |
| samtools sort | ~210 after mapping ends | ~2,000 | runs alongside the mapper; ~780 s tail with all reads |
| samtools index | 10–13 | ~150 | 89 s with all reads |
| mosdepth | 73–95 | ~200 | 169 s with all reads |
| PAF window depth | 0 after mapping ends | <300 | Python, alongside the mapper |

Mapping is nearly everything. With lr:hqae, base-level alignment is a small
part of mapping in maize: the time goes to chaining through high-copy
minimizers (RMQ chaining with an occurrence cap of 500). Plain chaining with a
cap of 200 removes most of it, with or without `-a`. Decompression, sampling,
sort, index and mosdepth together are under 10% of the wall time at 15–25×
and ~15% with all reads (the sort's final merge). The streaming sampler costs
nothing measurable over decompression; rasusa took 45 min before mapping
could start.

Mapping CPU across coverages:

| Reads | lr:hqae | hqae-fast | hifi-k25 |
|-------|--------:|----------:|---------:|
| 15× | 83,584–93,951 | 33,943 | 23,647 |
| 25× | 146,252 | 73,223 | 37,325 |
| all (46×) | 344,207 | 125,327 | 72,162 |

hqae-fast saves 2.0–2.75×.

## Agreement with lr:hqae alignment on the same reads

`depth_ratio` is per-contig median depth ÷ the median over the 10 chromosomes;
`target_depth_ratio` (53 redundancy regions) is the median window depth over
the region ÷ the same baseline; crossings count values on different sides of
0.75. 15× head sample unless noted.

| Case | Mapping CPU (s) | Chromosomes, median Δ | Scaffolds ≥ 100 kb, Δ (10th / 50th / 90th pct) | Max abs Δ depth_ratio | target_depth_ratio max Δ, crossings |
|------|----:|----:|----:|----:|----:|
| sam lr:hqae (rerun) | 93,951 | 0 | 0 / 0 / 0 | 0 | 0, 0 |
| sam hqae-fast | 33,943 | 0 | 0 / 0 / +1.2% | 0.10 | 0.03, 0 |
| sam hqae-fast, 25× | 73,223 | 0 | — | 0.017 | 0.01, 0 |
| sam hqae-fast, all reads, vs the reference run | 125,327 | 0 | −3.2% / 0 / +1.7% | 0.20 | 0.04, 0 |
| sam hifi-k25 | 23,647 | 0 | −22% / +7.5% / +30% | 1.22 | 0.46, 1 |
| paf lr:hqae | 82,557 | +0.1% | −21% / −1.5% / +46% | 1.38 | 0.56, 1 |
| paf hifi-k25 | 15,639 | +0.1% | −21% / +1.6% / +59% | 1.95 | 0.28, 1 |
| paf hifi-k25 U100 | 5,519 | +0.1% | −21% / +1.3% / +57% | 1.96 | 0.26, 1 |

hqae-fast reproduces lr:hqae depth; the all-reads comparison also carries the
assembly revision between the two runs. Chaining-only PAF depth matches on the
chromosomes but not on repeat-rich unplaced scaffolds, whichever chaining it
uses: primary chain intervals are not the aligned bases mosdepth counts. Its
best case (hifi-k25, 2.2× less CPU than hqae-fast at 15×) does not make up for
that, and it leaves no BAM, so the PAF method was removed.

## Misjoin evidence in the kept BAM

The fusion misjoin check reads clipped ends (primary + supplementary,
MAPQ ≥ 20, clip ≥ 1 kb, 25 bp bins). A site is a bin with ≥ N such ends;
recall is the share of lr:hqae sites with a site within 500 bp in the other
BAM, precision the reverse (15× head sample).

| BAM | Supplementary alignments | N ≥ 2 recall / precision | N ≥ 3 | N ≥ 5 |
|-----|----:|----:|----:|----:|
| lr:hqae | 115,180 | — | — | — |
| hqae-fast | 85,707 | 0.98 / 0.98 | 0.93 / 0.93 | 0.97 / 0.96 |
| hifi-k25 | 74,774 | 0.80 / 0.91 | 0.80 / 0.82 | 0.81 / 0.86 |

hqae-fast keeps nearly all clip pile-ups, with ~25% fewer supplementary
alignments (the lower occurrence cap drops some repeat-anchored pieces);
hifi-k25 loses a fifth of the sites. `--no-depth-fast-chaining` gives the
lr:hqae BAM when that matters (e.g. for heterozygosity or rearrangement work
on the kept BAM).

## Sampling

Head and Bernoulli samples against all reads (the reference run), by contig:

| Case | Chromosomes, median Δ depth_ratio | Scaffolds, median / mean Δ | target_depth_ratio crossings (of 53) |
|------|----:|----:|----:|
| head 15× (sam lr:hqae) | +0.2% | −30% / −49% | 7 |
| head 15× (paf lr:hqae) | +0.2% | −31% / −45% | 8 |
| Bernoulli 15× (paf lr:hqae) | +0.2% | −4.5% / +4.4% | 10 |
| head 25× (sam hqae-fast) | +0.2% | −26% / −49% | 8 |
| head 25× (paf lr:hqae) | +0.2% | −29% / −46% | 8 |
| Bernoulli 25× (paf lr:hqae) | −0.1% | −1.9% / +1.6% | 5 |
| all reads (sam hqae-fast) | 0 | 0 / — | 0 |

- **Head sampling is biased here.** The merged file is in run order, so the
  first 31% of it is the earliest runs, and unplaced-scaffold depth differs
  between runs (different plants or library batches). Head samples put the
  scaffolds ~30% low at both 15× and 25×; Bernoulli samples do not. The
  chromosome baseline is unaffected either way. Head is therefore not the
  default: it is only safe for a single run's basecaller output.
- **Bernoulli replaces rasusa.** It keeps each read with probability
  target ÷ estimated total bases (bases per compressed byte from the first
  5,000 reads × file size: 120.4 Gb estimated vs 116.4 Gb actual, +3.4%, in
  5 s), seeded so reruns pick the same reads. The overestimate gave 35.3 Gb
  for a 36.5 Gb target (14.5×). It reads the whole file, alongside the mapper:
  Bernoulli and head runs with the same mapper had the same wall time (2,699
  vs 2,663 s). rasusa, its 45 min pass and its temporary FASTQ are gone.
- **Sampling itself costs accuracy.** At 15–25× a handful of the 53
  `target_depth_ratio` values (5–10, those near 0.75) land on the other side
  of 0.75 compared with all reads; with all reads, none do. Per-contig
  `depth_ratio` crossed in at most 1–2 contigs. With fast chaining, all reads
  take ~1.5 h on this genome, so subsampling is worth it only when time
  matters more than those calls.
