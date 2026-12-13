# Human-assembly benchmark

Successive human genome assemblies are the best-documented case of known
structural differences between assemblies: each release paper lists what
changed. This benchmark runs dnadis on four of them, and on a synthetic
human × chimpanzee hybrid, against T2T-CHM13v2.0 and scores the outputs
against those published differences and the hybrid's known composition
(`expected_differences.tsv`). Only scripts and the inventory are in the
repository; the data (about 6.4 GB) are downloaded and checksummed by
`fetch_data.sh`, which then builds the hybrid (6 GB, plain FASTA;
rebuilt when `make_hybrid.py` or an input changes, per `hsa_ptr_hybrid.fa.inputs`).

| Name | Role | Assembly | What it tests |
|---|---|---|---|
| `chm13v2.0` | reference | T2T-CHM13v2.0 analysis set (CHM13 + HG002 chrY) | |
| `chm13v1.0` | query | T2T-CHM13 v1.0 | negative control: same genome; the five rDNA arrays are N gaps (filled with model sequence in v1.1), no chrY |
| `chm13v2.0_noY` | query | T2T-CHM13v2.0 without chrY (= v1.1) | strict negative control: the reference minus chrY |
| `hg002v1.1` | query | HG002 Q100 v1.1, both haplotypes in one query | two copies per autosome, one X and one Y, rDNA gaps on nine acrocentric homologs, inversions HG002 carries |
| `grch38` | query | GRCh38 no-alt analysis set | gapped chromosomes without telomeres, unplaced scaffolds, chrEBV, misorientations and false duplications |
| `mPanTro3_hap1` | component | chimpanzee T2T mPanTro3 v2.0, haplotype 1 | (part of the hybrid) |
| `hsa_ptr_hybrid` | derived | HG002 maternal haplotype + chrM (`hsa_<name>`) and chimpanzee haplotype 1 (`ptr_<name>`), built by `make_hybrid.py` | query subgenome sets: every chromosome has a human and a chimpanzee copy; a fission (chimpanzee chr12 and chr13 tile human chr2) |

### The hybrid

dnadis sorts the copies of each reference chromosome into query subgenome
sets (`query_subgenome`, `_s1`/`_s2`) by clustering the contigs' identity to
the reference. HG002 cannot test that: its haplotypes are labelled maternal
and paternal, but both are about equally close to CHM13 (gap-compressed
identity 0.997), so its correct result is no split
(`hg002_no_subgenome_split`). GRCh38 and CHM13 have one copy per
chromosome. In the hybrid each chromosome has one human copy (about 0.997)
and one chimpanzee copy (about 0.985–0.99), so the human copies should form
`s1` and the chimpanzee copies `s2`; the `hsa_`/`ptr_` prefixes give the
truth. The chimpanzee haplotypes were phased with Hi-C, so their parental
origin is not known; the hybrid needs only the species. Chimpanzee chr12
(hsa2a) and chr13 (hsa2b) are complete chromosomes that together tile human
chr2, which dnadis should call a `fission` and count as one copy. The large
inversions between the chimpanzee and human karyotypes are not inventoried,
so their calls are listed in `unmatched_calls.tsv`. Chimpanzee assembly:
Yoo et al. 2025, Complete sequencing of ape genomes, Nature 641:401–418,
doi:10.1038/s41586-025-08816-3 (GenomeArk, marbl/Primates).

## Running

```bash
benchmarks/human/fetch_data.sh DATA_DIR
```

Downloads resume, and files verified against the current `sources.tsv`
size and md5 are skipped on reruns. Writes
`DATA_DIR/reference.fa.gz` and `DATA_DIR/assemblies.tsv` (the `--fofn`).

```bash
sbatch -c 4 --mem 128G -t 2-0 --wrap "benchmarks/human/run_dnadis.sh DATA_DIR OUT_DIR --cluster --partition cpuq --max-threads-dist 32 --max-mem-dist 128"
```

`run_dnadis.sh` runs `dnadis assess` in nucleotide mode with the vertebrate telomere motif
(`TTAGGG`) and the bundled human 45S rDNA unit (`--rdna-ref human`), and
skips compleasm, rDNA consensus and the HTML report. Extra arguments go to
`dnadis assess`. Each query is a whole-genome alignment of 3–6 Gb,
so do not run it on a login node.

```bash
python benchmarks/human/evaluate.py OUT_DIR
DNADIS_HUMAN_RESULTS=OUT_DIR pytest -m integration tests/test_human_benchmark.py
```

`evaluate.py` writes `OUT_DIR/benchmark_report.tsv` (one row per
inventory row: pass / fail / not_scored, with what dnadis reported) and
`OUT_DIR/unmatched_calls.tsv` (medium/high rearrangement calls that match no
expected inversion, i.e. candidate false positives, including calls inside
documented but unscored regions). It prints recall per query and
expectation kind (`inversion 15/23`) and exits non-zero when a `hard` row
fails; the integration test asserts the same and warns when a query finds
fewer than 70% of its `scored` inversions.

## The inventory

`expected_differences.tsv` is generated, and committed so the benchmark can
be scored without rebuilding it:

```bash
python benchmarks/human/build_inventory.py DATA_DIR
```

It joins the hand-written rows of `curated.tsv` (chromosome-level
expectations, negative controls, organelles, unplaced sequences) with rows
derived from the truth files that `fetch_data.sh` downloads:

| Source | Rows |
|---|---|
| CHM13 v1.0→v1.1 rDNA patch BED | the five v1.0 rDNA arrays (`none`) |
| CHM13v2.0 PAR BED | HG002 pseudoautosomal regions (`no_call`, `info`) |
| GIAB GRCh38 GRC exclusions BED (Aganezov et al. 2022) | GRCh38 false duplications: within-chromosome copies (`none`), unlocalized scaffolds made of them (`class:redundant`: copies, with no reads to call them false duplications) |
| Porubsky et al. 2023, Additional file 2, Table S4 | all 70 regions where GRCh38 and CHM13 differ in orientation (26 GRCh38 misorientations, 33 GRCh38 and 11 CHM13 minor alleles) |
| Porubsky et al. 2023, Additional file 2, Table S1 | inversions HG002 (NA24385) carries relative to CHM13, phased genotype and Arbigent verdict `pass` |

Inversions of at least 50 kb (the dnadis inversion gate) are `scored`,
shorter ones `info`. Porubsky et al. give 1-based inclusive coordinates on
T2T-CHM13v1.1, which equals v2.0 on chr1–22 and X; the inventory is 0-based
half-open.

Columns:

| Column | Meaning |
|---|---|
| `id` | unique row name |
| `query` | assembly name in `sources.tsv` |
| `chrom` | reference chromosome (`coord_system=ref`), query sequence name (`coord_system=query`, globs allowed for `class` checks), `autosomes`, a comma-separated list, or `*` (whole query) |
| `start`, `end` | 0-based half-open interval in the named coordinate system; empty for whole sequences |
| `type` | what the difference is (`inversion`, `rdna_model`, `par`, `false_duplication`, `satellite`, `chromosome`, `absent_chromosome`, `organelle`, `unplaced`, `negative_control`, `subgenome`, `fission`, ...) |
| `size_bp` | size of the difference |
| `expected` | the dnadis output that should show it (see `benchmarks/scoring.py`, shared with the Arabidopsis benchmark: `inversion`, `no_call`, `state:`, `copies:`, `class:`, `not_class:`, `call:` (a call type on the chromosome, optionally on contigs with a name prefix: `call:fission@ptr_`), `subgenome:` (`hsa_=s1,ptr_=s2`: `query_subgenome` by name prefix; `none`: not split), `telomere:` (`both`/`start`/`end`/`neither`: telomere ends in reference orientation), `none`) |
| `check` | `hard` (must pass), `scored` (counts towards recall), `info` (reported only) |
| `verified` | `yes` when the coordinates and the direction of the difference come from the cited source; unverified rows are always `info` |
| `source` | citation (DOI, table) |
| `notes` | free text |

Coordinates are kept in an assembly the source published them in, so no
liftover is needed. `coord_system=ref` rows (all inversions; Porubsky et al.
give both GRCh38 and CHM13 coordinates) are compared with
`ref_start`/`ref_end` of calls on that reference chromosome;
`coord_system=query` rows with the query sequence of that name
(`original_name`).

A `medium` or `high` call matches an `inversion` row when the two intervals
overlap by at least half of each (reciprocal overlap; `low` calls count
neither as found nor as unmatched), so neither a small call inside a large
expected inversion nor a chromosome-wide call over a small one counts.
Translocation and fusion calls carry reference coordinates on their partner
chromosome, and are compared on it.

## Baseline

dnadis with the reference-span gate measured on chain ranges and alignment
blocks (#108, 2026-12-09), `run_dnadis.sh --cluster`, all five queries in
one run (1 h 56 min from scratch on 1e14c9e; the reruns reused its
alignments):

| Query | hard | scored | unmatched calls |
|---|---|---|---|
| `chm13v1.0` | 7/7 | | 0 |
| `chm13v2.0_noY` | 6/6 | | 0 |
| `grch38` | 7/7 | class 2/2, copies 1/1, inversion 15/23 | 65 |
| `hg002v1.1` | 8/8 | inversion 18/24 | 176 |
| `hsa_ptr_hybrid` | 8/8 | | 389 |

Before rearrangement runs needed a reference span of at least half their
contig span (1e14c9e), the unmatched calls were 75, 202 and 456, with the
same hard and scored results: the gate (#106) removed 170 calls, mostly
medium reciprocal translocations and low translocations, none of them an
expected inversion. Measuring it on alignment blocks as well (#108)
removed 7 more, all unmatched: inversions of 0.2-3.8 Mb in segmental
duplications and around the GRCh38 chr15 and chrX centromeres, whose chains
join hits far apart on the reference, and one reciprocal translocation.

## Known blind spots

- **Sequence present twice in the reference.** Nucleotide mode seeds only
  with minimizers that occur once in the reference (`-f1`), so the
  pseudoautosomal regions (on both chrX and chrY of CHM13v2.0), rDNA arrays
  and satellite arrays get few or no alignments. Differences inside them are
  `none`.
- **Rearrangements within one chromosome other than inversions.** dnadis
  calls inversions and exchanges between chromosomes; a segment moved or
  duplicated within its own chromosome (the GRCh38 chr21 false duplications)
  is not called.
- **Inversions under 50 kb** are below the inversion gate.
- **rDNA arrays inside chromosomes.** The rDNA arrays of CHM13 and HG002 lie
  in assembled acrocentric chromosomes, which stay `chrom_assigned`; the
  GRCh38 unplaced scaffolds that carry rDNA units (`chrUn_GL000220v1`,
  `chr22_KI270733v1_random`) are mostly other sequence and are copy
  classes (`redundant` without reads). No row tests the `rDNA` class.
