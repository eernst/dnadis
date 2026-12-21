# Arabidopsis benchmark

*Arabidopsis thaliana* Col-0 has one reference, TAIR10, and several
long-read assemblies of the same accession whose papers document how they
differ from it: centromeres and the 45S rDNA arrays of the nucleolus
organizer regions (NORs) that TAIR10 lacks, telomere arrays TAIR10 cut
short, a mitochondrial insertion on Chr2 TAIR10 collapsed. This benchmark
runs dnadis on five of them and on Landsberg *erecta* (a different
accession with documented inversions) against TAIR10, and scores the
outputs against those differences (`expected_differences.tsv`). The data
(about 220 MB) are downloaded and checksummed by `fetch_data.sh`.

| Name | Role | Assembly | What it tests |
|---|---|---|---|
| `tair10_ref` | reference | TAIR10 from TAIR (`TAIR10_chr_all.fas.gz`): Chr1–Chr5, ChrC, ChrM | |
| `tair10` | query | the reference file itself | negative control: no calls; gapped chromosomes without telomeres at both ends are `single` |
| `colcen_v1.2` | query | Col-CEN v1.2 (Naish et al. 2021) | gap-free centromeres; Chr1/3/5 `T2T`, Chr2/4 `single` (NORs not assembled); the C24 mitogenome against the Col-0 one |
| `colxjtu` | query | Col-XJTU, GWH GWHBDNP00000000.1 (Wang et al. 2022) | one gap each in CEN1 and CEN2: Chr1 `gapped`, Chr2 `single`; no organelles |
| `colpek` | query | Col-PEK, GWH GWHBFWQ00000000.1 (Hou et al. 2022) | five gaps inside NOR2: Chr2 `gapped`; Chr4 `single` |
| `colcc_v2` | query | Col-CC v2 (GCA_028009825.2) with ChrC and the Col-0 ChrM, as served by TAIR | both NORs assembled (9 Mb of rDNA inside chromosomes); NOR ends with 35 bp of telomere repeat |
| `ler_v2.0` | query | Ler-0 v2.0 (Jiao & Schneeberger 2020) | a different accession: five inversions ≥ 50 kb, among them the 1.17 Mb hk4S knob inversion on Chr4 |

### Choice of assemblies

- **Col-CC and TAIR12.** Col-CC is a consensus of 13 independent Col-0
  assemblies (Schneeberger lab, GenBank GCA_028009825); v2 (October 2023)
  added the NOR2 and NOR4 arrays of Fultz et al. 2023 (5.3 and 3.8 Mb). The
  TAIR12 annotation (2026) is built on Col-CC v2, and the TAIR12 assembly
  in ENA/GenBank (GCA_978657495.1, PRJEB100887) is Col-CC v2 under new
  accessions (same chromosome lengths; TAIR: "the Col-CC v2 assembly that
  TAIR12 is annotated on, not a TAIR12 product"), so it is not a query of
  its own. Col-CC v1 (no NORs) would test nothing v2 and Col-CEN do not.
- **Older TAIR assemblies are not included.** The TAIR9 change list
  (`tair9.Ns.indels.subs.assembly_updates.txt`) holds 227 substitutions,
  205 insertions and 136 deletions of 1–3 bp, and 14 N runs shortened to
  a standard length (40 kb in all; the largest 14,108 bp on Chr5). TAIR8
  replaced 14 contamination regions with as many N, without changing
  lengths; TAIR10 did not change the sequence ("No changes were made to
  the Arabidopsis genome assembly for the TAIR10 release"), and TAIR's
  records give the assembly as unchanged between TIGR5 and TAIR8 apart from
  substitutions. No difference reaches the 50 kb rearrangement gate or
  changes a chromosome's contiguity state, telomeres or organelles, so a
  TAIR8 query would only repeat the `tair10` negative control.
- **Col-XJTU and Col-PEK versions.** GWH holds an earlier version of each
  (GWHBDNP00000000, GWHBFWQ00000000) with other chromosome lengths; the
  NCBI copies are of different versions too (GCA_049861075.1 is the
  earlier Col-XJTU). The benchmark uses the GWH `.1` releases, which the
  papers cite.

### Organelles

TAIR10 as released in 2010 carried a 366,924 bp mitogenome (Y08501) that
Sloan et al. 2018 showed to be from C24, not Col-0. The `TAIR10_chr_all.fas.gz`
TAIR serves today carries the Col-0 mitogenome BK010421.1 (367,808 bp;
nuclear chromosomes and ChrC unchanged), and so does this benchmark's
reference. Col-CEN v1.2 appended the 2010 ChrC and ChrM to its chromosomes,
so its ChrM is the C24 sequence: the two differ by recombination across
repeats and by sequence (Fields et al. 2022), which tests `organelle_complete`
against a related but rearranged reference. Col-CC as served by TAIR carries
AP000423.1 and BK010421.1, the reference's organelles. Col-XJTU and Col-PEK
have no organelle sequences.

### Class names

No row names a class the copy-class rework renamed (`chrom_debris`,
`debris` and `unclassified` became `haplotypic_duplication`,
`false_duplication`, `extra_copy`, `redundant` and `unplaced`;
`organelle_debris` became `organelle_fragment`).

## Running

```bash
benchmarks/arabidopsis/fetch_data.sh DATA_DIR
```

Downloads resume, and files verified against `sources.tsv` (size, and the
md5 published by GWH or computed on the first download for TAIR, GitHub and
1001genomes) are skipped on reruns. Writes `DATA_DIR/reference.fa.gz` and
`DATA_DIR/assemblies.tsv` (the `--fofn`).

```bash
sbatch -c 4 --mem 32G -t 12:00:00 --wrap "benchmarks/arabidopsis/run_dnadis.sh DATA_DIR OUT_DIR --cluster --partition cpuq --max-threads-dist 16 --max-mem-dist 64"
```

`run_dnadis.sh` runs `dnadis assess` in nucleotide mode with the plant telomere repeat
(`TTTAGGG`) and the bundled Arabidopsis 45S rDNA unit, and skips compleasm
and the HTML report. Extra arguments go to `dnadis assess`.

```bash
python benchmarks/arabidopsis/evaluate.py OUT_DIR
DNADIS_ARABIDOPSIS_RESULTS=OUT_DIR pytest -m integration tests/test_arabidopsis_benchmark.py
```

`evaluate.py` writes `OUT_DIR/benchmark_report.tsv` and
`OUT_DIR/unmatched_calls.tsv`, prints the pass rate per query and
expectation kind, and exits non-zero when a `hard` row fails; the
integration test asserts the same. The scoring is shared with the human
benchmark (`benchmarks/scoring.py`).

## The inventory

`expected_differences.tsv` is generated, and committed:

```bash
python benchmarks/arabidopsis/build_inventory.py
```

It joins the hand-written rows of `curated.tsv` with one `no_call` row per
chromosome arm of each Col-0 query. The sources are papers and the
downloaded sequences; each row cites its source:

| Source | Rows |
|---|---|
| Naish et al. 2021 Science doi:10.1126/science.abi7489 | Col-CEN contiguity and telomeres; no large structural difference between Col-CEN and TAIR10 in the chromosome arms (the arm rows) |
| Wang et al. 2022 GPB doi:10.1016/j.gpb.2021.08.003, Tables S3, S6 | Col-XJTU gaps and telomere ends |
| Hou et al. 2022 Mol Plant doi:10.1016/j.molp.2022.05.014; GWH `Complete=` flags | Col-PEK contiguity |
| Col-CC v2 (GCA_028009825.2); Fultz et al. 2023 Sci Adv doi:10.1126/sciadv.adj4509 | Col-CC contiguity, NORs |
| Jiao & Schneeberger 2020 Nat Commun doi:10.1038/s41467-020-14779-y, Supplementary Table 11; Fransz et al. 2016 Plant J doi:10.1111/tpj.13262 | Ler inversions ≥ 50 kb (TAIR10 coordinates) |
| Rabanal et al. 2022 NAR doi:10.1093/nar/gkac1115 | TAIR10 pericentromeric intervals with misplaced contigs, which bound the arm rows (arm = more than 1 Mb from them) |
| Fields et al. 2022 GBE doi:10.1093/gbe/evac059; Sloan et al. 2018 Plant Cell doi:10.1105/tpc.18.00024 | Chr2 mitochondrial insertion; C24 vs Col-0 mitogenomes |
| the downloaded FASTA files (md5 in `sources.tsv`) | gap counts, telomere arrays at each end, organelle identity |

Where a paper states a contiguity or telomere result, the row was checked
against the FASTA file: telomere arrays of each end were measured, and a
row is `hard` or `scored` only when dnadis's rule (an outward array of at
least 200 bp, `--telomere-min-bp`, within 1 kb of the end) gives one answer
with a margin; arrays near 200 bp are `info`. For example, Col-CC v2's NOR
ends carry 35 bp of CCCTAAA, so Chr2 and Chr4 are `single`, not `T2T`.

Rows whose `query` is `reference` score dnadis's telomere calls on TAIR10
itself (`reference/reference.ref_lengths.tsv`). TAIR10 has 95 N runs, a
1 kb gap at the NOR end of Chr2 and Chr4, and full-length telomere arrays
at none of its ends; only the Chr2 3′ end carries one of at least 200 bp
(455 bp). The 3′ end of Chr3 is a 28 bp CCCTAAA run pointing inward, where
TAIR10 diverges from Col-CC: the real end lies about 9.4 kb further.

Columns are those of the human benchmark (see `benchmarks/human/README.md`),
plus the expectation `telomere:<ENDS>` (`both`, `start`, `end`, `neither`;
`|` separates accepted values): the telomere ends of the contig named in
`chrom` (`coord_system=query`), or of the `chrom_assigned` contigs on
reference chromosome `chrom` taken together (`coord_system=ref`), in
reference orientation. `chrom` may be `nuclear` (Chr1–Chr5). Reference
chromosome names compare without regard to case (dnadis writes TAIR10's
`Chr1` as `chr1` in contig and call tables).

## Baseline

dnadis with the reference-span gate (#106, 2026-12-09; the same calls
with it measured on alignment blocks as well, #108), `run_dnadis.sh
--cluster`, all six queries in one run (8.5 min wall clock from scratch on
159e491; the reruns reused its alignments):

| Query | hard | scored | unmatched calls |
|---|---|---|---|
| `reference` | 1/1 | telomere 2/2 | |
| `tair10` | 5/5 | | 0 |
| `colcen_v1.2` | 9/9 | class 1/1, arm no_call 10/10 | 3 |
| `colxjtu` | 10/10 | arm no_call 10/10 | 1 |
| `colpek` | 10/10 | arm no_call 10/10 | 1 |
| `colcc_v2` | 10/10 | arm no_call 10/10 | 1 |
| `ler_v2.0` | 3/3 | inversion 4/5, telomere 3/3 | 1 |

- **Contiguity, telomeres, organelles.** Every state and telomere row
  passes, including `gapped` for a gap in CEN1 (Col-XJTU) or in NOR2
  (Col-PEK), `single` for NOR ends without a telomere, and Col-CEN's C24
  mitogenome as `organelle_complete` against the Col-0 one. The reference's
  telomere calls match the sequence: only the Chr2 3′ end. Ler's largest
  unplaced contig (`tig00012238`, 363 kb) is its `organelle_complete` chrM
  (`chrM_found` yes, no chrC).
- **Repeat copies against short reference loci.** On 159e491, before
  rearrangement runs needed a reference span of at least half their contig
  span, the Col-0 queries had
  15–19 unmatched calls each, and every `*_Chr1_right_arm` row failed. The
  arm failure was a `reciprocal_translocation`: ATHILA5 copies in each
  assembly's CEN5 region, 133 kb of contig over 10.7 kb of TAIR10 Chr1 at
  16.51 Mb (the start of AT1TE54480, TAIR10's ATHILA5 copy there), made
  reciprocal by CEN1 satellite aligning to 12 kb of CEN180 in TAIR10 CEN5.
  Most other unmatched calls were the same pattern on four ~12 kb TAIR10
  loci (CEN180 at Chr2 3.61 Mb and Chr5 11.73 Mb, an ATHILA-like element at
  Chr3 14.19 Mb, ATHILA at Chr4 3.97 Mb), with contig spans of 77 kb to
  5.4 Mb, two of them `high`.
- **Unmatched calls in the Col-0 queries** (1–3 each) are pericentromeric
  inversions inside Rabanal et al.'s masked intervals (Chr1 14.66–14.86 Mb
  in all four; Chr3 13.70–13.79 Mb and Chr5 11.67–11.71 Mb in Col-CEN):
  the TAIR10 pericentromere errors.
- **Ler.** Four of the five inversions are found, hk4S as `high`
  (1.75–2.78 Mb on TAIR10; the documented proximal breakpoint is at
  1.61 Mb, inside the knob repeats). The two adjacent pericentromeric
  inversions on Chr5 (12.59–12.99 and 13.05–13.28 Mb) come out as one
  call over 12.61–13.26 Mb, which matches the first only. The one
  unmatched call (Chr5 12.90–12.99 Mb, 76 kb) lies inside that pair.

## Known blind spots

- **Pericentromeres.** TAIR10 misplaces contigs in the pericentromeres
  (Rabanal et al. 2022), and the long-read assemblies add megabases of
  centromere and 5S rDNA sequence there. dnadis calls inversions and
  translocations between those regions and the TAIR10 pericentromeres;
  they are listed in `unmatched_calls.tsv` but not scored, since no source
  gives the expected calls.
- **The Chr2 mitochondrial insertion** (270 kb in TAIR10, 370 kb in Col-CEN,
  641 kb in Col-XJTU) is inside the chromosome and changes no class or call.
- **rDNA inside chromosomes.** The NOR arrays of Col-CC v2 and the partial
  ones of Col-CEN, Col-XJTU and Col-PEK stay in `chrom_assigned`
  chromosomes; no row tests the `rDNA` class.
- **Ler outside its inversions.** Translocations and copy-number
  differences between Ler and Col-0 are not inventoried; Ler's calls that
  match no inversion row are listed in `unmatched_calls.tsv`.

## Misjoin benchmark

The assemblies above are chromosome-level, so their misjoin calls can only
be false. `misjoin/` holds a query with planted joins, to test the calls of
`dnadis assess`, the breaks of `--break` and `dnadis scaffold` on the broken
contigs. It is cut from the Col-0 HiFi assembly of Rabanal et al. 2022
(GCA_946499705.1, five chromosomes with 100 bp gaps), whose HiFi reads
(ENA ERR8666127, about 130x) are in the same study, so read evidence is
for the sequence the query is made of.

`misjoin/make_fragmented.py` (seeded) cuts the chromosomes at their gaps
and at random positions, at least 300 kb apart, into 55 contigs, then joins
some of the pieces:

| Kind | Junctions | Planted join |
|---|---|---|
| `between_chromosomes` | 4 | ends of pieces of two chromosomes |
| `scaffold_gap` | 2 | the same, across a 100 bp N run |
| `centromere` | 2 | the left arm of one chromosome to the right arm of another, inside their CEN180 arrays (Chr1/Chr3, Chr4/Chr5) |
| `insertion` | 4 | a 50–300 kb piece of one chromosome inside a contig of another (two junctions each) |
| `within_chromosome` | 2 | two pieces of one chromosome at least 5 Mb apart |
| `inversion` | 2 | two neighboring pieces, the second reversed |

`dnadis misjoin` examines junctions between reference chromosomes and
between copies of one chromosome (a jump back of at least 1 Mb over shared
reference), so it does not call the last two kinds: they measure what
`--break` leaves joined, and what `dnadis scaffold` does with it. Contigs
are reversed at random and shuffled. The truth is written beside
the query: `col0_frag.fa.parts.tsv` (each contig's parts and their places
in the Col-0 assembly) and `col0_frag.fa.joins.tsv` (one row per planted
junction).

```bash
benchmarks/arabidopsis/misjoin/fetch_data.sh MISJOIN_DIR
sbatch -c 8 --mem 16G -t 12:00:00 --wrap "benchmarks/arabidopsis/misjoin/fetch_reads.sh MISJOIN_DIR sra"
```

`fetch_data.sh` fetches the Col-0 assembly and builds the query;
`fetch_reads.sh` fetches the 14 GB of reads, from ENA (`ena`, the default:
ENA's file, checked by size and md5) or from the SRA file on its AWS mirror
(`sra`: checked with `vdb-validate`, converted with `fasterq-dump`, needs
sra-tools and pigz). ENA's FTP may serve them at about 1 MB/s, the AWS
mirror about 20 times faster. The two give the same reads in different
files, and each route leaves the other's file alone.

```bash
sbatch -c 4 --mem 32G -t 1-0 --wrap "benchmarks/arabidopsis/misjoin/run_dnadis.sh DATA_DIR SISTERS_DIR MISJOIN_DIR OUT_DIR --cluster --partition cpuq --max-threads-dist 16 --max-mem-dist 64"
python benchmarks/arabidopsis/misjoin/evaluate.py OUT_DIR MISJOIN_DIR
```

`SISTERS_DIR` is an output folder of the main benchmark: its Col-0
assemblies and Ler are the sisters (TAIR10 is left out, as the reference).
The Col-0 assemblies are of the query's genotype, so their carriers of a
join do not count, while their contradictions do. `run_dnadis.sh` runs the
calls with three kinds of evidence: `dnadis assess --break` with the reads
(sampled to 40x) and the sisters (`OUT_DIR/run`), then `dnadis misjoin
identify` with the reads only (`OUT_DIR/reads_only`) and with the sisters
only (`OUT_DIR/sisters_only`), and finally `dnadis scaffold` on the broken
query (`OUT_DIR/run/scaffold`).

`evaluate.py` gives each planted junction the call whose break interval
holds it (within 20 kb), lists every other call as false, and traces the
scaffold AGP through the break AGP to the Col-0 assembly: a join between
two consecutive places of a scaffold is correct when they are on one
chromosome and strand, in order, with no other part of the query between
them. It writes `OUT_DIR/misjoin_report.tsv`,
`OUT_DIR/misjoin_false_calls.tsv` and `OUT_DIR/scaffold_joins_report.tsv`.

Results on 3068f20 with the scaffold fixes of `fix/scaffold-ragtag-fragment-orientation`
(read-split breaks within 6 bp of the planted junction):

| Kind | Reads + sisters | Reads only | Sisters only |
|---|---|---|---|
| `between_chromosomes` (4) | 4 break | 3 break, 1 review | 4 break (medium) |
| `insertion` (4) | 4 break | 4 break | 4 review |
| `centromere` (2) | 2 review | 2 review | 2 review |
| `scaffold_gap` (2) | 2 review | 2 review | 2 review |
| `within_chromosome`, `inversion` (4) | no call | no call | no call |
| other calls | 13 keep, 1 review | 2 keep, 11 review | 13 keep, 1 review |

No mode breaks a contig where nothing was planted; the other calls are at
repeat arrays (`piled_side`, tandem repeats). Sisters alone break at most
at `medium`, which `--break` does not apply by default, and sisters stop
read-only `review` calls at arrays from becoming candidates. Of the 50
joins `dnadis scaffold` makes, 37 are correct; the 13 others carry the
planted joins left unbroken (the `review` calls and the last two kinds).
Before the fixes, RagTag did not run against TAIR10's `Chr` names and
fragments kept their input strand: 11 of 50 were correct.
