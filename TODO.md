# TODO

## Phase order: evidence before classification

Read depth (phase 13) runs after classification (phase 11) and rearrangement
detection (phase 12), so no class can use it. Read alignment does not depend
on classification, so it can move earlier. Reorder the phases once:

1. Evidence: read alignment and depth first, then synteny, organelle, rDNA,
   own-assembly redundancy, cobiont and telomere detection.
2. Classification, using depth.
3. Annotation: rearrangements, rDNA consensus, compleasm.
4. Scaffolding, with join checks from split reads on the contigs (no
   remapping of reads to the scaffolds).
5. Outputs.

Renumber the phases in `cli.py`, the logs, CLAUDE.md and the README in the
same change. This unblocks the classes below.

## Stage 2: haplotig, assembly duplicate and extra-copy classes

Stage 1 (`detection/redundancy.py`) writes the `redundancy_*` and
`target_depth_ratio` contig_summary columns: the best window of each
non-chromosome-length contig on the assembly's chromosome-length contigs,
its gap-compressed identity, and the depth of the contig and of the matched
region. Classes do not use them yet. Stage 2 dissolves `chrom_debris` and
`debris` and sorts their contigs on two axes:

1. Relation to the assembly's own chromosomes, within the contig's own
   subgenome set: redundant (a collinear match over ≥ ~80% of the contig),
   partial, or unique (scattered repeat-only hits).
2. Depth of the contig and of the region it matches (needs `--reads`).

| Class | Evidence | FASTA |
|---|---|---|
| `chrom_fragment` | unique, placed on the reference (unchanged) | chrs |
| `haplotig` | redundant, ≥ 98% and < 99.9% identical, contig and matched region both ~0.5× (reads separate the alleles) | haplotigs |
| `assembly_duplicate` | redundant, ≥ 99.9% identical with reads split between the copies (mosdepth runs without a MAPQ filter, so each reads ~0.5×), or contig < 0.3× | duplicates |
| `extra_copy` | redundant, contig ≥ ~0.8×: a segmental duplication or an extra homeolog of a region at ~1×, flagged as collapsed or amplified at ≥ 1.5× (`depth_ratio`) | extra_copies |
| `foreign` (candidate) | low depth, closer to the reference or a sister assembly than to the contig's own chromosomes | foreign, or cobionts |
| `redundant` | redundant, but no read depth | redundant |

Each class gets its own report colour and comparison columns. The
non-synteny `debris` class (reference coverage > 50% or ≥ 2 protein hits,
no `best_ref`) goes too: its contigs are sorted on the same axes, and those
with no evidence become `unclassified`. `organelle_debris` could become
`organelle_fragment` (likely nuclear insertions of organelle DNA, or partial
organelle genomes).

Without reads, unique contigs and contigs with no evidence are sorted as
above, and redundant ones go to `redundant`, since haplotig, duplicate and
extra copy differ only in depth. Still to decide: whether ≥ 99.9% copies
without reads are `assembly_duplicate` (as `is_own_assembly_copy()` already
treats them for scaffolding and sister anchoring, where only the haplotig
arm needs depth) or `redundant` with the rest.

Cases it has to cover:

- On a chromosome split into query subgenome sets, a fragment whose
  reference footprint every full-length copy already covers, but that is
  not near-identical to any of them, is flagged `subgenome_basis =
  extra_copy` and left without a set. It stays `chrom_fragment` (in
  `chrs.fasta.gz`); scaffolding emits it on its own and phylogeny BUSCO
  extraction skips it.
- Full-depth homeologous copies ≥ 98% identical still become `chrom_debris`
  through the phase-5 gate. `is_own_assembly_copy()` needs the depth test
  there too.
- In a polyploid, a fragment of one subgenome set aligns at 95–99% to the
  other set's chromosome. Compare a fragment only with chromosomes of its
  own set, at an identity above the assembly's identity between sets.
- The footprint-containment route to `chrom_debris` gates on chain identity
  to the *reference* (`--fragment-debris-min-identity`, 0.98 gap-compressed
  in nucleotide mode), which a divergent reference never reaches. Coverage
  by the assembled copies catches these contigs whatever the reference
  distance.

Depends on the phase reorder above.

## True contaminant (adapter / vector) detection phase

The centrifuger screen (phase 6) classifies contigs by taxonomy and is best
understood as **cobiont** detection — it flags sequence from organisms that
co-occur with the target (symbionts, commensals, gut/endophytic microbiota,
co-purified organisms). These are biologically real and not necessarily
artifacts.

Genuine **contaminants** — sequencing adapters, cloning/expression vectors,
spike-ins, and other engineered or technical sequence — are a different problem
and call for a different method (e.g. matching against UniVec / adapter
databases, exact/near-exact local alignment rather than k-mer taxonomic
classification).

Add a dedicated contaminant-detection phase that:

- Runs **before** the centrifuger cobiont screen, so adapter/vector sequence is
  removed (or flagged) before taxonomic classification.
- Uses an alignment-based methodology against vector/adapter references
  (e.g. UniVec) rather than taxonomic k-mer matching.
- Emits its own classification category (`contaminant`) and output FASTA/TSV,
  kept distinct from `cobiont`.

## Scaffolding results in the reports

With `--scaffold`, the comparison report's Scaffolding tab summarizes joins per
assembly, and both reports draw scaffold brackets or pills in their synteny
plots. Most other report sections still describe contigs:

- Nx curves, the contiguity heatmap and chromosome completeness use contig
  lengths. Scaffold-level versions (or a contig/scaffold toggle) would show
  what scaffolding changed.
- The per-assembly report has no scaffolding summary: joins per scaffold,
  RagTag location/orientation confidence, and the contigs left on their own
  with the reason: `scaffold_exclusion` (`own_assembly_copy`,
  `out_of_reference_order`, `chimeric_fragment`, `gap_ambiguous`,
  `no_gap_bracket`) or, without one, rDNA, sister-placed, `extra_copy` and
  RagTag-unplaced contigs.
- `comparison_summary.tsv` has no scaffolding columns (joined Mb, joins,
  scaffold N50, chromosomes in one scaffold).
- Joins between copy sets or against sister-assembly evidence are not flagged
  in either report.

## Reference-order guard for split-copy pieces

The scaffolder's reference-order guard (`scaffolding.py:_out_of_order_fragments()`,
`scaffold_exclusion = out_of_reference_order`) checks only `chrom_fragment`
contigs. It leaves a fragment out when the midpoint of its reference
footprint falls inside the footprint of the contig RagTag placed next to it,
and that neighbour is at least as wide. Pieces of a split copy
(`chrom_assigned`, not chromosome-scale after `demote_split_copies()`) and
scaffolded rDNA contigs are never checked.

Applied to them in a multi-assembly test run, the same rule would flag 7 of
293 joined split-copy pieces and 1 joined rDNA contig. Of the 28 fragments the
guard left out, 17 sat inside a split-copy piece rather than a whole
chromosome.

Before widening:

- Check the flagged pieces against reads (split reads at the RagTag junction,
  depth over the footprint overlap) to tell overlapping tiles of one copy
  from misplaced or redundant pieces. RagTag does not merge overlaps, so a
  true tile overlap still duplicates sequence in the scaffold.
- A piece carries more sequence than a fragment; dropping a true tile splits
  an otherwise correct scaffold.
- A fragment is dropped only beside a neighbour that stays. If host pieces
  can be dropped too, fragments inside them may then be kept, so recount the
  dropped fragments after widening.

## Size filter for rearrangements in the reports

The rearrangements section of the assembly report has an interactive
minimum-confidence filter (radio buttons, `filterRearr()` in
`assembly_report.tmpl.Rmd`), but no way to hide calls by size. Add a
minimum-span control (e.g. a slider or preset thresholds such as 100 kb,
1 Mb, 10 Mb on `span_bp`) that combines with the confidence filter: a row
shows only when it passes both. The confidence labels show call counts per
level; with both filters, those counts should reflect the current span
threshold. Check whether the comparison report's rearrangement summaries
(the `Rearr` count per assembly) need the same control.
