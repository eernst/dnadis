# TODO

## Copy classes: open items

The copy classes (`classification/copies.py`) replaced `chrom_debris`,
`debris` and `unclassified`. Still open:

- **Foreign copies.** A low-depth contig closer to the reference or to a
  sister assembly than to the contig's own chromosomes (contamination by a
  related line, or a sample mix-up) is now `false_duplication` (contig
  < 0.3×) or `unplaced`. A `foreign` class (or a cobiont route) needs the
  sister or reference identity next to the own-assembly one.
- **Subgenome sets.** The redundancy alignment takes the best window on any
  chromosome-length contig. In a polyploid, a fragment of one subgenome set
  aligns at 95–99% to the other set's chromosome; at full depth it is
  `extra_copy` (a `chrom_fragment` stays), but at half depth beside a
  half-depth homeolog it can read as an allelic pair. Compare a fragment
  only with chromosomes of its own set, at an identity above the assembly's
  identity between sets.
- **Fragments flagged `subgenome_basis = extra_copy`.** On a chromosome split
  into query subgenome sets, a fragment whose reference footprint every
  full-length copy already covers, but that is not near-identical to any of
  them, stays `chrom_fragment` without a set; scaffolding emits it on its own
  and phylogeny BUSCO extraction skips it. The copy classes leave it there
  unless it is a haplotypic or false duplication.
- **Full-depth homeologs through the phase-6 gate.** Full-depth homeologous
  copies ≥ 98% identical become interim `chrom_debris` and then `extra_copy`,
  not `chrom_fragment`. Judging them by their own set (above) would keep
  them placed.
- **Dosage of `extra_copy`.** The class holds both full-depth copies and
  half-dosage third copies; a column for the copy's dosage (from
  `depth_ratio`) would separate them in the reports.
- **ENA list files.** Write the chromosome and unlocalised lists from
  `insdc_role` (and AGP for scaffolds) for submission.
- **Read test without the alignment.** A rerun whose depth BAM was removed
  reuses the pairs it tested before; new pairs go untested. Realigning only
  the reads of those pairs' regions would avoid a full realignment.

## True contaminant (adapter / vector) detection phase

The centrifuger screen (phase 7) classifies contigs by taxonomy and is best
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
  `no_gap_bracket`, `telomere_inward`, `beyond_telomere`) or, without one, rDNA, sister-placed, `extra_copy` and
  RagTag-unplaced contigs.
- `comparison_summary.tsv` has no scaffolding columns (joined Mb, joins,
  scaffold N50, chromosomes in one scaffold).
- Joins between copy sets or against sister-assembly evidence are not flagged
  in either report.

## BUSCO tables: choose the contig sets

The BUSCO tables in both reports have two fixed sets, Chromosome-length
(`chrom_assigned`, `chrom_unassigned`) and Other (every other contig). Make
each a picker instead:

- Chromosome-length, with an option to add `chrom_fragment` contigs: for
  contig-level assemblies, whose chromosome sequence is mostly fragments, that
  is the useful view.
- Other: All other by default, with a radio list to show one class at a time
  (`chrom_fragment`, the copy classes, `unplaced`, organelles, rDNA, …), so a
  duplicated BUSCO can be traced to the class that holds it.

The derived summaries are fixed at run time (`compleasm_chrs/`,
`compleasm_non_chrs/`), so this needs the per-class S/D/F/M counts written
out: per class from the full table, and for the chromosome-length set with and
without fragments, since D counts across contigs and does not add up between
sets. The report then switches between precomputed rows in the browser.

## Read evidence for scaffold joins

Reads are aligned to the input contigs (phase 2), never to the scaffolds, so
no read evidence backs a scaffold join or a fragment placed in a gap. Check
each join from the contig-level alignment instead of remapping: reads
leaving the end of one contig with a supplementary alignment at the facing
end of the contig placed beside it support the join; reads that stop at both
ends, with none crossing, argue against it. Report the counts per join (AGP
and the scaffolding summary in the reports) before using them to keep or
drop joins.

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

## Other ways to call rearrangements

dnadis calls rearrangements from macro blocks of each assembly against one
reference (`detection/rearrangements.py`: runs along the query, gated by
span, aligned content and reference-span ratio), and checks
reference-chromosome switches along contigs against sister assemblies
(`dnadis misjoin`: every switch, or the fusion calls in the multi-assembly
pass). Compare this with:

- **SyRI**: synteny and rearrangements (inversions, translocations,
  duplications, plus SNPs and indels inside syntenic regions) from a
  whole-genome alignment of two chromosome-level assemblies. It compares
  homologous chromosomes as single sequences with matching names and the
  same orientation, so it would need one sequence per chromosome copy (the
  scaffolds, or chromosome-scale contigs) renamed to the reference names,
  not `chrs` with its split-copy pieces and fragments.
- **Pangenome graphs** built from every assembly of a multi-assembly run:
  Minigraph (structural variants ≥ 50 bp on a reference backbone, fast),
  Minigraph-Cactus (base-level, anchored on one or more references) and
  PGGB (all-to-all alignment, no reference). Inversions appear as bubbles
  across the assemblies rather than per assembly against one reference,
  which could replace pairwise synteny and part of sister anchoring. Both
  Minigraph-Cactus and PGGB build one graph component per chromosome, so a
  segment moved between chromosomes is not a bubble: it lands in the other
  chromosome's component or is left out.

Background: Kopalli et al. 2025, *GigaScience* 14, giaf121
([doi:10.1093/gigascience/giaf121](https://doi.org/10.1093/gigascience/giaf121)),
compare Minigraph, PGGB and Minigraph-Cactus on sorghum assemblies with
metrics for completeness, duplication and structural-variant fidelity, and
apply them to soybean, barley and oilseed rape (an allopolyploid).

To find out, on the Arabidopsis and human benchmarks and an allopolyploid
multi-assembly set:

- Which expected inversions and translocations each method finds that
  `rearrangements.tsv` misses, and the reverse; how each handles repeat-copy
  runs (what the reference-span gate removes) and centromeres.
- How each represents translocations between chromosomes.
- Whether homeologs stay apart in a graph or collapse, and whether
  homeologous exchanges can be told from best-hit switches.
- Run time and memory at multi-assembly scale (PGGB's all-to-all alignment
  grows with the square of the assembly count).
- Whether to use one as an optional backend, as a check on dnadis calls, or
  only as a benchmark comparison.

## Flexible synteny plot order (all-pairs alignment)

The comparison synteny plot draws assembly-to-assembly ribbons only between
neighbors in the `--assembly-sort-order` order, plus the non-adjacent pairs
`_submit_nonadj_pairs()` adds to bridge a chromosome an intermediate
assembly lacks (`cli.py`). Pairwise results are cached as
`pairwise/{left}_vs_{right}.macro_blocks.tsv`, so any change of order (a new
sort rule, an added or dropped assembly) realigns every new neighbor pair: a
maize run with 5 assemblies spent ~40 min on new pairwise minimap2 jobs after
the sort change in #117, against ~18 min for the per-assembly pipelines. A
flipped pair (`B_vs_A` when `A_vs_B` is cached) is realigned too.

Investigate aligning every pair once (n(n-1)/2: 10 for 5 assemblies, 28 for
8) and making the order a plotting choice rather than a compute choice:

- Store each pair in one fixed direction (e.g. names sorted) and swap the
  left/right columns of `macro_blocks.tsv` when the plot needs the other
  direction. Block rows are per query contig (chains filtered per contig,
  minimap2 `tp`/MAPQ are query-relative), so the swap is fine for drawing
  ribbons but the stored direction must not depend on the sort order, or
  results would depend on cache history.
- With all pairs available, let the comparison report reorder the tracks
  interactively (drag or a select list), redrawing ribbons from the
  precomputed pairs; the static PDF keeps the `--assembly-sort-order` order.
- Non-adjacent bridging pairs become lookups instead of extra jobs.
- Cost: first run aligns about twice as many pairs as now for 5 assemblies,
  growing with the square of the assembly count; consider an option
  (`--pairwise all|adjacent`) and a size cap above which it falls back to
  adjacent pairs. Check report size with all ribbon sets embedded.
