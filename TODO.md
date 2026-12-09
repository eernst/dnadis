# TODO

## Classification for extra copies of a chromosomal region

On a chromosome split into query subgenome sets, a fragment whose reference
footprint is already covered by every full-length copy, but which is not
near-identical to any of them (so phase-5 chromosome debris misses it), is
flagged `subgenome_basis = extra_copy` and left without a set. It stays
`chrom_fragment` (in `chrs.fasta.gz`), but scaffolding emits it on its own
and phylogeny BUSCO extraction skips it. These contigs mix several origins
that read depth partly separates:

- collapsed duplicates or amplified regions (depth ratio ~2×)
- divergent haplotigs of one homeolog (depth ratio ~0.5×)
- segmental duplications or an extra homeolog of a region (depth ratio ~1×)

Consider a dedicated classification (e.g. `chrom_extra_copy`) with its own
FASTA, report colour and comparison columns, annotated with depth ratio.
The `redundancy_*` contig_summary columns (stage 1 of evidence-defined
haplotig / assembly duplicate / extra copy classes) already measure coverage
by the assembled chromosome-length contigs, with identity and depth ratios;
the class could be built on them.

Related: the footprint-containment route to `chrom_debris` gates on chain
identity to the *reference* (`--fragment-debris-min-identity`, 0.98
gap-compressed in nucleotide mode), which a divergent reference never
reaches; a containment rule based on coverage by the assembled copies would
catch these contigs regardless of reference distance.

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
