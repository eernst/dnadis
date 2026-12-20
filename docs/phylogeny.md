# Phylogeny: per-leaf single-copy BUSCO accounting

The species-tree pipeline in `dnadis/phylogeny/` builds a leaf for every
`(assembly, reference_subgenome, query_subgenome)` combination and chooses
the BUSCOs that are single-copy *within each leaf*.  Compleasm's global
`Complete`/`Duplicated` label is **not** what governs that decision — it is
recomputed per leaf from the rows of the leaf's own
`full_table_busco_format.tsv` (see [Hits chosen per leaf](#hits-chosen-per-leaf)).

This document explains how the same BUSCO appears differently in each
ploidy combination, so the per-leaf accounting matches biological intent.

Both `chrom_assigned` and `chrom_fragment` contigs anchor BUSCOs into leaves.
Fragments are included because in fragmented assemblies much chromosomal
sequence — and its single-copy BUSCOs — sits in sub-chromosome-length contigs;
excluding them would starve exactly the leaves that limit the cross-leaf
supermatrix. The per-leaf single-copy rule is self-protecting against any
redundant fragment that slips through the `chrom_debris` containment gate: a
BUSCO appearing twice in a leaf simply drops out of that leaf's single-copy
set rather than corrupting the alignment.

## Leaf identity

A leaf is identified by:

- **assembly**: name of the query (or `reference`)
- **ref_subgenome**: suffix of the assigned reference chromosome name
  (e.g. `chr3A` → `A`, `chr3P` → `P`); `None` if the reference is monoploid
- **query_subgenome**: within-query duplication group inferred by
  `classifier.infer_query_subgenomes()`: `s1`, `s2`, … when the query
  carries more than one set for that reference subgenome (chromosomes that
  were not split count as set `s1`), otherwise `None`

The leaf label is `assembly[_ref_sg][_query_sg]`.  Examples:

| assembly | ref_sg | query_sg | label        |
|----------|--------|----------|--------------|
| asm1     | None   | None     | `asm1`       |
| asm1     | `A`    | None     | `asm1_A`     |
| asm1     | None   | `s2`     | `asm1_s2`    |
| asm1     | `A`    | `s2`     | `asm1_A_s2`  |

## How compleasm labels rows under each ploidy combination

For one BUSCO gene, the `full_table_busco_format.tsv` produced by
compleasm-on-chrs.fasta has one row per detected hit (status set per
*global* count: `Complete` = 1 hit, `Duplicated` = ≥2 hits, `Fragmented` =
partial, `Missing` = none).  The table below shows what dnadis sees for a
single BUSCO under each input topology, and which leaves count it as
single-copy.

| Input topology | Hits in compleasm output | Compleasm global status | Per-leaf hit counts | Single-copy in which leaves? |
|---|---|---|---|---|
| Collapsed haploid / diploid query, monoploid reference | 1 hit on the chrom set | `Complete` | `(asm, None, None)`: 1 | ✓ in the single leaf |
| Polyploid reference, haploid/collapsed query (chr1A *and* chr1P present) | 2 hits — one on the A-mapped contig, one on the P-mapped contig | `Duplicated` | `(asm, A, None)`: 1, `(asm, P, None)`: 1 | ✓ in **both** leaves |
| Monoploid reference, polyploid query (primary + alt haplotypes on the same chr) | 2 hits — one on each haplotype contig | `Duplicated` | `(asm, None, s1)`: 1, `(asm, None, s2)`: 1 | ✓ in **both** leaves |
| Polyploid reference *and* polyploid query | 4 hits — one per (ref_sg × query_sg) combination | `Duplicated` | `(asm, A, s1)`: 1, `(asm, A, s2)`: 1, `(asm, P, s1)`: 1, `(asm, P, s2)`: 1 | ✓ in **all four** leaves |
| Genuine duplication within one subgenome (e.g. tandem duplicate on chr3A) | ≥2 hits, all on contigs assigned to the same subgenome | `Duplicated` | `(asm, A, None)`: 2+ | ✗ in that leaf (excluded from supermatrix for *that* gene) |
| Subgenome-specific loss (present in A, missing from P) | 1 hit on the A-mapped contig | `Complete` | `(asm, A, None)`: 1, `(asm, P, None)`: 0 | ✓ in A only |
| Fragmented (partial hit, low score) | hit row with `Fragmented` status | `Fragmented` | excluded at parse time | ✗ everywhere — translated protein is unreliable |
| Missing | no hit row beyond the bare `Missing` entry | `Missing` | excluded at parse time | ✗ everywhere |

## Why this matters

If `single_copy_genes()` filtered on `status == "Complete"` alone, every
BUSCO that persists as one homeolog per ancestral subgenome would be
discarded — because compleasm marks the whole row set `Duplicated` when
≥ 2 copies are found, regardless of where they sit.  In an allopolyploid
with *n* well-retained ancestral subgenomes, most conserved single-copy
ancestral genes appear *n* times in compleasm's output and are therefore
all global-Duplicated; the share of `Duplicated` BUSCOs can exceed 90 %.
Filtering them out leaves single-digit per-leaf completeness and the
threshold (`--phylo-min-busco-completeness`, default 50 %) drops nearly
every leaf.  Recomputing per-leaf counts fixes this without changing the
threshold's semantics: it still means "≥ 50 % of the lineage's BUSCOs
present exactly once in this leaf".

## Hits chosen per leaf

The table above describes compleasm's output when it reports every copy.
It does not always: per BUSCO, compleasm keeps the hits of the protein that
scores best in hmmsearch and, of those, the copies within 20% of the best
(`--min_diff`).  A homeolog copy that scores lower, or that only another of
the BUSCO's proteins aligns to, is left out of the whole-assembly table, and
so are chromosome copies outscored by a haplotig.  Leaves would then miss
BUSCOs their own sequence carries.

Each leaf therefore gets its own selection: compleasm's selection step
(`compleasm analyze`) runs on the leaf's contigs' share of the run's miniprot
alignments and hmmsearch results, in
`{output_dir}/phylogeny/busco_leaves/<label>.<run digest>/`
(`busco_extraction.LeafSelector`; with `--cluster`, one job per assembly).
Nothing is aligned or searched again.  Not covered: miniprot aligns a
protein to further copies only within 95% of its best alignment score, so a
copy below that has no alignment to choose.  A run whose contigs all lie in
one leaf keeps the run's table, as does a run whose alignments `dnadis
cleanup` removed (with a warning).

## Supermatrix construction

A BUSCO contributes a row to the supermatrix only when it is single-copy
in **every retained** leaf.  Under the matrix above:

- Globally `Complete` BUSCOs are usable whenever the one hit lands on a
  retained leaf and that leaf has no other copies elsewhere.
- Globally `Duplicated` BUSCOs are usable when every retained leaf has
  exactly one copy.
- Globally `Fragmented`/`Missing` BUSCOs are never usable.

The protein sequence for each single-copy hit is looked up in compleasm's
`translated_protein.fasta` by `(busco_id, contig, start, end)`, aligned
per gene with MAFFT L-INS-i, trimmed with trimAl `-gappyout`, and the
trimmed alignments are concatenated horizontally into `supermatrix.faa`
with a consistent leaf order across genes.  IQ-TREE then runs on the
supermatrix; SH-aLRT/UFBoot branch supports appear in that order in the
output Newick (`species_tree.treefile`).

### IQ-TREE run time

By default IQ-TREE selects the model with ModelFinder over the `--phylo-models`
matrices (LG, WAG, JTT, each with and without empirical frequencies and with
the +I, +G and FreeRate +R rate models, up to 132 models), then searches the
tree with 1000 ultrafast bootstrap and 1000 SH-aLRT replicates. ModelFinder is
the default because the best model depends on the clade and cannot be chosen
in advance.

Two options shorten test runs:

- `--phylo-model MODEL` passes `-m MODEL` and skips ModelFinder. The model
  ModelFinder chose is in `species_tree.iqtree` ("Best-fit model according to
  BIC"). IQ-TREE model syntax with parameters in braces (`LG+G4{0.7}`) is
  accepted; the model is checked at startup.
- `--phylo-fast` passes `--fast`: two starting trees and NNI moves only,
  similar to FastTree. IQ-TREE does not run ultrafast bootstrap with `--fast`,
  so `--phylo-bootstrap-reps` is not used and the branch supports are SH-aLRT
  only. The comparison report then labels every branch: the strong-support
  rule it uses to hide labels (SH-aLRT ≥ 80 and UFBoot ≥ 95) needs both.

Each alone saves little: with a fixed FreeRate model, optimizing its parameters
and the full search with bootstrap take most of the time, and with `--fast`,
ModelFinder still runs. Together they reduce a run to minutes. On a supermatrix
of 42 leaves and 357,935 columns with 16 threads:

| Options | Wall clock |
|---|---|
| default (ModelFinder, full search, UFBoot + SH-aLRT) | 98 min |
| `--phylo-model JTT+F+I+R5` | 76 min |
| `--phylo-fast` | 93 min |
| `--phylo-fast --phylo-model JTT+F+I+R5` | 2 min |

The command is recorded in `species_tree.cmd`. The comparison report reads it
to label the branch supports, and a tree is reused only when the recorded
command matches apart from paths, threads and memory.

## Rooting

The tree is rooted by `--phylo-outgroup`: `none` (unrooted, default),
`reference`, `auto` (most-divergent taxon — not biologically conclusive),
or a query assembly name.  When a polyploid leaf set shares one outgroup
name, all of its subgenome leaves are passed to IQ-TREE as a comma-joined
outgroup clade.

## Phylogeny-only outgroups

A distant taxon is often useful *only* to root the tree: it diverged too
far to align to the reference, so its composition, pairwise synteny, and
per-chromosome assignments are noise rather than signal.  Designate such
an assembly with `--phylo-outgroup-only NAME` (repeatable; each value may
be a comma-separated list).  A phylogeny-only outgroup:

- Runs a **minimal pipeline** — compleasm only.  No synteny, detection,
  classification, read depth, scaffolding, or per-assembly outputs are
  produced beyond its `compleasm/` directory.
- Is **excluded** from `comparison_summary.tsv`,
  `chromosome_completeness.tsv`, pairwise synteny, and the HTML report.
  Exclusion is structural — the assembly never enters the `results` list
  those outputs iterate.
- **Contributes leaves** to the species tree and **auto-roots** it (so a
  separate `--phylo-outgroup` is unnecessary; if both are given,
  `--phylo-outgroup-only` supersedes it).

Because the minimal path has no classifications, subgenome identity for a
phylogeny-only outgroup is read from its **own contig names** rather than
from reference assignment: contigs sharing an alpha suffix (chr1A / chr2A
→ `A`, chr1B → `B`) form one leaf per suffix
(`build_outgroup_only_leaves`).  A contig with no recognizable suffix —
the common case for a divergent outgroup — pools into a single leaf
labeled with the bare assembly name.  This differs from
`--phylo-outgroup NAME` on a *regular* assembly
(`build_outgroup_leaves`), which still runs the full pipeline and infers
subgenomes from ploidy and reference-assignment quality.

Requires multi-assembly mode and `--compleasm-lineage`; at least one
non-outgroup assembly must remain.
