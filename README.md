# dnadis

**Genome assembly post-processing tool for contig classification, homology assignment, and quality control** - a *de novo* assembly disambiguator

`dnadis` classifies contigs from a *de novo* genome assembly into biological categories (chromosomes, organelles, rDNA, cobionts, debris) using nucleotide or protein-anchored synteny with a reference, organelle/rDNA alignments, and taxonomic classification. Beyond classification, it evaluates assembly quality through BUSCO completeness scoring (via compleasm), syntenic block coverage, and alignment identity metrics, and produces rich interactive HTML reports for both individual assemblies and multi-assembly comparisons. Multi-assembly mode aggregates individual assessments for easy comparisons between various assemblies of the same individual, between different individuals of the same species, or even between multiple species.

## Features

- **Dual synteny modes**:
  - **Nucleotide mode** (default): Whole-genome nucleotide alignment (minimap2) for structural composition analysis
  - **Protein mode**: Protein-anchored synteny blocks (miniprot) for gene-level classification. Rearrangement calls need several genes in a row on another chromosome and do not separate homeologs
- **Chromosome assignment** with gate-based filtering to prevent spurious assignments
- **Subgenome resolution** for polyploid genomes with multiple chromosome sets
- **Organelle detection** (chloroplast/chrC, mitochondrion/chrM) via BLAST
- **rDNA contig identification** via BLAST against reference rDNA
- **rDNA consensus building and annotation** (optional) with structure-based sub-feature detection (18S, 5.8S, 25S, ITS1, ITS2) using Infernal/Rfam
- **Cobiont screening** via centrifuger taxonomic classification
- **Copy classes** for contigs that duplicate assembled chromosomes (haplotypic duplication, false duplication, extra copy), told apart by read depth and by the reads at the bases where the copies differ, with an INSDC role per contig and the sample's heterozygosity
- **Chimera flagging** for contigs with evidence from multiple chromosomes
- **Orientation determination** for chromosome-assigned contigs and chromosome fragments
- **Contig renaming** to reference-based names following the scheme `chr<ref>(_s<set>)?(_c<copy>)?(_p<piece>)?` for chromosome-scale contigs and `chr<ref>(_s<set>)?_f<frag>` for fragments — for example: `chr1A` (chromosome-scale, single copy), `chr1A_s1`/`chr1A_s2` (chromosome-scale, query subgenome sets 1 and 2), `chr1A_f1`/`chr1A_f2` (chromosome fragments by descending length), `chr1A_c1`/`chr1A_c2` (rare duplicate chromosome-scale copies), `chr1A_p1`/`chr1A_p2` (the two complete chromosomes of a fission), `chr1A_s2_f1` (fragment from set 2); non-chromosome contigs are named `contig_1`, `contig_2`, etc. by descending length (see [Contig Naming Scheme](#contig-naming-scheme))
- **BUSCO completeness evaluation** (optional) via compleasm, reported separately for chromosome-length contigs and all other contigs
- **Misjoin calls** (`dnadis assess`): contigs that join two reference chromosomes, or two copies of one, are tested against the other assemblies of the run and against reads; with `--break` they are split at the confirmed breaks
- **Reference-guided scaffolding** (`dnadis scaffold`) producing chromosome-scale pseudomolecules with AGP output (uses RagTag if available, otherwise built-in scaffolder), on the broken contigs where the assessment made breaks
- **Read depth analysis** (optional) with automated downsampling and caching
- **Multi-assembly mode**: analyze multiple assemblies concurrently against a shared reference via `--fofn` (file-of-filenames TSV) or `--assembly-dir` (directory scan)
- **Cross-assembly comparison reports**: interactive HTML tables (via gt) aggregating classification and BUSCO completeness results across all assemblies
- **Interactive HTML reports** per assembly with chromosome overview, classification summary, read depth, and cobiont table (enabled by default; requires rmarkdown + pandoc). Reports are self-contained by default (single portable file); use `--no-self-contained-html` for HTML + companion `_files/` directory (faster rendering)
- **Distributed SLURM execution** (optional) via executorlib: compute-intensive phases submitted as individual SLURM jobs with automatic resource estimation

## Contig Naming Scheme

Chromosome-assigned contigs are renamed using the pattern `chr<ref>(_s<set>)?(_c<copy>|_f<frag>)?`, where `<ref>` is the reference chromosome identifier (e.g., `1A`, `3B`). Non-chromosome contigs are named `contig_1`, `contig_2`, etc., ordered by descending length.

### Chromosome name suffixes

| Suffix | Meaning | Example |
|--------|---------|---------|
| _(none)_ | The only contig assigned to this reference chromosome, contigs of a chromosome that was not split into query subgenome sets, or an extra-copy fragment of a split chromosome (see `subgenome_basis`) | `chr1A` |
| `_s1`, `_s2`, … | Query subgenome set — the query assembly carries multiple homeologous copies that map to the same reference chromosome, resolved into distinct sets by identity clustering. Sets are numbered by descending identity to the reference (`_s1` is closest), and every set is numbered once a chromosome is split. | `chr1A_s1`, `chr1A_s2` |
| `_c1`, `_c2`, … | Multiple chromosome-scale copies that could not be resolved into distinct subgenomes — the copies align to the reference at nearly identical identity levels, so the GMM clustering cannot distinguish them. This typically arises when both haplotypes of a phased assembly are provided in a single query FASTA, or when the assembler produces near-identical duplicate copies. Ordered by descending alignment identity; `_c1` is always the highest-identity copy. See [Limitations](#limitations-and-expectations) for details. | `chr1A_c1`, `chr1A_c2` |
| `_f1`, `_f2`, … | Chromosome fragments (contigs that are not chromosome-scale), ordered by descending alignment identity to the reference | `chr1A_f1`, `chr1A_f2` |
| `_p1`, `_p2`, … | Pieces of a fission copy: one reference chromosome held by two or more contigs that each have telomeres at both ends and tile the reference (a `fission` call in `rearrangements.tsv`, `ref_piece` in `contig_summary.tsv`). Numbered in reference order; beside other copies of the chromosome the fission copy also takes a copy number | `chr1A_p1`, `chr1A_c2_p1` |

Suffixes compose left-to-right: set first, then copy, then piece (or fragment). For example, `chr1A_s2_f1` is the highest-identity fragment of chr1A from query set 2.

A contig is **chromosome-scale** when it has telomeres at both ends, when its length is at least 80% of the reference chromosome's, or when its syntenic coverage of the reference chromosome meets `--chr-scale-ref-coverage` (default: 0.70); `chromosome_scale_basis` in `contig_summary.tsv` records which. Only telomeres at both ends show that a contig is the whole chromosome: the length and coverage rules allow for a missing arm or end, and accommodate divergent references, where alignment coverage stays low. A telomere is called at a contig end when a telomere repeat array of at least `--telomere-min-bp` (default 200 bp) within `--telomere-window` (default 10 kb) of the end points out of the contig (C-rich strand at the start, G-rich strand at the end). An array pointing inward, as an assembly break inside an interstitial telomeric array leaves, is not a telomere. `telomere_5p_status`/`telomere_3p_status` in `contig_summary.tsv` record the call, including `not_terminal` for a telomere beginning more than `--telomere-max-offset` (default 1 kb) from the end: the sequence beyond it is usually an assembly tail (kb-long homopolymer runs, degenerate repeat variants, short unrelated sequence) that can be trimmed. Calls are made by [tidk](https://github.com/tolkit/telomeric-identifier) `ends` (≥ 0.5.0), which tolerates sequencing errors within the array, or, without tidk or with `--telomere-caller builtin`, by a built-in caller with the same rules that sums runs of `--telomere-min-repeats` (default 3) exact copies. The repeat unit is `--telomere-motif` (any rotation or strand); without it, tidk takes the most abundant repeat unit at the reference sequence ends and the assemblies are searched with it (TTTAGGG without tidk). When that unit is at fewer than half of the reference chromosome ends, as when the reference lacks telomeres and another end-enriched repeat wins, TTTAGGG and TTAGGG are tried too and the unit at the most ends is used, with a warning. Each assembly's own most abundant end repeat is found too, and used for that assembly (with a warning) when it gives more telomere ends than the reference's, as with a distant reference. If tidk fails, the built-in caller is used. `chrom_assigned` contigs on one reference chromosome are separate copies when their reference footprints overlap (at least half of the smaller footprint) and pieces of one copy when they tile it (`ref_copy`). The pieces of a split copy are named as fragments, except one piece with telomeres at both ends (the one with the largest reference footprint) if the copy has any; subgenome inference still counts the split copy as a copy. When two or more pieces have telomeres at both ends, pointing out of the contig, and their reference footprints tile the chromosome with little overlap, the copy is a fission: every such piece stays chromosome-scale and is named `_p1`, `_p2`, … (see `fission` in [docs/output_formats.md](docs/output_formats.md#rearrangementstsv)). The `_f` suffix therefore flags assembly fragmentation rather than short contigs of arbitrary origin.

**Scaffolded input.** A run of at least 10 N inside an input sequence is read as a scaffold gap. dnadis lists them in `*.gaps.bed` and counts them per contig (`n_gaps`, `gap_bp`). Chromosome-scale calls do not change: a scaffold with telomeres at both ends still spans the whole chromosome. In the per-chromosome contiguity states, though, **T2T** means one gap-free contig with telomeres at both ends (or a fission copy whose pieces are each that), and a telomere-to-telomere sequence with gaps is **gapped** (shown as "T2T with gaps"). Contig N50 is over the pieces between gaps; N50 is over the input sequences. Given the scaffolder's AGP (`--assembly-agp`) and its Hi-C BAM (`--hic`), the misjoin calls test every join of the scaffolds as well (see [Hi-C and AGP evidence](#finding-and-breaking-misjoins)).

Set labels (`_s1`, `_s2`, …) are inferred by clustering query contigs that all map to the same reference chromosome by sequence-identity similarity. Sets are numbered by descending cluster identity, so `_s1` is the set closest to the reference. The reference's own subgenome letter stays part of `<ref>`: `chr1A_s2` is the second query set matching reference chromosome 1A. A chromosome with a single contig keeps the bare reference name even when other chromosomes are split; its set membership is still recorded in `query_subgenome_grp`. Names from earlier dnadis versions used letters (`_B`, `_C`) for the second and later sets and left the first set unsuffixed.

The authoritative implementation is `dnadis/classification/classifier.py:generate_contig_names()`. See [Output Formats](docs/output_formats.md#contig_summarytsv) for the corresponding `contig` TSV column.

## Query Subgenome Segmentation

When multiple contigs from the query assembly map to the same reference chromosome — as is expected for polyploid genomes where two or more homeologous chromosome sets are present — `dnadis` automatically attempts to assign each contig to a distinct query subgenome. The result appears in the contig name as a set suffix (`_s1`, `_s2`, …) or, when segmentation is not possible, as a copy suffix (`_c1`, `_c2`, …).

### How it works

Subgenome assignment is based on the observation that homeologous chromosomes from different ancestral subgenomes typically align to the same reference chromosome at detectably different sequence identity levels. The tool clusters contigs using a 1-D Gaussian Mixture Model (GMM) fitted to alignment identities collected across all multi-copy reference chromosomes within each reference subgenome:

1. **Global identity clustering**: Alignment identities from all multi-copy reference chromosomes are pooled and fitted with a GMM. The number of components is selected by BIC (Bayesian Information Criterion). Fitting across multiple chromosomes simultaneously provides more signal than fitting each chromosome independently.
2. **Paired validation**: For chromosomes with _k_ copies, each copy should land in a different cluster. Contigs count as copies only when their alignments overlap on the reference (at least half of the smaller footprint); contigs that tile different parts of a reference chromosome are pieces of one copy and do not count. The model is accepted if at least 70% of testable chromosomes satisfy this pairing requirement and, in nucleotide mode, adjacent clusters are separated: Ashman's D = √2·|μ₁ − μ₂| / √(σ₁² + σ₂²) ≥ 3. Below that the two components can be one skewed distribution, as when a single genome is assembled with leftover haplotigs or repeat-rich pieces beside each chromosome, and paired validation alone would cut it in two. Protein mode has no separation test: its score (identity × aligned fraction of the contig) depends on how much of each contig aligns, so genuine sets overlap more there (D 1.3–6.2 on test assemblies), and paired validation alone has not split a single genome on it. Cluster widths below 0.002 count as 0.002 in D, so a component fitted to a few identical scores does not look separated from its neighbour. If BIC initially selects a model that fails either test, the tool attempts rescue by testing alternative component counts. With three sets of which two are closer than that, the rescue keeps two sets: the close pair becomes one set, and each chromosome's two copies in it are numbered copies of that set (`chr1A_s1_c1`, `chr1A_s1_c2`).
3. **Per-chromosome assignment**: Once global cluster means are established, each chromosome-scale contig is assigned to the nearest cluster. Chromosomes where all copies land in the same cluster despite rescue attempts are rank-assigned by identity (highest identity = set `s1`).
4. **Fragment assignment**: A fragment cannot be a second, non-identical piece of a chromosome-scale copy that already spans its reference region, so the sets of copies covering that region are ruled out. If one set remains, the fragment joins it. This places the pieces of a homeolog that is assembled only as fragments, and fragments that fill a reference gap in one copy. If no set remains, the fragment is an extra copy of the region (for example a collapsed duplicate, a divergent haplotig or a segmental duplication). It gets no set suffix (`chr1A_f1`) and is left out of scaffolding and the phylogeny set leaves. Otherwise the fragment joins the nearest cluster among the remaining sets. The cluster score (gap-compressed identity over the contig's alignments in nucleotide mode; identity × aligned fraction of the contig in protein mode, which runs higher for short, gene-rich contigs) is noisier for short contigs, so it is used only when the reference footprints do not decide. The `subgenome_basis` column of `contig_summary.tsv` records which rule applied.

No user configuration is required. The feature runs automatically whenever multiple contigs map to the same reference chromosome.

### Given contig sets (`--contig-sets`)

Copies that align to the reference at nearly the same identity do not separate by clustering: two lineages of one subgenome against a reference with one copy per subgenome, or both haplotypes of one line in one FASTA. They are then copies of one set (`_c1`, `_c2`, or fragments of one set), and scaffolding would order the pieces of every copy into one pseudomolecule. `--contig-sets` gives the sets instead of inferring them:

- `--contig-sets FILE`: a TSV of contig name and set label, one contig per line. A header line naming `contig` and `set` columns selects those columns, so a wider table works too; otherwise the first two columns are read. Lines starting with `#` are skipped, and a contig whose label is empty, `.`, `NA`, `none` or `unassigned` (any case) is in no set.
- `--contig-sets haplotypes`: the haplotypes of the contig names (`--haplotype-pattern`, hifiasm `h1tg…`/`h2tg…` by default; two or more haplotypes each holding ≥ 10% of the bp), labeled `h1`, `h2`, …. Use it for both haplotypes of one line; lineage sets that cut across haplotypes need a file.

A bare value applies to every assembly; `NAME=FILE` or `NAME=haplotypes` to one (repeatable). Names are those of the input FASTA; `dnadis scaffold` carries them through the break AGP to the pieces of a broken contig, and a sequence made of contigs of two sets is in none. With fewer than two sets on the assembly's sequences, the option is ignored (warning). With sets:

- The sets replace subgenome inference (`subgenome_basis` `contig_set`; `contig_set` in `contig_summary.tsv` holds the label). Sets are numbered per reference subgenome, in the order of the file (of first appearance) or of the haplotype labels, the sets whose chromosome contigs lie on at least half of that subgenome's reference chromosomes first (whether or not any contig is chromosome-scale, so a broken or fragmented set counts). Where two or more sets lie on that half, every set is `_s1`, `_s2`, …; otherwise set 1 stays unsuffixed and any other set keeps its `_s<k>`, so a few contigs of another set assigned to homeologs do not rename the set the subgenome holds.
- Copies form within a set (`ref_copy`): pieces of two sets that tile a reference chromosome are two copies, not one split copy.
- A contig is a copy of own-assembly sequence only within its set: chromosome debris (phase 6), the copy classes and `redundancy_*` columns (phase 12), and the fragment rule that moves a fragment contained in a longer contig's reference footprint to `chrom_debris` compare it with the chromosome contigs of its own set, since the other sets hold a copy of every region. A contig in no set, or in a set that holds no chromosome contig, is compared with all of them. A fragment whose reference region a copy of its own set covers is an `extra_copy` (kept out of scaffolds, as in inference).
- Scaffolds are built per set (see [Scaffolding options](#scaffolding-options)), and the misjoin calls use the sets as sister units.
- Chromosome contigs of no set get no set (`subgenome_basis` `no_contig_set`), are not joined in scaffolds and are left out of the species-tree set leaves.

The option changes `dnadis assess` as well as `dnadis scaffold` (copy grouping, names, copy classes, per-subgenome FASTAs, species-tree leaves, misjoin sister units). Give it to `assess`: `scaffold` takes it from the run record.

**When to give sets.** Sets are for one FASTA that holds more than one copy of each chromosome by design, where the reference cannot tell the copies apart:

- Both haplotypes of one line in one FASTA (a phased diploid kept as one file, or haplotypes joined before Hi-C scaffolding), with haplotype names on the contigs: `--contig-sets haplotypes`. Each haplotype gets its own chromosome set, and a fragment of one haplotype is tested as a copy only against chromosomes of its own haplotype; without sets, a fragment lying within the other haplotype's chromosome on the reference is taken for a copy of it and leaves `chrs`.
- Two lineages of one subgenome against a reference with one copy of it (a hybrid of two related lines of one subgenome): a set table from whatever assigned the lineages (k-mer subgenome assignment, Hi-C phasing, a curated list). Lineage sets cut across haplotype names, so `haplotypes` does not give them.
- Copies that subgenome inference lumps (`_c1`/`_c2` where you know the grouping from other evidence), in a polyploid too.

**When not to.**

- One copy per chromosome (haploid, collapsed or purged primary assemblies): there is one set, and the option is ignored.
- A polyploid whose subgenomes inference already separates: sets only replace the inferred grouping.
- Purged assemblies that keep haplotype names (`h1tg`/`h2tg`) with each region once: the names do not describe two whole haplotypes, so `haplotypes` splits one mosaic set into two partial ones, and duplicates in different sets are never compared with each other.
- Haplotypes in separate FASTA files: run them as separate assemblies (`--fofn`), which needs no sets (see the recommended workflow below).
- Sets you are not confident of, or a table that leaves many chromosome contigs out: a contig in the wrong set escapes the copy tests against its real partner, and a chromosome contig of no set has no subgenome group, is scaffolded alone and is left out of the species tree.

The per-haplotype read alignment still follows contig names (`--haplotype-pattern`), not the sets.

### Limitations and expectations

**Identity divergence requirement**: The method relies on a detectable difference in alignment identity between subgenomes. Separation is validated by per-chromosome pairing consistency (each chromosome's copies should land in different clusters) and, in nucleotide mode, by Ashman's D, which scales the gap between cluster means by the cluster widths rather than using a fixed identity threshold. Small identity gaps are detected when each set is tight and the pattern is consistent across chromosomes. Subgenomes that are nearly equidistant from the reference (e.g., two closely related diploid progenitors) may not produce a consistent pairing signal, and contigs will be labeled `_c1`/`_c2` instead.

**Nucleotide mode with divergent references**: In nucleotide mode (`--synteny-mode nucleotide`, the default) using a cross-species reference at ~60% identity, alignment coverage is lower and identity estimates are noisier than in within-species comparisons. Subgenome segmentation is less reliable in this setting; protein mode (`--synteny-mode protein`) is generally more robust for distantly related references.

**Haplotype-collapsed assemblies**: Assemblers that produce a single primary assembly (e.g., in primary/alternate mode) collapse both haplotypes of each chromosome into one contig. There is nothing to segment — the tool correctly reports a single copy with no subgenome suffix. This is expected behavior.

**Haplotype-phased assemblies**: Assemblers like hifiasm (Hi-C mode) produce separate FASTA files per haplotype (e.g., `h1tg`/`h2tg` contigs). If both haplotypes are combined into a single query FASTA, they typically align to the reference at nearly identical identity levels and may not be separable by the GMM. The tool will label them `_c1`/`_c2` (unsegmented copies) rather than `_s1`/`_s2` (distinct subgenome sets). This is the correct outcome: the two copies represent haplotypes of the same subgenome, not distinct homeologous subgenomes. Inference reads only alignment identity to the reference, not assembler name conventions, so the resulting `_c1`/`_c2` ordering may not correspond to the assembler's `h1`/`h2` labels; `--contig-sets haplotypes` takes the sets from those names instead (above).

**Recommended workflow for phased assemblies**: Rather than combining haplotypes into a single FASTA, run each haplotype as a separate assembly using `--fofn` or `--assembly-dir`. Each haplotype gets clean chromosome names without `_c` suffixes, and the multi-assembly comparison report shows how the haplotypes differ. When one FASTA must hold them (or lineage sets of one assembly), give the sets with `--contig-sets` rather than splitting the FASTA: every read then aligns to its own copy, so depth, the copy classes and the read evidence of misjoin calls stay right.

**Autopolyploids**: Autopolyploid genomes (e.g., autotetraploids) carry multiple chromosome sets derived from the same ancestral species. Unlike allopolyploids, the subgenomes have identical evolutionary distance from the reference, so identity-based clustering cannot distinguish them. These will also be labeled `_c1`/`_c2`.

**Minimum data requirement**: Clustering requires at least 4 multi-copy reference chromosomes to attempt model fitting, and at least 3 chromosomes with _k_ overlapping copies for paired validation. Assemblies with very few assigned chromosomes may not trigger subgenome segmentation.

**Most effective use case**: Subgenome segmentation is most informative for allopolyploids, where the query carries two or more homeologous chromosome sets derived from different ancestral species, each at a distinct evolutionary distance from the reference. In these cases, the identity gap between subgenomes is driven by real evolutionary divergence and is usually large enough for reliable clustering.

## Installation

### Dependencies
[![CI](https://github.com/eernst/dnadis/actions/workflows/ci.yml/badge.svg)](https://github.com/eernst/dnadis/actions/workflows/ci.yml)

**Required:**
- Python 3.11+
- [intervaltree](https://github.com/chaimleib/intervaltree) - efficient overlap detection
- [miniprot](https://github.com/lh3/miniprot) - protein-to-genome alignment
- [gffread](https://github.com/gpertea/gffread) - GFF3/FASTA processing
- [BLAST+](https://blast.ncbi.nlm.nih.gov/) ≥ 2.10 (for `-mt_mode`) - organelle/rDNA detection

**Optional:**
- [minimap2](https://github.com/lh3/minimap2) or [mm2plus](https://github.com/lh3/mm2plus) - nucleotide synteny QA and read mapping for depth analysis
- [samtools](https://github.com/samtools/samtools) - BAM/CRAM handling for depth analysis; `bgzip` (htslib) decompresses BGZF reads in parallel
- [mosdepth](https://github.com/brentp/mosdepth) - window depth from the sorted BAM
- [isa-l](https://github.com/intel/isa-l) (`igzip`) or [pigz](https://zlib.net/pigz/) - faster decompression of non-BGZF gzipped reads (optional; `gzip` otherwise)
- [tidk](https://github.com/tolkit/telomeric-identifier) ≥ 0.5.0 - telomere calls (`tidk ends`) and finding the telomere repeat from the reference sequence ends; without it, a built-in caller with the same rules is used and `--telomere-motif` defaults to TTTAGGG
- [centrifuger](https://github.com/mourisl/centrifuger) - cobiont detection
- [taxonkit](https://github.com/shenwei356/taxonkit) + NCBI taxonomy database - taxonomic lineage for cobiont table (see below)
- [RagTag](https://github.com/malonge/RagTag) - improved reference-guided scaffolding (for `dnadis scaffold`; built-in scaffolder used as fallback)
- [executorlib](https://github.com/pyiron/executorlib) + [pysqa](https://github.com/pyiron/pysqa) + [h5py](https://github.com/h5py/h5py) - distributed SLURM job submission (required for `--cluster`; pysqa and h5py are optional executorlib dependencies not pulled in by default)
- [infernal](http://eddylab.org/infernal/) - structure-based rRNA annotation with Rfam covariance models (for rDNA consensus building; enabled by default, skip with `--skip-rdna-consensus`; bundled Rfam database)
- [cd-hit](https://github.com/weizhongli/cdhit) - sequence clustering for rDNA consensus building (provides `cd-hit-est`; for rDNA consensus; enabled by default, skip with `--skip-rdna-consensus`; falls back to a BLAST-based representative when absent)
- [compleasm](https://github.com/huangnengCSU/compleasm) - BUSCO completeness evaluation (requires `--compleasm-lineage`; install in a **separate conda environment** due to dependency conflicts — see below)
- [MAFFT](https://mafft.cbrc.jp/alignment/software/), [trimAl](https://github.com/inab/trimal), [IQ-TREE](http://www.iqtree.org/) - per-gene protein alignment, trimming, and maximum-likelihood tree inference for the cross-assembly species tree (multi-assembly mode with `--compleasm-lineage`; skip with `--skip-phylogeny`)
- R [ggtree](https://bioconductor.org/packages/ggtree/) (+ [ape](https://cran.r-project.org/package=ape)) - species-tree visualization in the comparison report (falls back to a Newick-path note if absent)
- R with ggplot2 (≥ 3.5), dplyr, readr, stringr, tibble, tidyr, patchwork, ggnewscale, pacman - visualization (enabled by default; skip with `--skip-plot`)
- rmarkdown + pandoc - unified HTML report generation (enabled by default; skip with `--skip-plot`)

### Conda environment

An `environment.yml` is provided for the full installation:

```bash
conda env create -f environment.yml
conda activate dnadis
```

Alternatively, create the environment manually:

**Minimal** — core classification pipeline with interactive HTML reports:

```bash
conda create -n dnadis -c conda-forge -c bioconda \
    python=3.14 intervaltree \
    miniprot gffread blast mm2plus 'tidk>=0.5.0' \
    r-base 'r-ggplot2>=3.5' r-dplyr r-readr r-stringr r-tibble r-tidyr \
    r-patchwork r-ggnewscale r-pacman r-ggiraph r-htmlwidgets r-scales \
    r-gt r-gtextras r-svglite r-xml2 r-rmarkdown r-ggridges \
    r-colorspace r-ggokabeito r-ggrepel r-showtext r-sysfonts \
    r-systemfonts freetype libxml2 xz pandoc
conda activate dnadis
```

**Full** — all features including reports, cobiont screening, read depth, rDNA annotation, reference-guided scaffolding, SLURM distribution, and taxonomic lineage:

```bash
conda create -n dnadis -c conda-forge -c bioconda \
    python=3.14 intervaltree \
    miniprot gffread blast mm2plus 'tidk>=0.5.0' \
    ragtag \
    mafft trimal iqtree \
    samtools mosdepth isa-l \
    centrifuger taxonkit infernal cd-hit \
    executorlib pysqa h5py \
    r-base 'r-ggplot2>=3.5' r-dplyr r-readr r-stringr r-tibble r-tidyr \
    r-patchwork r-ggnewscale r-pacman r-ggiraph r-htmlwidgets r-scales \
    r-gt r-gtextras r-svglite r-xml2 r-rmarkdown r-ggridges \
    r-colorspace r-ggokabeito r-ggrepel r-showtext r-sysfonts \
    r-systemfonts bioconductor-ggtree freetype libxml2 xz pandoc
conda activate dnadis
```

**Compleasm** (BUSCO completeness evaluation) — must be in a **separate conda environment** due to dependency conflicts (dendropy version clash):

```bash
conda create -n compleasm -c bioconda -c conda-forge compleasm
```

The pipeline auto-detects the `compleasm` conda environment, or you can pass `--compleasm-path /path/to/compleasm` explicitly. Use `--compleasm-lineage <lineage>` (e.g., `embryophyta`, `liliopsida`, `eukaryota`) to enable BUSCO evaluation.

**Taxonkit** — for full taxonomic lineage (Domain → Family → Genus → Species) in the cobiont table, download the NCBI taxonomy database after installing taxonkit:

```bash
taxonkit download --data-dir ~/.taxonkit
```

Without taxonkit or the database, cobiont tables show species names only.

### Development

To run the test suite:
```bash
conda install -n dnadis -c conda-forge pytest pytest-cov
conda run -n dnadis pytest -q
```

Latest tested conda package versions (CI):
<!-- conda-versions-start -->
- python: 3.14.10
- miniprot: 0.18
- gffread: 0.12.9
- blast: 2.17.0
- mm2plus: 1.3
- ragtag: 2.1.0
- centrifuger: 1.1.4
<!-- conda-versions-end -->

## Quick Start

```bash
./dnadis.py assess \
    -r reference.fasta \
    -q assembly.fasta \
    -o output/ \
    --ref-gff3 reference.gff3
```

To scaffold the assessed assembly afterwards: `./dnadis.py scaffold output/` (see [Scaffolding options](#scaffolding-options)).

## Usage

### Commands

| Command | Description |
|---------|-------------|
| `dnadis assess` | Classify the contigs of one or more assemblies against a reference, then call misjoins (and with `--break` split the contigs at the confirmed ones). Takes every pipeline option below except the scaffolding ones (`--scaffold`, `--scaffold-gap-size`, `--scaffold-rdna-contigs`). Writes the run record `RESULTS/dnadis_run.json` |
| `dnadis scaffold RESULTS` | Scaffold the assemblies of an `assess` results folder, in `RESULTS/scaffold/` (see [Scaffolding options](#scaffolding-options)) |
| `dnadis misjoin identify` / `break` | Call misjoins in a results folder; split contigs at the calls (see [Finding and breaking misjoins](#finding-and-breaking-misjoins)) |
| `dnadis cleanup RESULTS` | Remove bulky intermediates (see [Cleaning up after a run](#cleaning-up-after-a-run)) |

Running `dnadis` without a subcommand (`./dnadis.py -r reference.fasta -q assembly.fasta -o output/`) still works with the same options, including `--scaffold`, and logs a deprecation warning: it will be removed. Use `dnadis assess` and `dnadis scaffold` instead. Examples below use `./dnadis.py assess`; `./dnadis.py assess --help` lists its options.

### Required arguments

For `dnadis assess` (and the bare command); `dnadis scaffold` takes them from the run record.

| Argument | Description |
|----------|-------------|
| `-r, --ref` | Reference genome FASTA (can be gzipped) |
| `-q, --query` | Query assembly FASTA to classify (single-assembly mode) |
| `-o, --output-dir` | Output directory (reference/ and per-assembly subdirectories created inside) |
| `--ref-gff3` | Reference GFF3 with protein-coding gene annotations. Required for `--synteny-mode protein`. |

### Multi-assembly mode

`-q/--query` is for single-assembly mode. To process multiple assemblies against the same reference, use one of:

| Argument | Description |
|----------|-------------|
| `--fofn` | Tab-separated file-of-filenames with column `path` and optional columns `name` and `reads`. The header row is optional — without a header, columns are read positionally as `path`, `name`, `reads`. One assembly per row. |
| `--assembly-dir` | Directory to scan for FASTA files (`.fasta`, `.fa`, `.fna`, `.fasta.gz`, `.fa.gz`, `.fna.gz`). Assembly names are derived from filenames. |
| `--skip-misjoin` | `dnadis assess` only: skip the misjoin calls, which include the verdicts for fusion calls in `rearrangements.tsv` (see [Finding and breaking misjoins](#finding-and-breaking-misjoins)). `--skip-fusion-misjoin-check` is the old name of this option in `assess`; in `dnadis scaffold` and the bare command it skips the fusion-only check against the other assemblies (`dnadis scaffold` also skips it after `assess --skip-misjoin`, which the run record carries; `--no-skip-fusion-misjoin-check` runs it anyway). |
| `--assembly-name` | Override the assembly name for the single-assembly (`-q`) case (default: derived from query filename stem). |

`--fofn` and `--assembly-dir` are mutually exclusive and cannot be combined with `-q`. When ≥2 assemblies complete, cross-assembly comparison outputs (summary TSV, chromosome completeness TSV, and an interactive comparison HTML report) are written to the top-level output directory (see [Multi-assembly outputs](#multi-assembly-outputs)).

#### Sister-assembly anchoring

Contigs with few reference anchors, such as transposon-dense sequence that the reference lacks or has diverged from, may be assigned to the wrong chromosome or not at all. With `--sister-anchoring`, a second pass aligns them to the confidently assigned contigs of the other assemblies in the run ("sisters"), which vote for the chromosome. Assemblies whose assignments change are rerun with the sister assignments applied. Off by default.

A call needs at least `--sister-min-votes` agreeing sisters making up `--sister-min-agree` of the votes, including the sister most similar to the contig. When the contig has reference evidence, the call must share a chromosome number with one of the chromosomes that evidence supports (the subgenome may differ); otherwise the reference result is kept and the conflict is reported. This keeps structural variants shared by the sisters, but absent from the assembly being placed, from moving its contigs. Sisters do not promote a contig that is a second copy of sequence in its own assembly's chromosome contigs: one that aligns over at least half its length to one of them (the `redundancy_*` columns) either at ≥ 99.9% identity, or at ≥ 98% with the contig and the matched region both at ≤ 0.75 of the chromosomal read depth (a haplotig; needs `--reads`). A sister call gives the chromosome but not the position on it, so when scaffolding (`dnadis scaffold`) sister-placed contigs are not joined to other contigs; each is written as its own sequence in `chrs.scaffolds`, oriented by the sisters.

| Argument | Default | Description |
|----------|---------|-------------|
| `--sister-anchoring` | off | Run the second pass (multi-assembly mode only) |
| `--sister-min-len` | 100000 | Minimum contig length to revisit |
| `--sister-max-ref-frac` | 0.25 | Revisit contigs with less than this fraction aligned to the reference; chromosome contigs at or above it are anchors |
| `--sister-min-identity` | 0.98 | Minimum gap-compressed identity of a sister alignment |
| `--sister-min-aln` | 10000 | Minimum sister alignment block length (bp) |
| `--sister-min-cov` | 0.20 | Fraction of the contig a sister's alignments must cover for it to vote |
| `--sister-min-agree` | 0.75 | Fraction of voting sisters that must agree |
| `--sister-min-votes` | 2 | Number of agreeing sisters required |
| `--sister-min-ref-bp` | 10000 | Chained reference alignment (bp) that makes a chromosome a reference candidate for the contig |

Gap-compressed identity (minimap2 `de`) is used because accessions differ by insertions, such as transposon insertion polymorphisms, which lower BLAST-style identity even where the shared sequence is nearly identical.

### Common options

| Argument | Description | Default |
|----------|-------------|---------|
| `-t, --threads` | Number of threads | 8 |
| `--skip-plot` | Skip unified HTML report generation | off |
| `--no-self-contained-html` | Produce non-self-contained HTML reports (HTML + companion `_files/` directory). Faster rendering and smaller files. Default: self-contained (all resources embedded in a single portable file). | off |
| `-v, --verbose` | Enable verbose (DEBUG level) logging | off |
| `--quiet` | Suppress INFO messages (only warnings and errors) | off |
| `--log-file` | Write logs to file (in addition to stderr) | none |
| `--config` | Load configuration from TOML file (CLI args override) | none |
| `--dump-config` | Print TOML config template and exit (`dnadis assess --dump-config` and `dnadis scaffold --dump-config` print the keys of that command) | off |
| `-C, --chr-like-minlen` | Min contig length for chromosome classification | 25% of smallest nuclear ref chromosome |
| `--add-subgenome-suffix` | Suffix for non-polyploid references (e.g., 'A') | none |

### Classification references

| Argument | Description |
|----------|-------------|
| `--chrC-ref` | Chloroplast reference FASTA; every sequence in it is used, replacing those found in `--ref` (default: organelle sequences in `--ref`, see [Organelle references](#organelle-references)) |
| `--chrM-ref` | Mitochondrion reference FASTA; as `--chrC-ref` |
| `--rdna-ref` | rDNA reference FASTA, or a bundled 45S unit: `arabidopsis` (default) or `human` (see [rDNA references](#rdna-references)); a FASTA needs Infernal or `--rdna-ref-features` unless `--skip-rdna-consensus` |
| `--rdna-unit-range` | Length range of the whole rDNA repeat unit in bp, `MIN-MAX` (default: the bundled reference's, 5000-25000 for a FASTA) |
| `--skip-rdna-consensus` | Skip building consensus 45S rDNA and annotating rDNA loci (enabled by default) |
| `--centrifuger-idx` | Centrifuger index prefix for cobiont screening |

### Read depth analysis

| Argument | Description | Default |
|----------|-------------|---------|
| `--reads` | Reads for depth analysis (FASTQ/BAM/CRAM). Auto-detects format. | none |
| `--reads-type` | Read type: `lrhq`, `r9`, or `sr` | lrhq |
| `--skip-depth` | Skip depth analysis even if `--reads` provided | off |
| `--depth-window-size` | Window size for depth | 1000 |
| `--depth-fast-chaining` / `--no-depth-fast-chaining` | With `lrhq` reads, align with `-x lr:hqae --rmq=no -U50,200` (2–2.75× less mapping CPU in maize), or with `-x lr:hqae` unchanged | on |
| `--depth-target-coverage` | Sample reads to this coverage of the assembly while streaming them to the mapper (0: all reads) | 0 |
| `--depth-sampling` | `bernoulli` (each read with a fixed probability) or `head` (reads from the start of the file) | bernoulli |
| `--keep-depth-bam` / `--no-keep-depth-bam` | Keep the read alignments after depth analysis (the per-haplotype one too): the misjoin calls read them and `dnadis scaffold` reuses them | on in `assess` and `scaffold`; off in the bare command |
| `--haplotype-alignment` | `auto`: for an assembly holding both haplotypes in one FASTA whose reads split between them (under half at MAPQ ≥ 20), also align the reads to each haplotype separately (read evidence for misjoin calls and heterozygosity); `on`: required; `off`: never | auto |
| `--haplotype-pattern` | Regex on contig names whose one capture group is the haplotype | `^h(\d+)tg` (hifiasm) |

The `--reads` option accepts:
- FASTQ files (`.fq`, `.fastq`, `.fq.gz`, `.fastq.gz`)
- Unaligned BAM/CRAM files (will be aligned with minimap2)
- Pre-aligned BAM/CRAM files (used directly)

Read type to mapper settings:
- `lrhq` (PacBio HiFi, ONT R10; high-quality long reads with error rate < 1%) → `-x lr:hqae --rmq=no -U50,200` (`-x lr:hqae` with `--no-depth-fast-chaining`)
- `r9` → `-x map-ont` (ONT R9 reads, standard accuracy)
- `sr` → `-x sr` (Illumina short reads)

**Depth**: reads are aligned (`-a`), sorted, and mosdepth computes window depth (`read_depth/depth.regions.bed.gz`); the BAM is kept with `--keep-depth-bam` (read evidence for the misjoin calls). Depth from chaining-only mapping (PAF, no base-level alignment or sort) was benchmarked and not adopted: on a maize assembly it matched on chromosomes but was off by −20% to +50% (10th–90th percentile) on repeat-rich unplaced scaffolds.

**Collapsed copies**: an assembler can treat two copies of a chromosome a percent or so apart (homeologs, or the haplotypes of a heterozygous lineage) as alleles and keep one of them in the primary contigs, which then carries the reads of both. Read depth shows it: `depth_ratio` divides each contig's median depth by single-copy depth, the lowest group of chromosome-scale contig depths (holding at least a quarter of their sequence; all chromosome contigs when none is chromosome-scale; sex chromosomes left out), so chromosomes assembled once stay at ~1× and collapsed ones are at ~2×. `collapsed_bp` gives each contig's sequence at ≥ 1.5× single-copy depth (10 kb bins), and a chromosome copy with at least half its length there is counted in `n_collapsed` (`chromosome_completeness.tsv`) and marked `+Nc` in the reports; the run log names the chromosomes with collapsed copies. `collapsed_bp` is computed from the mosdepth window file (`read_depth/depth.regions.bed.gz`) and stays empty without it, as does `n_collapsed`. Sequence at that depth without a collapsed copy (repeats, or stretches of every chromosome where two haplotypes are identical and both map to one) counts in `collapsed_bp` only. The haplotype assemblies (hifiasm `hap1`/`hap2`) of such a sample may hold the copies separately.

**Faster alignment**: in maize, lr:hqae spends most of its CPU chaining through high-copy minimizers, not on base-level alignment. By default (`--depth-fast-chaining`) alignment uses plain DP chaining and a lower occurrence cap (`--rmq=no -U50,200`); `--no-depth-fast-chaining` keeps lr:hqae as is. Compared with lr:hqae on the same reads, mapping CPU was 2–2.75× lower, per-contig depth matched within 1.2%, and the BAM kept 93–98% of the clipped-read sites the fusion misjoin check uses (~25% fewer supplementary alignments). Read depth on all reads of a 2.4 Gb maize assembly (46× ONT) went from 3 h 18 min to ~1 h 32 min on 32 threads. See `benchmarks/read_depth/README.md`.

**Read sampling**: reads are read once and streamed to the mapper (BGZF with `bgzip -@`, other gzip with `igzip`/`pigz`/`gzip`, BAM/CRAM with `samtools fastq`); nothing is written to disk. With `--depth-target-coverage` (e.g. 20), only enough reads for that coverage of the assembly are mapped. `--depth-sampling bernoulli` (default) keeps each read with probability target bases ÷ estimated total bases (from the first 5,000 reads' bases per file byte times the file size; seeded, so reruns pick the same reads) and reads the whole file; decompression runs alongside the mapper and adds little wall time. `head` takes reads from the start of the file and stops reading there. It is only safe when file order is unrelated to anything that changes depth: a file joining several runs or plants is in run order, and on a merged maize ONT file the first reads put unplaced scaffolds at ~30% lower depth than the whole set. It is wrong for reads in genome order: a BAM/CRAM declaring `SO:coordinate` is sampled with `bernoulli` instead, and a head sample that covers under half of the contigs ≥ 1 Mb is redone with `bernoulli`. Sampling trades accuracy for time: at 15–25× a few `target_depth_ratio` values near 0.75 cross it compared with all reads. Depth columns reflect the sampled coverage; `depth_ratio` and `target_depth_ratio` are relative and do not depend on it. Pre-aligned BAM/CRAM files are used as they are. Default: 0 (all reads).

**Both haplotypes in one FASTA**: reads aligned to an assembly that holds the contigs of both haplotypes (hifiasm `h1tg…`/`h2tg…` joined into one file) split between the two haplotypes, and where the haplotypes are nearly identical they align with MAPQ 0. Depth is right there (each read lands on one haplotype, so each is at single-copy depth), but the reads say nothing about joins (no read counts at MAPQ ≥ 20, so every misjoin read rule is silent) and they split by haplotype at heterozygous sites. When the contig names (`--haplotype-pattern`; the pattern's capture group is the haplotype) give two or more haplotypes, each with at least 10% of the bp, the depth step measures how the reads place: the share of primary alignments at MAPQ ≥ 20 among reads starting in five 10 kb windows on each of the 40 largest haplotype contigs (`read_depth/haplotype_split.json`). Names alone do not decide it: an assembly that kept one copy of each region (duplicates purged from both haplotypes) carries both haplotypes' names, but its reads place. When under half place at MAPQ ≥ 20, the depth step also aligns the reads to each haplotype's contigs separately, with the same mapper settings and the same sampled reads, and merges the alignments (`read_depth/aligned_reads.haplotypes.sorted.bam`: every contig, each read once per haplotype). Contigs that match no haplotype are aligned with each haplotype, and their reads kept from the first. Each haplotype is another pass over the reads (about three times the alignment time for two haplotypes). Depth, the copy classes and the copy read test stay on the alignment to the whole assembly, whose reads land on one copy; the misjoin read evidence (the calls of `assess`, and `misjoin identify`, which finds the alignment in the results folder) and heterozygosity use the per-haplotype one. Heterozygosity is then counted on the haplotype with the most `chrom_assigned` bp, in windows at single-copy depth in the whole-assembly alignment (regions both haplotypes hold), where that haplotype gets the reads of both. Without the per-haplotype alignment (`--haplotype-alignment off`; under `auto`, reads that place, or MAPQ not measured: no alignment left from a run before the measure) such an assembly gets no heterozygosity estimate, with a warning: where both haplotypes are assembled, each haplotype's reads land on their own copy whatever their MAPQ, so the alignment to the whole assembly undercounts heterozygous sites. `--haplotype-alignment on` aligns per haplotype whatever the MAPQ. `--keep-depth-bam` keeps both alignments.

**Depth caching**: Alignment and depth results are cached and automatically reused on subsequent runs if inputs and depth settings match. `--keep-depth-bam` retains the aligned BAM file after depth calculation (default in `assess` and `scaffold`; the bare command deletes it, once the copy read test and the heterozygosity estimate have read it, unless the option is given). The cache record holds the assembly file's size and a digest of its first and last MiB (`assembly_fingerprint`), so an assembly file overwritten in place does not reuse an earlier alignment; records written before it serve on the assembly path alone. Cached depth results are reused after the BAM is deleted, with the read test results cached beside them; a depth cache from a dnadis version without the read test, whose BAM was deleted, realigns the reads once.

### Synteny mode selection

| Argument | Description | Default |
|----------|-------------|---------|
| `--synteny-mode` | Synteny evidence source: `protein` (miniprot) or `nucleotide` (minimap2) | nucleotide |

**Nucleotide mode** (default): Uses minimap2 whole-genome nucleotide alignment with permissive chaining for chromosome-scale structural composition analysis. Creates megabase-scale synteny blocks by chaining through repetitive regions. Suitable for both within-species and cross-species comparisons. Ideal for identifying structural features like chromosomal fusions, homeologous recombination, or introgression events.

**Protein mode**: Uses miniprot protein-anchored synteny. Requires `--ref-gff3`. Ideal for detecting conserved gene content across distantly related species. Rearrangement calls need several genes in a row on another chromosome (a few hundred kb where genes lie ~20 kb apart). A protein aligns about equally well to both homeologs, so translocation and fusion calls with a homeolog partner are `low`. Small translocations and homeologous exchanges need nucleotide mode.

### Pipeline toggles

| Argument | Description |
|----------|-------------|
| `--skip-organelles` | Skip organelle detection |
| `--skip-rdna` | Skip rDNA detection |
| `--gc-satellite-mask` / `--no-gc-satellite-mask` | Leave satellite arrays (maize knobs, centromeric arrays; tandem repeats found from 15-mer repetition in 10 kb windows) out of the GC behind `gc_deviation` and the GC baselines, on the query and the reference; `gc_content` stays whole-contig (on by default) |
| `--skip-cobionts` | Skip cobiont detection |

### BUSCO completeness options

| Argument | Description | Default |
|----------|-------------|---------|
| `--compleasm-lineage` | BUSCO lineage for compleasm evaluation (e.g., `eukaryota`, `viridiplantae`, `embryophyta`). Required for compleasm to run. | none |
| `--compleasm-library` | Path to pre-downloaded compleasm lineage files (avoids runtime download) | auto-download |
| `--compleasm-path` | Path to compleasm executable. If unset, auto-detects from a `compleasm` conda environment or `PATH`. | auto-detect |
| `--skip-compleasm` | Skip compleasm even if `--compleasm-lineage` is specified | off |

When `--compleasm-lineage` is set, phase 15 runs compleasm once on the full assembly and splits its results by classification: chromosome-length contigs (`chrom_assigned` and `chrom_unassigned`, at least `--chr-like-minlen`) and other contigs (everything else, chromosome fragments included: a haplotype-level copy of a chromosome region can pass as a fragment and would add to the chromosomes' duplicated BUSCOs). The BUSCO chromosome-length set is not the contig set of `chrs.fasta.gz` (which holds `chrom_assigned` and `chrom_fragment`, while `chrom_unassigned` goes to `unplaced.fasta.gz`), so compleasm or BUSCO run on that FASTA gives different numbers; the split tables are in each assembly's `compleasm_chrs/` and `compleasm_non_chrs/`. Each set's BUSCO hits are chosen again from its own contigs (`compleasm analyze` on the run's miniprot alignments and hmmsearch results for those contigs, without aligning again), so a chromosome copy that ranks below a copy on another contig, such as a haplotig, still counts for the chromosomes; after `dnadis cleanup` has removed the alignments, a rerun splits the whole-assembly table by contig instead (logged as a warning). The species tree chooses each leaf's hits the same way. Results are included in the per-assembly unified HTML report and in the multi-assembly `comparison_summary.tsv`. Compleasm also runs once on the reference (cached in `reference/compleasm/`); its nuclear chromosomes are the baseline row of both reports' BUSCO tables (`reference/reference.compleasm_summary.tsv`, see [docs/output_formats.md](docs/output_formats.md#referencecompleasm_summarytsv)). A cached compleasm result is reused only when `compleasm.inputs.json` in its folder matches the FASTA (size and a digest of its first and last MiB) and the lineage; a result without that record is reused when it is newer than the FASTA. Otherwise the folder is removed and compleasm reruns, since it reuses the intermediate files of an earlier run in its output folder.

### Phylogeny (species tree) options

In multi-assembly mode with `--compleasm-lineage`, dnadis builds a cross-assembly species tree from per-leaf single-copy BUSCOs (MAFFT → trimAl → IQ-TREE). See [docs/phylogeny.md](docs/phylogeny.md) for the per-leaf accounting and rooting details. For test runs, `--phylo-model` together with `--phylo-fast` reduces the IQ-TREE step from about an hour to minutes on large supermatrices (see [IQ-TREE run time](docs/phylogeny.md#iq-tree-run-time)).

| Argument | Description | Default |
|----------|-------------|---------|
| `--skip-phylogeny` | Skip species-tree construction | off |
| `--phylo-min-busco-completeness` | Drop a leaf below this single-copy BUSCO percentage | 50.0 |
| `--phylo-outgroup` | Tree rooting: `none`, `reference`, `auto`, or a query assembly name | none |
| `--phylo-outgroup-only` | Designate a query assembly as a **phylogeny-only outgroup** (repeatable; comma-separated lists allowed) | none |
| `--phylo-skip-reference` | Exclude the reference genome as a tree leaf | off |
| `--phylo-model` | For test runs: fix the IQ-TREE substitution model (`-m`, e.g. the model an earlier run's ModelFinder chose, in `phylogeny/species_tree.iqtree`); skips ModelFinder | off |
| `--phylo-fast` | For test runs: IQ-TREE fast tree search (`--fast`, similar to FastTree); no ultrafast bootstrap, so branch supports are SH-aLRT only | off |

A **phylogeny-only outgroup** is a distant taxon useful only for rooting (it diverges too far to align meaningfully to the reference). It runs a minimal pipeline — compleasm only — and is excluded from `comparison_summary.tsv`, `chromosome_completeness.tsv`, pairwise synteny, and the HTML report, while still contributing leaves to and auto-rooting the species tree. Its subgenomes are split from its own contig-name suffixes (chr1A / chr1B → leaves `_A` / `_B`); a contig with no suffix pools into one leaf. Requires multi-assembly mode and `--compleasm-lineage`, and supersedes `--phylo-outgroup`. See [docs/phylogeny.md](docs/phylogeny.md#phylogeny-only-outgroups).

### Scaffolding options

Scaffolding is a command of its own. `dnadis scaffold RESULTS` reads the run record of a `dnadis assess` run (`RESULTS/dnadis_run.json`), runs the pipeline again with the recorded settings and scaffolding on, and writes to `RESULTS/scaffold/` (always; it has no `-o`). That folder has the layout of any results folder: `RESULTS/scaffold/<name>/<name>.chrs.scaffolds.fasta.gz` and `<name>.chrs.scaffolds.agp`, the class FASTAs, tables and reports of the scaffolded run. The assessment in `RESULTS/<name>/` is not changed.

```bash
./dnadis.py assess -r reference.fasta --fofn assemblies.tsv -o results/ --break
./dnadis.py scaffold results/ -t 32
```

| Argument | Description | Default |
|----------|-------------|---------|
| `RESULTS` | Results folder of `dnadis assess` (its `-o`) | required |
| `--fasta NAME=PATH` | Scaffold this FASTA for assembly `NAME`, for example a FASTA split by hand (repeatable). Give its AGP to the input contigs with `--agp` | the broken FASTA, else the input FASTA |
| `--agp NAME=PATH` | AGP of the `--fasta` FASTA of `NAME` to the assembly's input contigs (repeatable); lets the assessment's read alignments be carried over (below) | none |
| `--no-breaks` | Scaffold the input FASTAs, not the broken ones | off |
| `--no-hic` | Do not score joins with the assessment's Hi-C and assembly AGPs (below) | off |
| `--scaffold-gap-size` | Number of Ns between contigs in scaffolded output | 100 |
| `--scaffold-rdna-contigs` | Also scaffold rDNA contigs that passed the synteny gate for a reference chromosome (see note below) | off |

**Input FASTA.** Per assembly, `dnadis scaffold` scaffolds the FASTA given with `--fasta NAME=PATH`; else the broken FASTA in the assembly's results folder (`<name>.broken.fasta.gz`, written by `assess --break` or `misjoin break --results`), unless `--no-breaks`; else the input FASTA recorded by the assessment. The log names the FASTA chosen for each assembly.

**Options.** `dnadis scaffold` takes no input options (`-r`, `-q`, `-o`, `--fofn`, `--assembly-dir`, `--reads`, `--ref-gff3`, `--assembly-name`): they come from the run record. Any other pipeline option can be given again, on the command line or in `--config`, and replaces the recorded value; the run logs a warning naming each option whose value differs from the assessment's, since the outputs are then not those of the assessed settings. Options that change how the run executes or what it adds rather than what it computes do not warn: `-t`, the `--cluster` options, `--skip-plot`, `--keep-depth-bam`, `--uncompressed-fasta`, `--no-self-contained-html`, the logging options, `--skip-fusion-misjoin-check` and the scaffolding options. Programs named in the record (`--miniprot`, `--compleasm-path`) are used as recorded, and the log names them when they are not the defaults. A record whose run did not complete (`status` `running` or `failed` in `dnadis_run.json`) is used with a warning, and every assembly in it is scaffolded.

**Work carried over from the assessment.** Before the run, `dnadis scaffold` places the assessment's work in `RESULTS/scaffold/`, where each step's cache then decides by its own key whether the file still serves. Only files the scaffold folder lacks are placed, and files the assessment has rewritten since (newer in the assessment); the scaffold run's own files from an earlier run otherwise stay.

- The `reference/` folder is copied.
- For an assembly scaffolded from its input FASTA, the work folder `<name>_classification/` (except `scaffolding/`) and the caches `<name>.gc_content.tsv`, `<name>.gc_content.metadata.json`, `<name>.all_vs_ref.paf.gz` (with its `.args`), `<name>.miniprot.paf.gz` and `<name>.satellites.bed` (with its `.json`) are copied, and the read alignments (BAMs and their indexes) are hard-linked rather than copied. dnadis only ever replaces a BAM or its index, never rewrites one in place, so the link cannot change the assessment's copy.
- For an assembly scaffolded from a broken FASTA, the kept depth alignment, and the per-haplotype alignment when its record matches, are lifted through the break AGP. An alignment inside one piece is renamed and shifted; one that crosses a cut, or lies in the N sequence trimmed from a piece end at a scaffold gap, is dropped, so depth dips by about one read length at each cut; `SA` tag entries are lifted or dropped the same way. The lifted alignment is `read_depth/aligned_reads.sorted.bam` with alignment records for the broken FASTA, and `read_depth/lifted_from.json` records the source alignment, the AGP and the broken FASTA, so a rerun reuses a matching lift. Only a break AGP can be lifted: each sequence is one `+` range of an input contig, as `misjoin break` writes it, the ranges lie within the aligned contigs, and the sequences and lengths are those of the broken FASTA. With another AGP, no `--agp` for a `--fasta` FASTA, or no kept alignment (`--no-keep-depth-bam`, or `cleanup` without `--keep-bams`), the reads are aligned again. Everything else for a broken assembly depends on contig names and boundaries and is recomputed; read alignment takes hours, the rest minutes.

**Hi-C and curator evidence.** When the assessment was given Hi-C (`--hic`) or an assembly AGP (`--assembly-agp`, with `--assembly-agp-baseline`; see [Finding and breaking misjoins](#finding-and-breaking-misjoins)) for an assembly, `dnadis scaffold` scores every join it proposes with them, unless `--no-hic`. The contact index is the assessment's (`misjoin_work/hic/`) for an assembly scaffolded from its input FASTA; for a broken one it is built again with the break AGP composed after the lift to the input, in `<name>_classification/scaffolding/hic/` (one more pass over the BAM, a SLURM job with `--cluster`). Either is loaded only when a join or gap fill is to be scored. Without `--hic-agp`, a BAM reference is taken as the input contig of its name only at the same length.

- *Score.* A join's score is the observed / expected unique Hi-C pairs between the two facing ends (each the outer 1 Mb, or half a shorter sequence), clipped to the smaller of the two in whole 100 kb bins, since contacts between adjacent stretches fall off as about 1 / their size. Expected comes from coverage, so that unlinked ends score about 1. The percentile is among all pairs of ends of that size of the assembly's sequences of at least 1 Mb, one background per size. Each end's rival is its best partner among ends of that size on other sequences of at least 200 kb, and the far end of the other component of the join.
- *Accept.* At the 99th percentile or above, within 2× of both ends' rivals: the gap gets AGP evidence `align_genus;proximity_ligation`.
- *Orientation.* A join where an end's rival is the far end of the neighbor it is joined to, scoring above the join at the 95th percentile or above, is never accepted: Hi-C favors the other orientation of that neighbor, or cannot tell the two apart. It keeps the reference orientation and `align_genus`, and the log names the neighbor that may be reversed.
- *Veto.* Not accepted, with far fewer pairs than a real join would have: as many pairs as two adjacent stretches of the same sizes inside a sequence (the controls, every stretch length along every sequence, away from gaps, at 0.5–2× median coverage), scaled to the join's coverage, would give; coverage is capped per 100 kb bin at 2× the median, since a collapsed repeat array's coverage scales with its copy number but its pairs with its neighbor do not. Contacts fall off with distance, so a join across missing sequence keeps some of them: 0.4 across 1 Mb between 1 Mb stretches, 0.1 across about 5 Mb. A join is therefore vetoed only when its pairs are significantly below 0.1 of the controls' lower 95% bound (Poisson, or negative binomial when the controls vary more, P ≤ 0.001), and only when that share is at least 10 pairs; below that (low or repeat-rich coverage) it cannot be tested and stays on the reference (`hic_low_power`). A join the test can test is also vetoed when an end's rival, at the 95th percentile or above, scores at least 3× the join at the same matched size (`hic_other_partner`): a component placed next to its true neighbor's neighbor keeps too many pairs for the absence test, but its true neighbor scores several times more. A component of a vetoed join is left out of the scaffold (`scaffold_exclusion` `hic_absent` or `hic_other_partner`). Which one comes from the rivals: when one end has a rival at the 95th percentile or above, scoring above the join, on another component of the same scaffold, the component joined to that end is its odd partner and is left out, unless the rival is the pulled component's other neighbor and that join is an orientation conflict (above): the join then stays on the reference (`hic_rival_behind`, with a warning). Otherwise the shorter component is left out. A join that rejoins the two ends of a curator break is vetoed too (`curator_break`).
- *Otherwise* (Hi-C weak, untestable, or an end shorter than 100 kb) the join rests on the reference, evidence `align_genus`, as without Hi-C.
- *Gaps.* No fragment is placed into an input gap at a curator join (`curator_join_gap`) or one whose two sides Hi-C shows as adjacent: pairs crossing it over 100 kb reach 0.8 of the controls' median (`hic_gap_supported`; mere support, 0.3 of the median, is reached over a gap missing a 100 kb fragment); a fragment that is placed has its two joins scored the same way.

Every join scored is a row of `<name>.scaffold_joins.tsv` (see `docs/output_formats.md`). Hi-C never reorients a component: a join where an end prefers the far end of its neighbor keeps the reference orientation, on the reference, and the log names the component that may be reversed. Rows are ordered by scaffold.

The misjoin check of fusion calls (see [Finding and breaking misjoins](#finding-and-breaking-misjoins)) still runs in `dnadis scaffold`, in multi-assembly runs; it takes the hifiasm run of a broken assembly from its input FASTA's path, since the broken FASTA's name has no hifiasm suffix.

**Deprecated `--scaffold`.** The bare command's `--scaffold` still scaffolds in the same run, on the input contigs, with a deprecation warning; it will be removed along with the bare command.

Scaffolding groups chromosome-assigned contigs by reference chromosome and query subgenome set, and orders each group into a pseudomolecule. Contigs assigned to chr1A are scaffolded separately from chr1B, and the sets of chr1A (`_s1`, `_s2`) separately from each other. Where one FASTA holds close copies of each chromosome that subgenome inference does not split (two lineages of one subgenome, both haplotypes of a line), give the sets with `--contig-sets` (see [Given contig sets](#given-contig-sets---contig-sets)): otherwise the copies form one group and their pieces are interleaved in one scaffold. With sets, a fragment joins its own set's scaffold (it starts one when its set has no `chrom_assigned` contig on that chromosome), gap placement and the layout guards below work within each set's scaffold, and chromosome contigs of no set are written on their own (`scaffold_exclusion` = `no_contig_set`). Each T2T contig that spans a full chromosome is its own scaffold (one AGP component, or several with fragments placed into its input gaps; see below), and the chromosome's other fragments are written on their own. Multi-contig chromosomes are ordered by reference position, either via RagTag (if installed) or the built-in scaffolder. A chromosome fragment that is a second copy of sequence in one of the assembly's chromosome contigs is not joined, and is written on its own in `chrs.scaffolds` (`scaffold_exclusion` = `own_assembly_copy`). It aligns over at least half its length to that contig (the `redundancy_*` columns) at ≥ 99.9% identity, or at ≥ 90% with the fragment and the matched region both at ≤ 0.75 of the chromosomal read depth (a haplotig; needs `--reads`) when that contig is assigned to the fragment's own reference chromosome. The reference-footprint check that demotes such fragments to `chrom_debris` misses them when the reference is divergent from both haplotypes, and RagTag would place them at a chromosome end with near-zero location confidence. Full-depth fragments matching at similar identity (homeologous regions of a polyploid) are still joined. A copy that overlaps a chromosome end and extends past it is not joined either: RagTag joins contigs end to end without merging the overlap, so joining it would duplicate the overlapping sequence. Half-depth single-copy loci that align to each other without being haplotypes, such as X/Y gametologs in the heterogametic sex when the reference has only one of them, also meet the haplotig rule; check `scaffold_exclusion` fragments on sex chromosomes.

**Fragments placed out of reference order.** A contig's reference footprint here is the stretch of its group's reference chromosome between its two ends: the reference span of its first and last macro blocks along the contig (blocks of ≥20 kb where there are any; of blocks starting or ending at the same position, the longest), so a segment inside the contig that aligns elsewhere on the chromosome, or a short repeat-copy hit at its end, does not widen it. A chromosome fragment (`chrom_fragment`) that RagTag, or the built-in scaffolder when RagTag is not installed or fails, joins beside a contig is left out of the scaffold, and written on its own (`scaffold_exclusion` = `out_of_reference_order`), when the midpoint of its footprint lies within that neighbour's footprint and the neighbour's footprint is at least as wide. Such a fragment belongs to a stretch of the reference the neighbour already spans (a hole in it, or a second copy of part of it), so it cannot sit at the neighbour's end; RagTag places fragments that align to many scattered positions this way. A fragment that only extends past its neighbour's end is still joined. Of two overlapping fragment copies joined to each other, the narrower is left out (of two equally wide copies, the later one). Only components laid out next to each other are compared, and once a fragment is left out its two neighbours are compared in turn. A fragment is left out only beside a neighbour that stays: one that lies within a neighbour that is itself left out is compared with its next neighbour instead. The log gives both footprints for each fragment left out, and with RagTag its location confidence. RagTag's location confidence (`ragtag.scaffold.confidence.txt`) is not used to decide: it is the fraction of the span between a contig's outermost alignments that the alignments cover, so it falls with divergence from the reference, and most fragments RagTag places correctly score below 0.2. Fragments placed into input gaps (below) are part of their contig's sequence before RagTag runs, and are not tested. Only `chrom_fragment` contigs are tested: pieces of a chromosome copy split across contigs (`chrom_assigned` but not chromosome-scale, named `_f`) and rDNA contigs scaffolded with `--scaffold-rdna-contigs` keep their joins, and can be the neighbour a fragment is found within.

**Telomeres at scaffold ends.** RagTag, and the built-in scaffolder, orient each contig by its alignments to the reference, which can turn a contig so that a telomere it carries faces into the scaffold: an inversion against the reference near a chromosome end, for instance, outweighs the rest of a terminal contig. A telomere call at a contig end (`telomere_5p_status`/`telomere_3p_status` `present`, `not_terminal` or `fold_back`) is read from the contig's own sequence, so it decides. A contig with a telomere at one end that the layout puts at a scaffold end with the telomere facing inward is reversed in place when the reference agrees: its other end aligns nearer its neighbor's stretch of reference than its telomere end does. The log names it with RagTag's orientation confidence, and its `scaffold_orientation_confidence` becomes the share of RagTag's orientation evidence for the orientation written (1 − RagTag's value). When the reference instead puts the telomere end beside the neighbor, the contig's orientation agrees with the reference and the placement of the contigs beyond its telomere does not (they align within the stretch of reference the contig spans, which the contig lacks, or past its telomere end). Since nothing can follow a telomere, the scaffold then ends there: of the contig and the contigs joined beyond its telomere, whichever holds fewer bp (the contigs beyond on a tie) is left out of the scaffold and written on its own (`scaffold_exclusion` = `telomere_inward` for the contig, `beyond_telomere` for contigs beyond it). The same holds for a contig with a telomere at one end that the layout puts between two others, which cannot be turned to put the telomere outward: typically a short fragment joined past a chromosome end is left out, or a short telomere-capped piece placed inside a chromosome. Moving a contig to the other end would rest on neither RagTag's placement nor the reference. A contig with telomeres at both ends is not joined to any other: a chromosome-scale one is a T2T scaffold of its own (above), and one that is not (a second such piece of a split copy, beside its largest one; a fragment; an rDNA contig with `--scaffold-rdna-contigs`) is written on its own with `scaffold_exclusion` = `telomere_inward`. Fragments joined out of reference order are left out before the telomeres are checked, since leaving one out can bring a telomere-capped contig to a scaffold end; leaving a contig out for its telomeres makes its neighbors adjacent, and fragments are compared with their new neighbors. Where no contig carries a telomere, orientation stays RagTag's, so the orientation of a contig inside a scaffold still rests on its reference alignments.

**Fragments in input scaffold gaps.** When a chromosome contig is an input scaffold with gaps (runs of ≥10 N; see *Scaffolded input*), each fragment of that chromosome is first tested against its gaps, T2T or not. The two macro blocks nearest a gap, one on each side (blocks of ≥20 kb), give the reference positions where the sequence on each side of the gap ends. A fragment whose reference footprint lies between those positions (with 50 kb of slack at each side) is placed into the gap, oriented by its strand relative to the flanks. A flank block shorter than 50 kb that aligns on the strand opposite both the other flank and the next block out on its own side is passed over for that next block, so a short inverted stretch at the edge of a gap does not close the gap to fragments from between the flanks. A fragment that overlaps the passed-over block, or a shorter block between it and the next one, by at least half that block's reference span is not placed there, since the contig already holds that sequence. Where the two flanks align on opposite strands (a local rearrangement against the reference), the fragment must continue the reference from exactly one of the two flanks (starting within 50 kb of its position), and is oriented and laid out next to it. A fragment that fits more than one gap is not placed, nor are fragments in one gap that overlap each other on the reference. A fragment that also carries another chromosome's sequence is not placed either, since the whole fragment would go into the gap: one with ≥50 kb in macro blocks on reference chromosomes with another chromosome number and in none on its own chromosome number (the 50 kb slack that placement already allows on the reference). Alignments to either homeolog of the fragment's chromosome count as its own, and alignments to organelles or unplaced reference sequences are not counted; the `chimeric` column is not used, since it flags fragments aligned to both homeologs. Fragments sharing a gap are laid out along the reference. In the AGP, the scaffold's input gap is replaced by the fragment between two gaps of `--scaffold-gap-size`, and the contig appears as one W line per piece, with its own coordinates (`component_beg`/`component_end`). The placement rests on the reference, not on overlap between the fragment and the sequence beside the gap, so check placements in divergent or rearranged regions with read alignments. Fragments beside a T2T contig that are not placed are written on their own, with `scaffold_exclusion` = `chimeric_fragment` (carries another chromosome's sequence), `gap_ambiguous` (fits more than one gap, or overlaps another fragment in its gap) or `no_gap_bracket` (fits no gap); beside other contigs they go on to reference-guided ordering.

Contigs that consist mostly of 45S rDNA are not scaffolded by default, even when they pass the synteny gate for a reference chromosome: they are classified as `rDNA` (their reference association stays in `assigned_ref_id`). Their placement would rest on similarity to the reference's own rDNA, which is shared between NORs, so with several NORs, or a NOR that differs in position from the reference's, an rDNA contig can be placed on the wrong chromosome or chromosome end. `--scaffold-rdna-contigs` includes them as scaffolding candidates anyway; treat their placement as unverified.

### Distributed computing (SLURM cluster)

| Argument | Description | Default |
|----------|-------------|---------|
| `--cluster` | Submit compute phases as SLURM jobs via executorlib | off |
| `--partition` | SLURM partition for distributed jobs | cpuq |
| `--max-threads-dist` | Max threads per distributed job | 64 |
| `--max-mem-dist` | Max memory (GB) per distributed job | 128 |
| `--max-time-dist` | Max wall time (minutes) per distributed job | 720 |

**Requires [executorlib](https://github.com/pyiron/executorlib), [pysqa](https://github.com/pyiron/pysqa), and [h5py](https://github.com/h5py/h5py):**
```bash
conda install -n dnadis -c conda-forge executorlib pysqa h5py
```

When `--cluster` is enabled, compute-intensive phases (synteny alignment, BLAST detection, debris detection, cobiont screening, reference homology of remaining contigs, read depth, compleasm) are submitted as individual SLURM jobs with per-job resource control. In multi-assembly mode, assemblies run concurrently with each submitting its own SLURM jobs. Without `--cluster`, all phases run locally.

## Output Files

### FASTA outputs

FASTA outputs are bgzip-compressed (`*.fasta.gz`; index with `samtools faidx` for random access). `--uncompressed-fasta` writes plain `*.fasta` instead. Every contig is written to exactly one of the class files below.

| File | Description |
|------|-------------|
| `*.chrs.fasta.gz` | Chromosome contigs (`chrom_assigned` + `chrom_fragment`), renamed and reoriented; always contig-level, scaffolded or not |
| `*.chrs.<sg>.fasta.gz` | Per-subgenome split of `chrs` (e.g. `chrs.A`, `chrs.B`). When all chromosome contigs belong to one subgenome, this is a symlink to `*.chrs.fasta.gz` |
| `*.organelles.fasta.gz` | Organelle contigs (`organelle_complete` chrC/chrM and `organelle_partial` chrC_1…/chrM_1…) |
| `*.rdna.fasta.gz` | rDNA-containing contigs |
| `*.cobionts.fasta.gz` | Cobiont contigs |
| `*.circles.fasta.gz` | Circular elements (`circular_element`) |
| `*.organelle_fragments.fasta.gz` | Organelle sequence outside the organelle genome (`organelle_fragment`), the whole contigs organelle units were cut from (`chrC_concatemer`, `chrC_untrimmed`), and the chrM contig a master circle replaced (`chrM_walk`) |
| `*.haplotypic_duplications.fasta.gz` | Copies of chromosome regions carrying the other haplotype (`haplotypic_duplication`) |
| `*.false_duplications.fasta.gz` | Copies of chromosome regions that the reads show to be the same sequence (`false_duplication`) |
| `*.extra_copies.fasta.gz` | Copies of chromosome regions at full depth, or at haplotype depth beside a full-depth region (`extra_copy`) |
| `*.redundant.fasta.gz` | Copies of chromosome regions whose kind the evidence does not decide (`redundant`) |
| `*.unplaced.fasta.gz` | Unique sequence with no chromosome placement (`unplaced`) and chromosome-length contigs without a reference assignment (`chrom_unassigned`) |
| `*.chrs.scaffolds.fasta.gz` | Scaffolded chromosome pseudomolecules plus the chromosome contigs not joined into one (`dnadis scaffold`, in `scaffold/<name>/`). A symlink to `*.chrs.fasta.gz` when scaffolding made no joins |
| `*.chrs.scaffolds.<sg>.fasta.gz` | Per-subgenome split of the scaffolds (`dnadis scaffold`; symlinked like `chrs.<sg>`) |
| `*.chrs.scaffolds.agp` | AGP 2.0 file describing scaffold structure (`dnadis scaffold`). A contig with fragments placed into its input gaps is one W line per piece |
| `*.scaffold_joins.tsv` | Hi-C scores of the scaffold joins and fragment placements (`dnadis scaffold`, with Hi-C or an assembly AGP in the assessment) |

dnadis warns about FASTA/AGP files at the output prefix that the current run did not write (outputs from earlier runs with other settings or older file names); it does not delete them.

### Run record, broken contigs and the scaffold folder

| File | Description |
|------|-------------|
| `dnadis_run.json` | Run record of `dnadis assess`, in the results folder: what `dnadis scaffold` and `misjoin break --results` read to continue from an assessment (see [docs/output_formats.md](docs/output_formats.md#dnadis_runjson)). Written when the run starts (`status` `running`) and rewritten when it ends (`complete` or `failed`) |
| `<name>/<name>.misjoins.tsv` | Misjoin calls of assembly `<name>`, written by `assess` (see [docs/output_formats.md](docs/output_formats.md#misjoinstsv)) |
| `<name>/<name>.broken.fasta.gz`, `<name>/<name>.broken.agp` | With `assess --break` or `misjoin break --results`: the assembly's input contigs split at the accepted breaks, and the AGP from each piece to its input contig. Not a class FASTA: it holds every input contig (unbroken ones unchanged). An assembly without accepted breaks gets neither, and `assess --break` removes those of an earlier run |
| `scaffold/` | Results folder of `dnadis scaffold`, with the layout of any results folder (`scaffold/reference/`, `scaffold/<name>/`, ...) |

### Cleaning up after a run

The per-assembly work directories (`{name}/{name}_classification/`) hold intermediates that can be much larger than the outputs: copies of the input split by class, BLAST databases, RagTag work directories, and compleasm's raw miniprot/hmmsearch output. `cleanup` removes them and keeps the outputs, everything the reports and phylogeny read, and the caches that save hours on a rerun (compleasm summaries, full tables and translated proteins; read-depth regions; synteny PAFs; cached debris alignments and centrifuger results):

```bash
./dnadis.py cleanup results/ --dry-run   # list what would go and the space freed
./dnadis.py cleanup results/
```

Read-alignment BAMs (kept by default in `assess` and `scaffold`, and with `--keep-depth-bam` in the bare command) are removed unless `--keep-bams` is given; `dnadis scaffold` reuses them, or lifts them through the break AGP for a broken assembly, whose reads are aligned again when they are gone: run `cleanup` after scaffolding, or give `--keep-bams`. `dnadis cleanup RESULTS` covers the assessment's work directories; the scaffold run's are in `RESULTS/scaffold/`, cleaned by `dnadis cleanup RESULTS/scaffold`. `--sister-anchors` also removes the sister-anchoring anchor/candidate FASTAs (a rerun with `--sister-anchoring` then redoes the sister alignments). `--legacy-outputs` removes outputs under pre-bgzip file names (`*.fasta`, `*.scaffolded.*`, `*.circular_elements.fasta`), but only where the current-name file exists.

### Finding and breaking misjoins

dnadis assigns each contig to a reference chromosome but does not split contigs when it classifies them, so a contig that joins two chromosomes by mistake carries the join into the scaffolds. `misjoin identify` lists the places where a contig switches from one reference chromosome to another, or from one copy of a chromosome to another, and calls each one from the other assemblies in the results folder (sisters) and, optionally, reads; `misjoin break` splits contigs at the calls accepted. `dnadis assess` runs the calls itself and, with `--break`, the split.

```bash
# Assess, call misjoins, and split the contigs at the breaks that reads confirm
./dnadis.py assess -r reference.fasta --fofn assemblies.tsv -o results/ --break

# Split an assembly of that run at its breaks, after reviewing the calls
./dnadis.py misjoin break --results results/ -a asm1 --min-confidence medium

# Call misjoins in an existing results folder, or with other inputs
./dnadis.py misjoin identify results/ -a asm1 --fofn assemblies.tsv -t 16 --jobs 4
./dnadis.py misjoin break asm1.fasta.gz results/asm1/asm1.misjoins.tsv -o asm1.broken.fasta.gz
```

**In `dnadis assess`.** After the per-assembly pipeline (and the sister-anchoring pass), `assess` runs `misjoin identify` on every contig of every assembly. The sisters of an assembly are the other assemblies of the run and those of any `--misjoin-sister-results` folders, less the assemblies named by `--misjoin-exclude-sister`; `--misjoin-derived` and `--misjoin-same-run-sisters` are `--derived` and `--same-run-sisters` of `misjoin identify` (below). Reads are used where an indexed alignment to the input contigs exists: the per-haplotype alignment of an assembly holding both haplotypes (see [Read depth analysis](#read-depth-analysis)), reads given as an aligned BAM, or the depth alignment kept with `--keep-depth-bam`, which is on in `assess`; the depth step's alignments only when this run's depth step made or validated them (not with `--skip-depth`, since a BAM on disk may then be from an earlier run). Each assembly's calls go to `<name>/<name>.misjoins.tsv`, and the same calls fill the `misjoin_*` columns of the fusion rows of `rearrangements.tsv` (see *Fusion calls* below). A single-assembly run calls misjoins too, with its reads and with any `--misjoin-sister-results` folders as sisters. A `--misjoin-sister-results` folder without dnadis assembly outputs stops the run before the pipeline starts, and an alignment to a sister that fails is logged as an error naming the sisters left out. `--skip-misjoin` skips the step (`--skip-fusion-misjoin-check` is its old name). If the calls fail, the error is logged and the `misjoin_*` columns stay empty.

Every `misjoin identify` parameter is an `assess` option with a `--misjoin-` prefix (`--misjoin-min-identity`, `--misjoin-flank`, `--misjoin-min-spanning`, ...); the names in this section are those of `misjoin identify`. The telomere repeat unit is the one the run used for the reference, so `assess` has no `--misjoin-telomere-motif`.

**Breaking in `dnadis assess`.** With `--break`, `assess` splits each assembly's input contigs at the `break` rows of its calls with confidence `--break-min-confidence` or higher (`high`, `medium`, `low` or `any`; default `high`), into `<name>/<name>.broken.fasta.gz` and an AGP to the input coordinates, `<name>/<name>.broken.agp`. A break that rests on sister assemblies alone is `medium` at most (see *Breaks without read confirmation* below), so without reads the default applies none: give `--break-min-confidence medium` to apply them. An assembly without accepted breaks, or one that failed in the run, gets no broken files, and those of an earlier run are removed. `dnadis scaffold` scaffolds the broken FASTA where there is one (see [Scaffolding options](#scaffolding-options)). To choose the rows by hand, run `assess` without `--break`, edit a copy of `<name>.misjoins.tsv` and give it to `misjoin break --results RESULTS -a NAME --tsv EDITED.tsv`.

**Junctions.** The contig's macro blocks are grouped into runs on one reference chromosome. Runs with less than `--min-side-bp` (50 kb) aligned are dropped, smallest first (repeat copies and small segments the reference places elsewhere), and the boundary between two remaining runs on different chromosomes is a junction. A side whose run covers less reference than half its contig span or half its aligned bp usually holds copies of a short reference repeat (a satellite or transposon array) piled onto one locus, which the rearrangement calls leave out by the same rule. Such junctions are flagged `piled_side`, and a `break` becomes `review` (reads can still confirm it; at a scaffold gap the gap rule below applies instead): the reference does not place that chromosome there, but the junction is kept, since a misjoin can sit at the array's edge (a scaffold gap joining it to the rest of the chromosome), and a region the reference holds collapsed fails the same test (`--no-ref-span-gate` turns the flag off). Only blocks on nuclear chromosomes count (`kind` `nuclear` in `reference/reference.ref_lengths.tsv`; runs older than that column drop only organelle blocks): blocks on unplaced scaffolds (e.g. knob or centromere arrays) or organelles neither split a run nor make a junction. From the reference alone, the break lies between the last block of one run and the first block of the next, and the reference cannot tell a misjoin from a structural variant, or from a segment that sits on another chromosome in the reference's lineage.

**Copy switches.** A contig can also join two copies of one chromosome (haplotypes, two lineages of one subgenome in a hybrid, or homeologs the reference holds as one chromosome) without leaving that chromosome: the reference runs along it, jumps back, and runs over the same stretch again. Such a junction has `junction_type` `copy_switch` (the others are `chromosome_switch`). Along the run's main strand, its blocks are split into collinear pieces wherever the reference jumps by more than `--min-copy-repeat-bp` (1 Mb); pieces with less than `--min-copy-side-bp` (500 kb) aligned are set aside (repeat hits elsewhere on the chromosome), and the rest are joined again unless the reference runs back by more than `--min-copy-repeat-bp` between them and the two sides share at least that much reference (merged chain ranges), over at least half the stretch from the first to the last shared base (`ref_repeat_start`, `ref_repeat_end`, `ref_repeat_bp`). Tandem and segmental duplications shorter than that, inversions (their blocks are on the other strand) and segments moved within the chromosome (they share no reference with their neighbors) are not copy switches. Runs of other chromosomes less than `--max-insert-bp` long between the two copies (repeats the reference holds elsewhere) are dropped, and the copy switch spans them. The length of the repeated stretch does not tell a join of two copies from a segmental duplication, which can be any length, so it only selects candidates: in 112 assemblies of duckweeds, human and *Arabidopsis* against their references, 1 Mb gave 32 copy switches: 14 around human pericentromeres (up to 2.9 Mb shared), 2 at a chimpanzee–human rearrangement, 12 in the chromosomes of one hybrid (1.1–1.2 Mb shared), and the 4 runs holding one hybrid's haplotype contig that repeats 17.7 Mb of its chromosome (10.5 Mb or more shared). `left_identity` and `right_identity` give each side's identity to the reference: copies from different lineages often differ in it, which supports the call but is not needed for it. A sister holding one copy aligns the two flanks to its chromosome as far apart as the repeated stretch is long, so it contradicts the join (it is never *nearby*, below) unless it carries the same duplication; sisters therefore contradict a duplication present only in this assembly just as they do a join of two copies. A sister holding the copies in separate `query_subgenome` groups, or one copy in each haplotype assembly of one run, shows which copy each flank is closest to: the one at least `--close-identity-delta` more identical than the others (for an assembly with several groups, from a second alignment that keeps secondary alignments, so that nearly identical copies place neither flank rather than one at random), and `different_copy_sisters`/`same_copy_sisters` list the sisters that put the two flanks on different copies or on one (flags `flanks_on_different_copies` and `flanks_on_one_copy` when they all agree). A copy switch is otherwise called like the others, but a `break` stands only when every such sister puts the flanks on different copies; without that it becomes `review` (flag `copy_unconfirmed`), and reads that split it (below) break it, while reads running through it keep it. `--min-copy-repeat-bp 0` turns copy switches off; values up to 200 kb (the drift along a sister contig that still carries a join) are refused.

**Sisters.** Up to `--flank` (300 kb) of each side, plus the sequence between them, is aligned (minimap2 `asm20`) to the chromosome contigs (`chrs.fasta.gz`) of every other assembly with chromosomes of that subgenome. A sister unit is one assembly, or one `query_subgenome` group of it when the assembly holds two copies of a subgenome. A unit counts only when its chromosome contigs hold `--min-chrom-frac` (0.5) of each junction chromosome (of a subgenome it holds): a near-empty haplotype of fragments cannot show where a chromosome continues. What a unit holds of a chromosome is the larger of the length of its contigs assigned to it and the reference span of its macro blocks on it, so a chromosome fused to another, and assigned to that one, still counts. Blocks of a homeolog's contigs (same chromosome number, another subgenome) are not counted, and a block sparser than the assembly's blocks overall counts only the span its aligned bp would cover at their density, so scattered repeat hits do not fill a chromosome. In an assembly with groups, the contigs without one (the chromosomes it assembled once) form their own unit, which counts on a junction between one of its chromosomes and one split into groups when it holds the first. `--derived NAME=OF` (repeatable) names an assembly built from another's contigs (scaffolds of them, a re-polished copy); neither is used as a sister of the other. The primary and haplotype contigs of one hifiasm run (FASTA paths from `--fofn`/`--fasta` that differ only in hifiasm's `.hap1`/`.hap2`/`.p_ctg` suffix; where an assembly has no such path, names or FASTA file names) come from one assembly graph and are treated the same way, unless `--same-run-sisters` is given. Among sisters, the units of assemblies derived from one another count once per status in the call. Per unit, the sister contig with most sequence on each side is followed along the contig as a chain of collinear hits, and the unit:

- *carries* the join: one sister contig runs from one side into the other in order and orientation. Besides the chains, hits are followed in order along both the contig and the sister, each within 200 kb of the previous one's diagonal, so a sister with insertions of up to that size between the sides (transposon-rich stretches the contig lacks) carries the join when that walk reaches the other side's largest hit, or 10 kb of its flank and ends within 1 Mb (on the sister) of the other side's chain (a sister whose main alignment of that flank lies further away holds it elsewhere);
- is *nearby*: one sister contig holds both sides within 1 Mb, not collinear (not at a copy switch);
- *spans* it: the sister's chromosome on one side resumes beyond the whole (short) run of the other side, which is then an insertion relative to the sister;
- *contradicts* it: the sides are on different sister contigs (or far apart on one), and at least one continues for `--min-extend` (50 kb) past the point where it stops matching;
- *ends* there: the sister contigs stop at the junction too.

The sides come from the reference. A repeat array at the junction, or sequence the reference holds on the other chromosome, can put the reference's junction inside one side's sequence; a sister broken at the switch then has one contig with most sequence on both sides and seems to carry the join. When the units that contradict the join or end at it start following the right side inside the left side's flank, or keep following the left side into the right side's flank, every unit is tested again on sides that end and begin where those units stop following one side and start following the other (taking the furthest left and earliest right among the assemblies closest to the contig, within `--close-identity-delta` of the closest and at least two of them, after dropping the most extreme: a divergent sister's alignment can run on past the switch along the other homeolog or a repeat copy), within the aligned sequence. A left side that stops early in a divergent sister does not move the sides, and a unit that finds no contig on a side it found one on before keeps its first result.

A carrier at gap-compressed identity ≥ `--same-genotype-identity` (99.95%) is the same genotype as the contig (e.g. a scaffolded version of the same contigs, or another assembly of the same reads) and does not count as a carrier: an assembly built from the same contigs inherits their misjoins. Independent assemblies of one inbred line are as close, so same-genotype carriers can make a join `genotype_specific` (below). Use `--derived` for assemblies built from the target's contigs that differ more than that.

**Calls.** One carrying or nearby unit makes the junction `sister_supported` (`keep`): the sister shares the join, so it is a structural variant of that lineage or a segment placed differently by the reference. With no carrier, `--min-contradict` (2) contradicting units make it a `misjoin` (`break`); spanning units in at least the same number make it an `insertion` (`review`); `--min-genotype-carriers` (2) or more same-genotype carriers with no same-genotype contradiction make it `genotype_specific` (`review`): assemblies of one genotype (of one inbred line, or from the same reads) are not independent tests, but when all of them carry a join it may be a structural variant of that genotype, and when one of them contradicts it the call rests on the contradicting units as usual. Otherwise it is `unresolved` (`review`), or `reference_only` (`review`) without sisters. A same-genotype assembly that holds other sequence beyond one flank only, and whose chain on the other side stops 50 kb or more short of the closest other sisters' chains, does not contradict (flag `same_genotype_lacks_sequence`): one that did not assemble one copy of a segmental duplication matches a flank to another copy, and its contig on the other side starts where the missing copy ends. One whose contig stops where the other sisters' do (a chromosome end, a break in a repeat) still contradicts. The break lies between the furthest point a non-carrying sister follows the left side's chromosome and the earliest point one follows the right side's; a sister's chain stops early where it is divergent, so the closest sister sets the bounds. A divergent sister's alignment can also run on past the join along the other homeolog or a repeat copy, so a sister more than `--close-identity-delta` (0.5%) less identical than the closest counts only up to where the closest sisters switch. Assemblies of the contig's own genotype are left out of that ranking: they are always the closest, and where they stop is where their own contigs break. When the two chains overlap, or the sequence at the break has a median of `--repeat-min-copies` (3) or more copies per sister (counted by aligning 20 kb either side of the break, secondary alignments included), the call is `repeat_misjoin` with two breaks, one at each edge of the shared or repeated segment: a swap between two chromosomes through a repeat copy is undone only by cutting the copy out of both contigs. `partner_junction` names the junction in another contig that joins the same two chromosomes at nearby reference positions (the other product of an exchange). A run of another chromosome shorter than `--max-insert-bp` (300 kb) between two runs of one chromosome gives two junctions; breaking either would cut that chromosome, so a `misjoin` call there becomes `insertion` (`review`, flag `short_insert`), except at scaffold gaps, where cutting both gaps lifts the scaffolded contig out (with `--break-scaffold-gaps`; see below). `high` confidence also needs units that `end` at the junction to be at most a tenth of the units with evidence. When both sides' runs are aligned over less than `--min-side-density` (0.1) of their extent on the contig, neither is a chromosome segment (scattered repeat hits in a knob, satellite array or transposon-rich region, which the reference places on several chromosomes), and a `break` becomes `review` (flag `sparse_sides`). A run that lies within the other side's extent on the contig (flag `nested_runs`: a macro block of the outer chromosome reaches across it) is an insertion in that block: the inner run is its side's flank, the outer run beside it the other's, and its junction is `review` unless reads confirm the break; so is the junction at the inner run's other edge, where the outer chromosome resumes. Without sister chains the break falls at the inner run's edge.

**Telomeres.** A telomere repeat array (`--telomere-motif`; by default the unit the dnadis run used for its reference, recorded in `reference/reference.telomere_unit.json`, else TTTAGGG) within `--telomere-window` (20 kb) of the break interval, with at least `--telomere-min-bp` (1 kb) of repeat runs, is a chromosome end inside the contig when the end it marks points at the break: the motif strand on the left side (the left piece ends with a telomere), its reverse complement on the right side (the right piece starts with one), or both facing each other (two chromosome ends joined). Its strand and extent are reported as `telomere_side`, `telomere_start`/`telomere_end` and `telomere_bp`, with flag `interstitial_telomere`. A single break moves to the array's outer edge. The array changes neither the call nor its confidence: a real end-to-end fusion carries one too, so a sister-supported join at a telomere array is a fusion the sisters share, and a misjoin call there needs the same read evidence as anywhere else.

**Reads** (`--bam NAME=reads.bam`, aligned to the input contigs; without it, the alignment the dnadis run kept with `--keep-depth-bam` in the assembly's `<name>_classification/read_depth/`: the per-haplotype one for an assembly holding both haplotypes, else the depth alignment, used only when the run's record names the FASTA given with `--fasta`/`--fofn`; `--no-bam-discovery` turns this off): clipped read ends (≥ 1 kb clip, MAPQ ≥ 20) are clustered in each break interval, and reads running through it with 2 kb on each side are counted. Since a junction can lie anywhere in the interval the sisters leave, the spanning count of a single break is the fewest reads through any point of that interval; a repeat break needs reads across the whole shared segment. Reads through every point do not show that the two ends of the interval are joined: at a join through a repeat copy that another contig shares, reads from the left run to the far edge of the repeat and reads from the right start at its near edge. So the reads across the windows of the interval that reads are cut in are counted too: windows where at least two reads are split (below) that would cross if they aligned in full; reads that end inside an insertion the assembly lacks, reads that fold back (the next piece of the read aligns to the other strand of the sequence just aligned, starting where the read turned, as in nanopore reads holding both strands of a molecule; three or more reads that turn at one place do count, since the sample then holds an inverted duplication there) and ends inside a tandem array at the break (below) are not counted. The window is the widest that contiguous sequence would have reads across throughout the interval (with a 20% chance of a gap), judged from the reads in the 100 kb on each side (the side giving the narrower window; a side cut below 50 kb by a contig end, scaffold gap or other junction only when both are). A wider interval gives a narrower window, since it has more places for a chance gap between reads. When no read crosses some window, the spanning reads neither keep nor refute the join (flag `reads_uncrossed`) and the call rests on the sisters and Hi-C; when fewer than `--min-spanning` do, the join they keep is `medium`. A window that no read crosses and no reads are cut in is a chance gap between reads and is ignored. An uncrossed window is no evidence of a break by itself. The sisters' alignments can also put the interval beside the switch: where a satellite array lies on either chromosome in different sisters, an alignment can run on past the switch or start before it. Reads therefore keep a join only when `--min-spanning` of them run through every point of the whole stretch between the two sides' macro blocks, not only of the break interval. Otherwise the interval is widened over the stretches they do not run through, and the reads decide nothing, neither for the join nor against it (flag `reads_uncrossed_flanks`): the call rests on the sisters and Hi-C, and a break is `medium` at most unless Hi-C contradicts the join. A stretch that the read depth and read lengths beside the junction make likely by chance (above `--absence-max-p`), or that only a scaffold gap just outside the flanks explains, does not count, unless two or more reads are split at one place in it. Reads never run through a scaffold gap, so with one between the flanks the interval is not widened. When reads run through everything between the flanks but the gap, and are split nowhere else there, the wrong join can only be at the gap: the break moves to it and follows the scaffold-gap rules below. When they also miss other sequence there (an array, a second gap), or two or more reads are split at one place away from the gap (as at a wrong join through a repeat that another contig shares, which reads from each side run into), nothing shows where the wrong join lies, and a break becomes `review`, whether or not Hi-C contradicts the join. The largest split cluster counts only when at least `--min-split-share` (0.5) of the reads at its position end there: in repeats, reads from other copies end where their copy differs while most reads run through. A clipped read whose other alignments (`SA` tag) rejoin the contig on the same strand, in read order, within `--rejoin-max-gap` (20 kb, kept below `--min-side-bp`) of where it left, and run on at least 1 kb past that point (or past it to the read's end), has an insertion relative to the assembly (a transposon copy the assembly lacks), a deletion of up to that size (a copy the reads lack) or a tandem duplication of up to that size (a copy the assembly collapsed); it is not a split read, and its pieces count as one read running through, also when its primary alignment is the inserted copy elsewhere. A read whose clipped part aligns only below MAPQ 20 (repeat copies, with less than 1 kb unaligned) ends inside such an insertion as well as it would at a join through that repeat, so it does not count as split either. The evidence column gives both counts at the split position (without split reads, at the largest cluster of other clipped ends). `--min-split` (3) such split reads with fewer than two spanning reads confirm the break (`break`, `high`) and move it to the cluster, except that a `sister_supported` join, which independent assemblies carry, goes to `review` (`low`) instead; `--min-spanning` (3) spanning reads keep the contig whole (`keep`) unless a break has a cluster of at least `--min-split` reads that are `--min-mixed-share` (0.25) or more of the reads at its position; a join the reads keep takes its confidence from them: `high` with no cluster of `--min-split` reads at any break, `medium` with one below that share or with few reads across part of the interval (below) (a `sister_supported` join keeps the sisters' confidence). Split reads with two or more spanning reads, or a cluster between `--min-mixed-share` and `--min-split-share` with `--min-spanning` spanning reads, turn a `break` into `review` (`low`, flag `reads_mixed`) and leave the position where the sisters put it: reads both leave and cross the junction (two arrangements in the sample, or reads from another copy of a repeat), which confirms neither the break nor the join. When reads leave a shared segment at one edge only, while `--min-spanning` reads run through its other edge and fewer than two cover the whole segment, the segment belongs to the side the reads run into: only the split edge is broken, at the cluster, and a `repeat_misjoin` becomes a `misjoin` (flag `reads_one_edge`; the evidence gives the other edge and its reads). Where repeat sequence (a run of `--repeat-min-copies` copies per sister) continues outside that edge, reads through it must cover the run too, since reads from a copy missing from the assembly align there with a high MAPQ. Inside a tandem array (≥ 5 kb whose 1 kb bins mostly have k-mers recurring within 10 kb, from the contig sequence; found at the break or at an end of its interval, where sister alignments stop; reported as `tandem_start`/`tandem_end`, flag `tandem_repeat`), reads from other arrays of the same repeat align anywhere in it, so spanning reads must also cover the whole array plus the flank and clipped ends inside the array are not counted; reads shorter than the array cannot confirm or refute a break there. Repeat-swap breaks are rarely spanned by reads when the repeat is longer than the reads' unique flanks.

**Breaks without read confirmation.** Sisters contradict a structural variant that only this assembly carries (a rearrangement in this lineage) as readily as a misjoin, so a `break` that split reads do not confirm is `medium` confidence at most, and its flag says what the reads showed:

- `no_read_evidence`: no `--bam` for this assembly, or one that cannot be opened or was aligned to another assembly;
- `reads_span_low_mapq`: `--low-mapq-hold` (3) or more reads at MAPQ ≥ 1 run through every break; the joined sequence is in the reads, placed with a low MAPQ because another contig shares it, so the call becomes `review` (`low`). They do not count when none of them crosses some window of the interval, as above;
- `reads_uninformative`: reads could not show a real join here. Either fewer than `--min-expected-reads` (3) crossing reads would be expected (the break interval, array or shared segment is about as long as the reads, or depth is low), fewer than 5 control windows (below) fit within `--power-reach` of the break (a wide interval or segment, or one crowded by other junctions and gaps), or reads place at the break's anchors (the 5 kb beyond the 2 kb flank on each side) less uniquely than around it: their share at MAPQ ≥ 20 is below `--anchor-min-ratio` (0.8) of that share at the control windows;
- `reads_absent`: no read at any MAPQ, its pieces joined and secondary alignments included (a read whose primary alignment is on another copy of the sequence), crosses any break, and at each the chance of that at a real join is at most `--absence-max-p` (0.05). The call is then `high`: where reads would cross a real join, none do;
- `reads_inconclusive`: otherwise (a few reads cross at MAPQ 0, or their absence is not unlikely enough).

The expected number of crossing reads comes from up to `--power-windows` (20) control windows of the break's shape (its interval, array or shared segment, with the same flank) placed within `--power-reach` (250 kb) of it on the same contig, avoiding the junction itself, the other junctions, scaffold gaps and tandem arrays. Each window's reads are counted as they are at the break, so the count follows the contig's local depth and read lengths. The counts are taken as Poisson, or negative binomial when they vary more than a Poisson would, with the mean lowered to its one-sided 95% lower bound; the chance of no crossing read follows from that (`expected_spanning`, `p_no_spanning`). Reads at a break's anchors must place about as uniquely as at the control windows, since a read crossing a real join anchors on both sides: where an anchor is a repeat, reads that would cross it align with MAPQ 0 or elsewhere, and their absence says nothing. Two copies of most of the sequence in one FASTA (both haplotypes) put most reads at MAPQ 0; the log warns when reads around the breaks of an assembly mostly do, and names the per-haplotype alignment when the contig names give haplotypes.

**Scaffold gaps.** At a scaffold gap (flag `scaffold_gap`) a `break` becomes `review` (`low`): the scaffolder made the join, and reads do not test a gap. `--break-scaffold-gaps` breaks them on sister evidence alone, at the gap, with the sisters' confidence but `medium` at most, since reads do not test them. With a Hi-C BAM (below), a gap that sisters and Hi-C both contradict is broken at `high` by default, with or without `--break-scaffold-gaps`, except at a curator join (a manual join, from PretextView say, found with `--assembly-agp-baseline`), which is kept (below); `--keep-scaffold-gaps` keeps every scaffold gap (those go to `review`, flagged `hic_contradicts`). Without Hi-C, or where Hi-C is uninformative, gaps follow `--break-scaffold-gaps` alone. With `--assembly-agp`, every join of the AGP counts as a scaffold gap, with or without a gap line.

**Hi-C and AGP evidence** (`--hic NAME=BAM`, `--assembly-agp NAME=AGP`, `--assembly-agp-baseline NAME=AGP`, `--hic-agp NAME=AGP`; the same option names in `dnadis assess`, the parameters there with the `--misjoin-` prefix). dnadis reads standard files only: a Hi-C BAM aligned with `bwa mem -5SP`, duplicates marked (samblaster or `samtools markdup`) and sorted or grouped by read name (as YaHS and the Arima and Omni-C pipelines take it), and AGP files, one of each per assembly (a repeated NAME is refused: merge Hi-C BAMs first). The BAM may be aligned to the input sequences themselves or to their components, the contigs a YaHS run scaffolded: references that are the input sequences must have their lengths (others get no contacts, with a warning); otherwise the AGPs are composed down to the sequences the BAM names (`--assembly-agp` from the input to YaHS's scaffolds or contigs, `--hic-agp` for a further step). Every AGP object must match its input sequence's length. An object may have the name of its own component: pretext-to-asm keeps the YaHS name of a scaffold the curator left alone.

- *Contact index.* One pass over the BAM counts each read pair once, at the 5' end of each mate, lifted to the input sequences; secondary and supplementary alignments, duplicates and pairs with an unmapped mate are skipped. Pairs with both mates at MAPQ ≥ `--hic-min-mapq` (10) are counted apart from the rest, so that sequence placed only at low MAPQ (haplotypes or homeologs at ~99% identity) reads as uninformative rather than unjoined. Contacts are binned at 5 kb up to 1 Mb apart and at 100 kb genome-wide. The index is cached in the misjoin work folder (`hic/<name>.<bam>.contacts.npz`) and rebuilt when the BAM, the AGPs or the parameters change. Under `--cluster` it is built in one job; it takes a few minutes for a 10 GB BAM.
- *Verdicts.* At every break of every junction and every join of the AGP (else every N run), the read pairs crossing the point are counted over two windows: 100 kb and 1 Mb on each side, each clipped to the nearest other tested point, sequence end, or (for a junction) the end of its side runs, so that a window tests one join. The count is compared with control points every 20 kb on the same sequence (all sequences pooled when there are fewer than 10, flag `hic_genome_controls`), each measured with the same window and held to the same anchoring standard. A window has power when the controls' 5th percentile is at least `--hic-min-expected` (20 pairs) and the unique pairs within 100 kb on each side reach half the controls' median. Otherwise the flag says why: `hic_low_mapq` (pairs there, but placed at low MAPQ), `hic_low_coverage`, `hic_low_expected` or `hic_window_small`. A powered window *supports* the join at ≥ `--hic-support-ratio` (0.3) of the controls' median, and *contradicts* it below `--hic-contradict-ratio` (0.1) of the median and below the 5th percentile, unless pairs at any MAPQ cross it as often as at the controls (`hic_low_mapq`). The point's `hic_verdict` is `supports` when any powered window supports it (a join with sequence missing between its sides is short of pairs at 100 kb but not at 1 Mb), `contradicts` when every powered window contradicts it, and `uninformative` otherwise.
- *Rules.* Hi-C never breaks a join by itself, since a scaffold join with no sister evidence is not tested. A `break` that Hi-C contradicts becomes `high` (flag `hic_contradicts`) and counts as confirmed in place of split reads, unless `--low-mapq-hold` reads at MAPQ ≥ 1 cross it (`reads_span_low_mapq`): it then goes to `review`, since Hi-C is as blind as reads where sequence is placed at low MAPQ. A `misjoin` that sisters contradict but that was held for review becomes a `break` when Hi-C contradicts it: at a scaffold gap (unless `--keep-scaffold-gaps`), and with `copy_unconfirmed`, `sparse_sides`, `piled_side` or `nested_runs`, unless reads span it, at any MAPQ ≥ 1 (read power is measured at such junctions when Hi-C is given). A `break` that Hi-C supports becomes `review` (`low`, flag `hic_supports`), or `keep` when reads span it: sisters contradict it, but the chromatin of this assembly joins it, as at a structural variant of its lineage. A `sister_supported` or read-kept junction that Hi-C contradicts goes to `review`. An uninformative verdict changes nothing (flag `hic_uninformative`).
- *Candidates where contacts drop.* Junctions come from the reference, so a misjoined segment that barely aligns to it (a head of another lineage's chromosome) gives none. With Hi-C, every input sequence is also scanned for drops of cis contacts, as YaHS contig error correction finds them: a boundary in a contig that is not an organelle, rDNA, cobiont or circular-element contig, inside a stretch between gaps and AGP joins, at least `--hic-candidate-min-side` (100 kb) from its ends, whose crossing pairs contradict it by the rule above at 100 kb and still fall below a tenth of the controls' at 1 Mb (a local drop, from missing sequence or a hole in mappability, recovers there). Where a flank is placed at low MAPQ, pairs at any MAPQ are counted instead, the expectation scaled by the two flanks' coverage (flag `hic_drop_low_mapq`). Each drop away from the reference junctions is a junction of type `hic_drop` (`<contig>:h<n>`), each side given the reference chromosome with the most aligned bp on it (none when nothing aligns; sisters of every subgenome then test it), and is called by sisters and reads like any other (`hic_only` without sister evidence). Contig error correction alone cuts continuous sequence that dozens of reads span, so Hi-C's own contradiction does not confirm these: a `break` stands only on split reads, or where sisters contradict it on `reads_absent`; otherwise it is `review` (flag `hic_drop_unconfirmed`). `--no-hic-candidates` turns the scan off.
- *Curator edits.* With `--assembly-agp-baseline` (the scaffolder's AGP before manual curation, for example YaHS's when `--assembly-agp` comes from PretextView), a join of `--assembly-agp` that the baseline lacks is a curator join, and a baseline join the input lacks, or a cut inside a baseline segment, is a curator break; an edit within `--agp-snap-bp` (50 kb) of a baseline join is placed at it. Both are listed in `<name>.agp_edits.tsv`. A junction whose break falls at a curator join is kept at `high` confidence (flag `curator_join`, plus `curator_join_contradicted` and a warning when sisters contradict it); a junction at a curator break carries `agp_edit` `curator_break`.
- *Outputs.* `misjoins.tsv` gains `hic_verdict`, per window (`100kb`, `1mb`) `hic_window_*` (the half-window used), `hic_n_*` and `hic_n_low_*` (unique and low-MAPQ crossing pairs), `hic_expected_*` and `hic_p05_*` (the controls' median and 5th percentile), then `hic_left_partner`/`hic_right_partner` (the end of a sequence ≥ 1 Mb with the most contacts with each flank beyond expectation, `seq:L|R:pairs:obs/exp`; short sequences are left out because a repeat-rich contig with little unique coverage has a tiny expectation and would be every flank's partner) and `agp_edit`. `<name>.hic_joins.tsv` has a row for every join of the AGP (or N run) and every junction break, with the same counts, the control count, ratios, flags, the AGP's gap type and evidence, curator status and the junction's call: an audit of the scaffolder's joins. `<name>.hic_ends.tsv` has a row for every pair of ends of sequences ≥ 1 Mb (the outer 1 Mb, or half a shorter sequence): unique pairs, obs/exp, its percentile among all end pairs, whether each end is the other's best partner, and `strong` (99th percentile and mutual best) or `best`. Expected contacts there scale with each range's unique coverage, so that a large chromosome or a well-covered end does not win on size alone.

**Fusion calls.** A `fusion` row of `rearrangements.tsv` (two nuclear chromosomes end to end; see `rearrangements.tsv` in `docs/output_formats.md`) gets the verdict for the junction between its two chromosomes in its `misjoin_*` columns: `sister_supported` means another assembly carries the same fusion; `misjoin` means sisters contradict it. In `dnadis assess` the verdicts come from the calls on every contig (above). The bare command and `dnadis scaffold` run only this check, in multi-assembly runs, on every contig with a `fusion` call and the contigs of their partner junctions, after all assemblies (and the sister-anchoring pass) finish, with every other assembly as a sister and the reads described above; single-assembly runs leave the columns empty, and `--skip-fusion-misjoin-check` (in `dnadis scaffold`, also an assessment run with `--skip-misjoin`) skips the check. A sister whose alignment fails is left out (all of them: the columns stay empty), and a read alignment whose contig lengths differ from the input's is not used. The check uses the same rules as `misjoin identify`, with its defaults in the bare command and in `dnadis scaffold` the assessment's `--misjoin-*` parameters, `--misjoin-derived`, `--misjoin-same-run-sisters` and `--misjoin-exclude-sister` (its sisters are the run's assemblies, not `--misjoin-sister-results`), and keeps its alignments under `misjoin_work/`, reused by its own reruns (alignment files are named by the set of junction regions, so a `misjoin identify` run on all contigs makes its own).

The output is `<assembly>.misjoins.tsv` in each assembly's folder (columns in `docs/output_formats.md`); alignments are cached under `RESULTS_DIR/misjoin_work/` (removed by `cleanup`). `misjoin identify` reads contig sequences from the class FASTAs unless `--fasta`/`--fofn` give the input FASTAs. `misjoin break` cuts every contig at the `break_pos` of its rows with `action` `break` and confidence `high` (`--min-confidence medium` adds breaks that rest on sister assemblies alone; `--actions break,review` or `all` and `--min-confidence any` to include others; filter the TSV to choose rows), names the pieces `<contig>_b1`, `_b2`, … in contig order, writes other contigs unchanged and writes an AGP mapping each output sequence to its input coordinates. Given `FASTA TSV -o OUT`, it writes `OUT` and an AGP beside it. Given `--results RESULTS -a NAME`, the input FASTA comes from the run record (`dnadis_run.json`), the rows from `<name>/<name>.misjoins.tsv` (or `--tsv EDITED.tsv`), and the outputs are `<name>.broken.fasta.gz` and `<name>.broken.agp` in the assembly's folder, where `dnadis scaffold` finds them; this form takes no FASTA, TSV, `-o` or `--agp`. With no rows to apply it writes nothing and removes the broken FASTA and AGP of an earlier run, so that `dnadis scaffold` uses the input FASTA.

### Summary tables

| File | Description |
|------|-------------|
| `*.contig_summary.tsv` | Per-contig classification with metrics |
| `*.gaps.bed` | Scaffold gaps (runs of ≥10 N) in the input sequences, 0-based half-open (written only when the input has gaps) |
| `*.evidence_summary.tsv` | Synteny evidence per contig × reference |
| `*.segments.tsv` | Individual synteny segments |
| `*.macro_blocks.tsv` | Aggregated synteny macro-blocks |
| `*.ref_lengths.tsv` | Reference chromosome lengths, kind, and telomeres at each end |
| `*.cobionts.tsv` | Detailed cobiont summary with taxonomic lineage (if cobionts detected) |
| `*.rdna_annotations.tsv` | rRNA sub-feature annotations in TSV format (produced by default; skip with `--skip-rdna-consensus`) |
| `*.rdna_arrays.tsv` | rDNA array locations per contig (produced when arrays are detected; skip with `--skip-rdna-consensus`) |
| `*.satellites.bed` | Satellite arrays left out of the GC behind `gc_deviation`, on contigs with a reference assignment or of chromosome length; 0-based half-open, with a `.json` cache record (removed by a run with `--no-gc-satellite-mask`) |

### GFF3 outputs

| File | Description |
|------|-------------|
| `*.rdna_annotations.gff3` | Hierarchical rRNA gene annotations with 18S, 5.8S, 25S, ITS1, ITS2 sub-features (produced by default; skip with `--skip-rdna-consensus`) |

### Multi-assembly outputs

Produced in the top-level output directory when ≥2 assemblies complete. File names are prefixed with `--comparison-name` (default: `comparison`):

| File | Description |
|------|-------------|
| `{prefix}_summary.tsv` | Per-assembly classification counts, contiguity (N50, contig N50 between scaffold gaps, `n_gaps`), per-chromosome state tallies (`n_chr_t2t`, `n_chr_gapped`, …), chromosomes with a collapsed copy (`n_chr_collapsed`), single-copy depth and `collapsed_bp` (with `--reads`) and BUSCO completeness scores (S/D/F/I/M) for chromosome-length and other contig sets |
| `{prefix}_chromosome_completeness.tsv` | Per-reference-chromosome coverage, contiguity state (T2T, gapped, single, split, fragments only, absent), scaffold gaps and collapsed copies (`n_collapsed`) across all assemblies (nuclear chromosomes only; `ref_id` as spelled in the reference FASTA) |
| `{prefix}_chromosome_depth_hist.tsv` | Read depth of every mosdepth window (`--depth-window-size`) on each assembly's chromosome contigs, binned up to 3× the median window depth plus an overflow bin, for the comparison report's Read Depth plot (with read depth only; see [docs/output_formats.md](docs/output_formats.md#chromosome_depth_histtsv)) |
| `{prefix}.comparison_report.html` | Interactive HTML comparison report with gt tables summarizing classification, scaffolding (with `--scaffold`) and BUSCO results across assemblies; with scaffolded inputs, it adds contig N50 and gap counts |
| `sister_anchoring/sister_anchoring.tsv` | Per-contig decisions of the sister-assembly anchoring pass (`--sister-anchoring`); see [docs/output_formats.md](docs/output_formats.md#sister_anchoringtsv) |

### Key columns in `contig_summary.tsv`

| Column | Description |
|--------|-------------|
| `contig` | New contig name (with chromosome assignment) |
| `original_name` | Original contig name from input FASTA |
| `classification` | Category: chrom_assigned, chrom_fragment, chrom_unassigned, organelle_complete, organelle_partial, organelle_fragment, rDNA, cobiont, circular_element, haplotypic_duplication, false_duplication, extra_copy, redundant, unplaced |
| `insdc_role` | INSDC role: `chromosome`, `unlocalized` (chromosome fragments and pieces of split copies), `unplaced`, `organelle` or `removed` (haplotypic and false duplications, cobionts, organelle fragments) |
| `classification_confidence` | Confidence level: high, medium, or low |
| `reversed` | Whether contig was reverse-complemented |
| `cobiont_taxid` | NCBI taxonomy ID (for cobionts) |
| `cobiont_sci` | Scientific name (for cobionts) |
| `assigned_ref_id` | Best-matching reference chromosome |
| `n_gaps`, `gap_bp` | Scaffold gaps (runs of ≥10 N) in the input sequence, and their total bp |
| `ref_gene_proportion` | Fraction of reference chromosome genes aligned to this contig (0.0-1.0) |
| `genes_per_Mbp` | Gene density (aligned reference genes per Mbp of query sequence) |
| `depth_mean` | Mean read depth (if `--reads` provided) |
| `depth_median` | Median read depth (if `--reads` provided) |
| `depth_std` | Standard deviation of read depth (if `--reads` provided) |
| `depth_breadth_1x` | Fraction of bases with ≥1x coverage (if `--reads` provided) |
| `depth_breadth_10x` | Fraction of bases with ≥10x coverage (if `--reads` provided) |
| `depth_ratio` | Median read depth ÷ single-copy depth (if `--reads` provided) |
| `collapsed_bp` | bp at ≥ 1.5× single-copy depth: copies assembled as one, or amplified sequence (if `--reads` provided) |

For complete column documentation for all TSV files, see [docs/output_formats.md](docs/output_formats.md).

### Visualization

Enabled by default; skip with `--skip-plot` (requires R with ggplot2 and related packages, plus rmarkdown + pandoc).

| File | Description |
|------|-------------|
| `*.assembly_report.html` | HTML report per assembly with all plots (chromosome overview, classification bar, read depth overview, cobiont table); with scaffolded input, the summary adds contig N50 and gap counts and the contiguity view shows gapped chromosomes. Self-contained by default (all resources embedded). Use `--no-self-contained-html` to produce HTML + companion `*_files/` directory for faster rendering. |
| `*.chromosome_overview.pdf` | Multi-panel plot showing contig composition, subgenome support, and alignment identity (exported from the assembly report) |
| `*.depth_overview.pdf` | Read depth visualization by classification and chromosome (if `--reads` provided; exported from the assembly report) |

## Classification Pipeline

Reference preparation runs first: read reference genome, compute GC statistics, prepare organelle/rDNA references, and (in protein mode) extract proteins from GFF3. Then the per-assembly pipeline runs these phases, grouped as evidence (1–11), classification (12), annotation (13–15), scaffolding (16) and outputs (17–18):

| Phase | Description |
|-------|-------------|
| 1 | **Read query assembly** — parse FASTA, compute contig lengths and GC, and record scaffold gaps (N runs) in `*.gaps.bed` |
| 2 | **Read depth analysis** — align reads and compute per-contig depth metrics (optional, requires `--reads`). Read alignment needs only the assembly, so it runs first (with `--cluster`, beside the next phases); the depth columns are attached after classification |
| 3 | **Synteny analysis** — protein mode (miniprot) or nucleotide mode (minimap2); chain alignments into synteny blocks and identify chromosome candidates |
| 4 | **Organelle detection** — BLAST against chrC/chrM references (skip with `--skip-organelles`) |
| 5 | **rDNA detection** — BLAST against rDNA reference; only non-chromosome contigs can become `rDNA`, but with the consensus step on every contig is searched, since chromosome-level assemblies carry their arrays on chromosomes (skip with `--skip-rdna`) |
| 6 | **Chromosome debris detection** — high-coverage, high-identity matches to assembled chromosomes (minimap2) |
| 7 | **Cobiont detection** — centrifuger taxonomic classification with two-gate filtering (score ≥1000, coverage ≥0.50; requires `--centrifuger-idx`) |
| 8 | **Reference homology of remaining contigs** — reference coverage and protein hits of contigs no earlier phase classified |
| 9 | **Gene count statistics** — compute gene proportion metrics (if GFF3 provided) |
| 10 | **Orientation determination** — determine strand for chromosome contigs based on synteny votes |
| 11 | **Telomere detection** — scan contig ends for telomeric repeats; the reference sequence ends are scanned once during reference preparation (skip both with `--skip-telomeres`) |
| 12 | **Classification** — assign all contigs to categories with confidence levels; rename contigs to reference-based names (e.g., `chr1A`, `chr1A_f1`, `contig_1`); then attach read depth, re-pick organelle genomes by depth, fill the own-assembly copy columns, sort copies into copy classes (testing allelic copies against assembly duplicates with the reads at the bases where they differ) and estimate heterozygosity |
| 13 | **Rearrangement detection** — identify contigs with evidence from multiple reference chromosomes (protein mode: events of several genes; translocations and fusions with a homeolog partner `low`), and fissions: one reference chromosome held by complete chromosomes with telomeres at both ends |
| 14 | **rDNA consensus building** — build species-specific 45S rDNA consensus and annotate rRNA sub-features (skip with `--skip-rdna-consensus`) |
| 15 | **BUSCO completeness evaluation** — compleasm run once on the full assembly, reported for chromosome-length and other contigs (optional, requires `--compleasm-lineage`; skip with `--skip-compleasm`) |
| 16 | **Reference-guided scaffolding** — order and orient contigs into chromosome-scale pseudomolecules with AGP output (optional: `dnadis scaffold`; not run by `dnadis assess`) |
| 17 | **Write FASTA outputs** — classified FASTA files (chromosomes, organelles, rDNA, etc.) |
| 18 | **Write summary TSV** — per-contig classification table, evidence summaries, and visualizations |

`dnadis assess` follows the phases with the misjoin calls, once every assembly (and the sister-anchoring pass) has finished, and with `--break` the split of the contigs (see [Finding and breaking misjoins](#finding-and-breaking-misjoins)). It writes the run record `dnadis_run.json` when it starts and again when it ends.

## rDNA Consensus and Annotation

By default, the tool builds a species-specific consensus 45S rDNA sequence from the query assembly and uses it to annotate ribosomal RNA genes with accurate sub-feature boundaries. This step runs automatically unless `--skip-rdna-consensus` is set.

**Pipeline:**
1. Extract rDNA array regions from the assembly using BLAST against a reference 45S sequence (hits are joined across hit-free stretches up to the largest expected repeat unit, so an array including its IGS is one region)
2. Detect the repeat period as the most common distance between recurrences of the same k-mer within array regions, within the expected repeat unit range (5–25 kb; 30–60 kb with `--rdna-ref human`)
3. Cluster individual copies and select a consensus representative (an even sample of 300 copies along the arrays when there are more, so a fully assembled NOR does not give cd-hit-est and MAFFT thousands of units)
4. Annotate rRNA sub-features (18S, 5.8S, 25S/28S) and internal transcribed spacers (ITS1, ITS2) using Infernal/cmscan with Rfam covariance models (or the reference's feature TSV, see below); the consensus is rotated to start at 18S, since a copy cut from the array at any point can split a gene across its ends
5. Annotate every contig with the consensus; hits covering none of the transcribed region (18S to 25S/28S) are not loci, since the IGS of some species (Alu, L1 and other repeats in mammals) shares sequence with the rest of the genome. Write GFF3 file with hierarchical feature structure (rRNA_gene parent with rRNA and ITS children)
6. Reclassify contigs that are mostly rDNA (array span ≥ `--rdna-min-cov` of the contig) as `rDNA`, including chromosome fragments; chromosome-length contigs with a reference assignment are not reclassified

**rDNA references:** `--rdna-ref` takes a FASTA file or the name of a bundled 45S unit (`dnadis/data/rdna/`):

| Name | Sequence | Expected repeat unit |
|---|---|---|
| `arabidopsis` (default) | *Arabidopsis thaliana* Col-0 45S, CP002686.1:14195483-14204860 (9.4 kb) | 5–25 kb |
| `human` | human 45S transcribed region, 5′ETS to 3′ETS of KY962518.1 (13.3 kb, positions 1–13,332) | 30–60 kb |

The human reference leaves out the intergenic spacer of KY962518.1 (about 31 kb), which carries Alu, L1 and other repeats found throughout the genome. The 45S region is conserved enough for the Arabidopsis unit to find rDNA in other plants; a reference from a closer species finds more of it. The expected repeat unit range bounds period detection and region joining in the consensus step; a FASTA file given by path uses the 5–25 kb range unless `--rdna-unit-range` sets another (e.g. `30000-60000` for a mammalian unit).

The consensus step needs the positions of the rRNA genes on the consensus: hits that cover none of 18S to 25S/28S are not counted as rDNA loci. Infernal finds them when it is installed. Otherwise they are carried over from the reference's sub-feature TSV by aligning the reference to the consensus: the bundled TSV for a bundled reference, or `--rdna-ref-features` for your own (columns `feature`, `start`, `end`, 1-based inclusive, for the first sequence of the FASTA; a header row is skipped). A FASTA of your own with neither Infernal nor `--rdna-ref-features` stops the run at startup unless `--skip-rdna-consensus` is set. A mistyped `--rdna-ref` stops it too.

**rDNA span coverage:** the probe often does not align across the IGS, so the matched bp underestimate how much of a contig is rDNA array. Coverage is instead the summed length of array spans: walking the contig from the first rDNA hit, a span extends to the next hit if the hit-free stretch between them is at most one repeat unit (the period from step 2) and splits otherwise, so unique sequence between separate arrays is not counted. With `--skip-rdna-consensus` (or if no consensus is built), chromosome fragments are still reclassified the same way using the seed BLAST hits, with the period detected from them.

**Sub-feature annotation:**
Uses Infernal covariance models from Rfam 15.0 for structure-based rRNA boundary detection. Provides accurate gene boundaries based on conserved secondary structure. Bundled models (5S, 5.8S, 18S, 28S) are stored in `dnadis/data/rfam/euk-rrna.cm` and automatically pressed (indexed) on first use.

**Output files:**
- `*.rdna_annotations.gff3`: Hierarchical GFF3 with proper Sequence Ontology terms (SO:0001637 for rRNA_gene, SO:0000252 for rRNA, SO:0000635 for ITS)
- Each rRNA locus includes properly nested child features for 18S, ITS1, 5.8S, ITS2, and 25S (or 28S)

**Dependencies:**
- Required: BLAST+ (makeblastdb, blastn) for locus detection
- Required: [Infernal](http://eddylab.org/infernal/) for sub-feature annotation (included in the recommended conda environment)

**Use cases:**
- Locate nucleolar organizer regions (NORs) on chromosomes
- Quantify rDNA copy number across the genome
- Generate species-specific probe for improved rDNA detection
- Annotate rRNA gene boundaries for downstream analysis

## Contig Classification Categories

| Category | Description |
|----------|-------------|
| `chrom_assigned` | Chromosome-length contig assigned to a reference chromosome via synteny |
| `chrom_fragment` | Sub-chromosome-length contig with a passing reference assignment — unique chromosomal sequence too short to be a full chromosome. Grouped with chromosomes in `chrs.fasta.gz` and the per-subgenome FASTAs, and scaffolded against the reference. A fragment that copies a longer placed contig (its reference footprint ≥80% contained at high identity, or one window of an assembled chromosome covering it) becomes a copy class instead; it leaves `chrs` only as a haplotypic or false duplication. Its BUSCOs count with the other contigs, not the chromosome-length ones |
| `chrom_unassigned` | Chromosome-length contig without reference assignment (novel or failed synteny gates) |
| `organelle_complete` | One contig holds the organelle genome (chrC or chrM): it covers ≥ `--organelle-min-ref-cov` of the reference, ≥ `--organelle-min-cov` of the contig aligns, and its length is within the organelle's min/max ratio to the reference; a chrC contig's ends must also meet on the reference (`--chrC-max-end-gap`), whether or not the assembler marked it circular. Candidates are ranked whole circles first (chrC: no reference sequence missing where the ends meet; chrM: marked circular), then by length closest to the reference; the others become `organelle_fragment` |
| `organelle_partial` | When no single contig passes, the fewest contigs (each ≥ `--organelle-min-cov` aligned) that together cover ≥ `--organelle-set-min-ref-cov` of the reference, named `chrM_1`, `chrM_2`, … in selection order. Written to `*.organelles.fasta.gz` |
| `organelle_fragment` | Other contig with ≥50% of its length aligned to an organelle reference; each contig is assigned to the organelle it matches best (aligned fraction × identity) |
| `rDNA` | Contig made up mostly of 45S rDNA: seed BLAST coverage ≥ `--rdna-min-cov`, or rDNA array span coverage ≥ `--rdna-min-cov` after the consensus step (which can reroute `chrom_fragment`, copy-class and unplaced contigs). Named `contig_N`. If the contig also passed the synteny gate, `assigned_ref_id` is kept as a "homologous to chrN" annotation; this rests on rDNA similarity, which is shared between NORs. Written to `*.rdna.fasta.gz` and not scaffolded unless `--scaffold-rdna-contigs`. |
| `cobiont` | Sequence from a co-occurring organism (symbiont, commensal, etc.) |
| `haplotypic_duplication` | Copy of a chromosome region (≥80% of the contig in one window, ≥ `--haplotig-min-identity` 0.97) carrying the other haplotype: the contig at ≤0.75× single-copy depth and the contig plus its region at ≤ `--haplotig-max-depth-sum` (1.3×), since an allelic pair carries one chromosomal depth between its copies; the reads at the bases where the copies differ must not show assembly errors. A `chrom_fragment` becomes one only when its region lies on a contig assigned to its own reference chromosome (half-depth gametologs and paralogs also meet the depth rules) |
| `false_duplication` | Copy of a chromosome region that is the same sequence: at the bases where the copies differ, the pooled reads of both copies carry one base only (assembly errors); or the contig below 0.3× (its reads went to the other copy); or ≥99.9% identical without a read verdict |
| `extra_copy` | Copy of a chromosome region with the contig at >0.75× (segmental duplication, extra homeolog, collapsed repeat), or at haplotype depth beside a full-depth region (a third copy, or a paralog below the identity floor) |
| `redundant` | Copy of a chromosome region whose kind the evidence does not decide: no read depth, no depth over the region, or (for a `chrom_debris`) no single window of a chromosome contig holding it |
| `unplaced` | Unique sequence with no chromosome placement (with or without reference homology) |

## Classification Confidence Levels

Each contig is assigned a confidence level (`high`, `medium`, or `low`) indicating the reliability of its classification based on multiple lines of evidence.

**Mode-dependent criteria**: Confidence scoring for `chrom_assigned` and `unplaced` categories differs between protein and nucleotide synteny modes to account for the different types of evidence available.

### Confidence Criteria by Category

| Classification | High | Medium | Low |
|----------------|------|--------|-----|
| **chrom_assigned** (protein mode) | Gene proportion ≥20% AND GC deviation <2σ | Gene proportion 10-20% OR GC deviation 2-3σ | Gene proportion <10% OR GC deviation >3σ |
| **chrom_assigned** (nucleotide mode) | Ref coverage ≥30% AND identity ≥50% AND GC deviation <2σ | Ref coverage 10-30% OR GC deviation 2-3σ | Ref coverage <10% OR identity <50% OR GC deviation >3σ |
| **chrom_fragment** | Identity ≥80% AND GC deviation <2σ | Identity 50-80% OR GC deviation 2-3σ | Identity <50% OR GC deviation >3σ |
| **chrom_unassigned** | — | GC deviation <2σ | GC deviation ≥2σ |
| **organelle_complete** | Reference coverage ≥98% | Reference coverage < 98% | — |
| **organelle_partial** | — | Always | — |
| **organelle_fragment** | — | Contig aligned ≥60% | Contig aligned <60% |
| **rDNA** | Coverage ≥80% AND identity ≥95% | Coverage 50-80% OR identity <95% | Coverage <60% |
| **cobiont** | Coverage ≥80% OR GC deviation >2σ | Coverage 50-80% | Coverage <50% |
| **haplotypic_duplication**, **false_duplication** | Decided by the reads at the bases where the copies differ | Depth alone | No read depth |
| **extra_copy** | — | Always | — |
| **redundant** | — | — | Always |
| **unplaced** (protein mode) | Reference coverage ≥80% OR ≥5 protein hits | Coverage 50-80% OR 2-5 protein hits | No evidence, or GC deviation >3σ AND no synteny |
| **unplaced** (nucleotide mode) | Reference coverage ≥80% | Coverage 50-80% | No evidence, or coverage <55% OR GC deviation >3σ |

### Evidence Factors

**Gene proportion** (`ref_gene_proportion`) [protein mode only]: Fraction of reference chromosome genes aligned to the query contig (e.g., 0.85 = 85% of reference genes found on this contig). Higher values indicate stronger synteny support. This metric assesses completeness relative to the reference chromosome.

**Reference coverage** (`ref_coverage`) [both modes]: Fraction of reference chromosome spanned by aligned segments (0.0-1.0). In nucleotide mode, this is the primary metric for assessing chromosome assignment quality.

**Synteny score** (`synteny_score`) [mode-dependent]: Summary score for assignment strength, computed differently by mode:
- Protein mode: `min(1.0, gene_proportion × 2)` — normalized gene proportion
- Nucleotide mode: `min(1.0, ref_coverage)` — directly uses reference coverage

**GC deviation**: How many standard deviations (σ) the contig's GC content differs from a GC baseline. Large deviations may indicate cobionts or unusual sequences.
- For `chrom_assigned`: compared to reference nuclear genome GC (validates synteny-based assignment)
- For all other categories: compared to assembly chromosome GC (more appropriate for divergent genomes where the assembly may differ significantly from the reference)

**Coverage**: Fraction of contig covered by alignments (0.0-1.0). Higher coverage indicates more complete matches.

**Identity**: Alignment identity (0.0-1.0). Values ≥0.95 indicate very high sequence similarity. In nucleotide mode chain identity is gap-compressed, and identity <0.80 lowers the confidence of `chrom_assigned` and `chrom_fragment` contigs (<0.85 gives `chrom_fragment` medium).

**Protein hits** [protein mode only]: Number of unique reference protein-coding genes with miniprot alignments to the contig.

## Thresholds

### Chromosome assignment

**Common thresholds (both modes):**

| Parameter | Default | Description |
|-----------|---------|-------------|
| `--assign-min-frac` | 0.10 | Min synteny coverage of contig |
| `--assign-min-ratio` | 1.25 | Min best/second score ratio |
| `--min-span-frac` | 0.20 | Min span fraction of contig |
| `--min-synteny-span` | 50000 | Min absolute synteny-block span in bp (also the minimum span of a rearrangement call on the contig, which must cover at least half as much reference as contig; protein-mode calls also need ≥ 3 genes) |

**Protein mode specific:**

| Parameter | Default | Description |
|-----------|---------|-------------|
| `--assign-minlen-protein` | 150 | Min target span (bp) for protein-anchor synteny block building |
| `--miniprot-min-genes` | 3 | Min unique genes for assignment |
| `--miniprot-min-segments` | 5 | Min synteny segments for protein mode |

**Nucleotide mode specific:**

| Parameter | Default | Description |
|-----------|---------|-------------|
| `--assign-minlen` | 10000 | Min alignment span for nucleotide synteny block building |
| Min segments | 1 | Hardcoded (nucleotide mode requires ≥1 segment) |

All gate criteria must be satisfied for chromosome assignment (AND logic). The segment count threshold differs: protein mode requires ≥5 segments (configurable), while nucleotide mode requires ≥1 segment (hardcoded) because perfect full-length alignments produce fewer segments.

### Nuclear chromosome names

Reference sequences count as nuclear chromosomes when their IDs (any case of the `chr` prefix) match one of:

| Form | Examples |
|------|----------|
| Numbered chromosome | `chr1`, `Chr12` |
| Numbered chromosome with a subgenome or species suffix | `chr1A`, `chr5P`, `Chr12Dt` |
| Sex chromosome | `chrX`, `chrY`, `chrZ`, `chrW`; `chrU` and `chrV` when the reference has both |

`--ref-id-pattern` replaces these presets. Other sequences (unplaced scaffolds such as `chrUn_*` or `*_random`, unlocalized contigs) are `other` in `ref_lengths.tsv` and are left out of chromosome assignment, completeness and contiguity. Sex chromosomes take no subgenome suffix and are not homeologs of each other. The chromosome-size default for `--chr-like-minlen` (25% of the smallest nuclear chromosome) uses autosomes only, so a short Y or W does not lower it. Sex chromosome names need the `chr` prefix: in a reference numbered `I, II, III…`, a bare `X` is chromosome 10. A reference with `chr`-prefixed Roman numerals (`chrI`, `chrII`, … `chrXVI`) has no sex-chromosome preset, since `chrV` and `chrX` are chromosome numbers there; use `--ref-id-pattern` for such references.

### Organelle references

Every organelle sequence in the reference FASTA is used as an organelle reference, recognised by its ID (any case):

| Organelle | Names |
|-----------|-------|
| Chloroplast (plastid) | `chrC`, `chrPt`, `Pt`, `cpDNA`, `ptDNA`, `plastid`, `plastome`, `chloroplast`, `chrChloroplast`, `chrPlastid`; bare `C` when the nuclear chromosomes are named `1, 2, 3…` or `I, II, III…` |
| Mitochondrion | `chrM`, `chrMt`, `Mt`, `mtDNA`, `mito`, `mitochondrion`, `mitochondria`, `mitochondrial`, `mitogenome`, `chrMitochondrion`, `chrMito`; bare `M` under the same rule as `C` |

A sequence whose ID is not in the list counts when its FASTA description names one organelle and says `complete genome` or `complete sequence`, as NCBI organelle records do (e.g. `>NC_008602.1 Sorghum bicolor chloroplast, complete genome`).

In a reference with several species or subgenomes (nuclear chromosomes `chr1A`, `chr1P`, `chr1T`…), an organelle name followed by one of those suffixes, directly or after `_`, `.` or `-`, is that species' reference: `chrCA`, `chrC_P`, `Pt.T`, `Mt-A`. An organelle sequence without such a suffix is still used, without a species. Each organelle contig is assigned to the reference it matches best; `organelle_ref` in `contig_summary.tsv` names it (e.g. `chrC_A`) and `organelle_ref_margin` gives its identity margin over the next species' reference of that organelle. When several sequences match the same organelle and species, the longest is used and the log names the others. `--chrC-ref`/`--chrM-ref` replace the organelle's sequences from `--ref`; species suffixes in those files are read the same way.

### Organelle detection

| Parameter | Default | Description |
|-----------|---------|-------------|
| `--organelle-min-ref-cov` | 0.95 | Min fraction of the reference covered by one contig (`organelle_complete`; chrC positions counted once, see below) |
| `--organelle-min-cov` | 0.90 | Min fraction of the contig aligned (`organelle_complete`, `organelle_partial`) |
| `--organelle-set-min-ref-cov` | 0.90 | Min combined reference coverage of an `organelle_partial` set |
| `--chrC-min-len-ratio` | 0.90 | Min contig/reference length for a complete chrC |
| `--chrC-max-len-ratio` | 1.50 | Max contig/reference length for a complete chrC (longer contigs are concatemers) |
| `--chrC-max-end-gap` | 1000 | Max reference bp between the two ends of a chrC contig (linear or marked circular) for a complete chrC (see below) |
| `--organelle-layout` | refseq | How complete organelles are written: `refseq`, `reference` or `assembled` (see below) |
| `--chrM-min-len-ratio` | 0.50 | Min contig/reference length for a complete chrM (a reference can carry repeat copies the assembly collapses) |
| `--chrM-max-len-ratio` | 3.00 | Max contig/reference length for a complete chrM (mitogenome size varies within a species, and an assembly can walk the repeat-mediated recombination graph) |
| `--organelle-same-genome-identity` | 0.99 | Min identity at which complete candidates count as one genome (see below) |
| `--chrM-master-circle` | off | `auto`: write chrM as one circle built from every chrM contig (see **chrM master circle** below); needs scipy |
| `--chrM-circle-min-ratio` | 1.2 | With `auto`, min length ratio of a complete chrM contig to the reference for building the circle (partial sets always get one) |
| `--chrM-circle-max-input-ratio` | 4.0 | With `auto`, no circle when the chrM contigs total more than this x the reference (more than one mitogenome's worth assigned, e.g. nuclear copies) |
| `--organelle-graph-k` | 1001 | k of the chrM graph (odd): repeats of at least k bp collapse into one node |
| `--organelle-repeat-max-div` | 0.01 | Repeat copies in the chrM graph that differ by at most this fraction are made identical |

Reference coverage is the merged BLAST subject intervals over the reference length. For chrC, each contig position counts once (alignments taken longest first, each keeping only contig and reference positions not yet used): the inverted repeats of a plastome match both reference copies, so a contig with one copy partly missing would otherwise cover the whole reference. Not for chrM, where assemblies collapse repeat copies the reference carries and only their cross-matches cover the reference. A chrC contig, linear or marked circular by the assembler, is complete only when its two ends meet on the circular reference: the reference between the positions its last and first bases align to, less up to 1 kb of unaligned sequence at its ends (more may be chimeric), is at most `--chrC-max-end-gap`; alignments shorter than 1 kb are not used as ends. A plastome assembled linear can stop a few kb short of closing and still cover more than 95% of the reference. Contigs flagged circular pass. When the ends overlap, the contig is trimmed to one copy, from its first aligned base to the position that aligns where that base does; the copy is written as `chrC` and the whole contig goes to `*.organelle_fragments.fasta.gz` as `chrC_untrimmed` (`chrC_concatemer` when it holds two or more copies). An overlap longer than `--chrC-max-end-gap` counts only when one copy fits within the length limits, since sequence at a contig end that aligns elsewhere can mimic one. Complete chrC candidates rank whole circles first: those missing reference sequence where their ends meet (a gap up to `--chrC-max-end-gap`, or unaligned end sequence in its place) rank after contigs whose ends meet exactly or overlap, whatever the assembler's circular mark; a sample's plastome can differ in length from a reference of another species, so length alone can favour a contig that is missing sequence. chrM candidates, whose ends are not tested, rank marked circular first; those within 0.5% of the reference length of the closest one to the reference rank by the least sequence repeated at their ends, the rest by length closest to the reference. A sample can contain the organelle genome of another species (a second plant in the culture, contamination) whose contigs also pass; when complete candidates are less than 99% identical to each other (over their best non-overlapping alignments), they are grouped into genomes. With `--reads`, the genome whose contigs hold the most read bases (median depth × length) is used; the other species' organelles are at lower depth even when they assembled as well. Without reads, the genome with the most organelle sequence is used if it has at least twice as much as the next; otherwise all candidates are ranked together and the log warns. Set-aside candidates become `organelle_fragment`, and the log names them. When no chrC contig passes but one covers the reference at more than `--chrC-max-len-ratio` (a tandem concatemer), one unit is cut from it. The period is the distance between successive occurrences of the same reference positions along the contig. Each one-period window starting at the reference start is tested like a complete contig (when none fits in the contig, windows starting at other reference positions), and must align mostly on one strand (head-to-head copies are not cut). The unit is written as `chrC` to `*.organelles.fasta.gz`, with its coordinates in the `organelle_unit` column; the whole contig goes to `*.organelle_fragments.fasta.gz` as `chrC_concatemer`. Mitochondrial contigs are not cut: a long one walks the repeat-mediated recombination graph rather than repeating one unit. A concatemer is cut only if its genome holds at least half of the sequence assigned to the organelle. An oversized contig that is not cut can still be the only member of an `organelle_partial` set. How organelles are written is set by `--organelle-layout`. With `refseq` (the default), a circular plastome (a circular contig, a cut or trimmed unit, or a linear chrC contig whose ends meet with no gap or overlap) is laid out as RefSeq plastomes are: it starts at the first base of the large single-copy region (LSC), at the end next to *psbA*, and reads LSC, IRb, SSC, IRa, with *psbA* on the minus strand. In a random sample of 90 RefSeq land-plant plastomes, 70 start exactly there and most others within 100 bp. The inverted repeats are found on the contig itself (shared 31-mers, at least 2 kb) and *psbA* with miniprot and bundled D1 proteins (`dnadis/data/psba`). The plastome reference is put in the same layout, so BLAST coordinates and the fallback below follow it. A plastome whose inverted repeats or *psbA* are not found, or with *psbA* in the inverted repeats (some ferns), takes the reference layout instead: the reference's strand (the one most of the contig aligns to, over non-overlapping alignments) and, for a circle, its start (the position aligned to the reference's first base). Mitochondria and linear contigs always take the reference layout; partial set members are only oriented. `--organelle-layout reference` uses the reference layout for every organelle, with the reference as given; `assembled` writes them as the assembler did. The small single-copy region (SSC) is never changed: a plastome exists as two isomers with the SSC in either orientation, and an assembly holds one of them. `organelle_ssc` in `contig_summary.tsv` says whether it is the reference's isomer; `organelle_origin` and `organelle_layout` give the contig position written first and how it was chosen. Apart from choosing between genomes, read depth is not used: when an assembly holds many copies of an organelle genome, reads split between them. `organelle_ref_cov`, `organelle_query_cov`, `organelle_identity` and `organelle_len_ratio` in `contig_summary.tsv` show how close each organelle contig came, and the log names the best contig when an organelle is not called.

#### chrM master circle

A plant mitogenome recombines across its repeats, and an assembler's chrM contig is one walk through the resulting repeat graph: it can pass single-copy sequence twice, stop inside a repeat, or leave the genome split over several contigs (an `organelle_partial` set). With `--chrM-master-circle auto`, dnadis builds one circle that holds every supported base once and each repeat as often as the graph and the reads need, when the chrM call is a partial set or its contig is longer than `--chrM-circle-min-ratio` x the reference. The input is every contig assigned to chrM (`organelle_complete`, `organelle_partial` and `organelle_fragment`, minus another genome's contigs). In a de Bruijn graph of those contigs (k = `--organelle-graph-k`), each repeat of at least k bp becomes one node, and contigs that end inside a repeat join the other copy's continuation. Repeat copies within `--organelle-repeat-max-div` of each other are made identical first. With `--reads`, the reads whose primary alignment is on these contigs (from the depth alignment, in phase 12) are mapped to the nodes, with the assembly's plastome as a decoy: node depth gives each repeat's copy number, nodes of 5 kb or more below 0.15x the median node depth are removed (unsupported sequence, such as another haplotype's insertion), and nodes below 0.5x are optional. Without reads (or with `--skip-depth`, unless the reads are given aligned), every node is required; when no circle passes them all, sequence found only in `organelle_fragment` contigs (such as a nuclear end of a chimeric fragment) is made optional. An aligned `--reads` BAM or CRAM is read directly (without an index, whole); a file that cannot be read or mapped leaves the circle without read support. With `--reads-type sr`, read alignments of 100 bp or more count toward node depth (1 kb for long reads). The integer program gets 20 minutes; a graph that takes longer gets no circle. The circle is the shortest closed walk that visits every required node (an integer program solved with scipy's HiGHS), oriented and rotated to the reference. It is written as `chrM` to `*.organelles.fasta.gz`, and the contig it is attached to (the complete chrM contig, or the first partial set member) goes whole to `*.organelle_fragments.fasta.gz` as `chrM_walk`; the other partial members become `organelle_fragment`. The `organelle_graph` column of `contig_summary.tsv` describes the circle, and `*.chrM_graph.nodes.tsv` and `*.chrM_graph.junctions.tsv` list the nodes (length, input copies, read depth, copy-number cap, visits, status) and the links with the reads that span them. The result is cached in `<name>_classification/organelle_graph/` and reused while the contigs, reference, settings and read alignment are unchanged; a rerun whose read alignment was removed (`--no-keep-depth-bam`) uses the cached circle, or keeps the contigs as called. When no circle is built (no closed walk, inputs over `--chrM-circle-max-input-ratio` x the reference), the log says why and the chrM call stays as assembled. Design and validation: `dev/docs/organelle-master-circle.md`.

### Cobiont detection

| Parameter | Default | Description |
|-----------|---------|-------------|
| `--cobiont-min-score` | 1000 | Min centrifuger score (~1kb matching sequence with k=31) |
| `--cobiont-min-coverage` | 0.50 | Min query coverage (low coverage may indicate conserved genes rather than a true cobiont) |

Cached centrifuger results (`centrifuger_results.tsv`) are reused only when `centrifuger_results.tsv.inputs` records the SHA-1 of the screened FASTA and the index prefix now in use; results without that record are reused when they name exactly the contigs screened now.

### Copies and debris detection

| Parameter | Default | Description |
|-----------|---------|-------------|
| `--chr-debris-min-cov` | 0.80 | Min coverage vs chromosomes |
| `--chr-debris-min-identity` | 0.98 | Min gap-compressed identity vs chromosomes (primary alignments) |
| `--fragment-debris-min-identity` | 0.98 / 0.90 | Min chain identity vs the reference for a contained fragment to become a copy rather than `chrom_fragment` (gap-compressed in nucleotide mode / amino-acid in protein mode) |
| `--haplotig-min-identity` | 0.97 | Min gap-compressed identity between a contig and the chromosome region it copies for `haplotypic_duplication`; lower it for haplotypes of a divergent hybrid |
| `--haplotig-max-depth-sum` | 1.30 | Max depth of the contig plus its region (relative to single-copy depth) for `haplotypic_duplication` |
| `--debris-min-cov` | 0.50 | Min coverage vs reference |

## Configuration Files

`dnadis` supports TOML configuration files for managing complex parameter sets and reproducible analysis workflows.

### Generating a config template

```bash
./dnadis.py assess --dump-config > my_config.toml
```

This creates a complete configuration file with all parameters of `dnadis assess` and their current default values. Edit this file to customize your analysis. `dnadis scaffold --dump-config` prints the keys of `scaffold`, which has no input keys.

### Using a config file

```bash
./dnadis.py assess --config my_config.toml
```

**Important:** Command-line arguments override config file values. This allows you to have a base configuration but adjust specific parameters via CLI:

```bash
# Use config but override threads
./dnadis.py assess --config my_config.toml -t 64
```

One config file serves every command: a key that a command does not take is skipped. `dnadis scaffold` skips the input keys (`ref`, `query`, `output_dir`, `reads`, ...), which come from the run record, and the `[misjoin]` keys (its fusion check uses the default parameters), and applies its other keys like command-line options: they replace the recorded settings, with a warning for each that differs (see [Scaffolding options](#scaffolding-options)). A section or key that dnadis does not read, including a misspelled one, logs a warning and is ignored.

The `[misjoin]` section holds the options of the misjoin step of `dnadis assess`: `skip_misjoin`, `break`, `break_min_confidence`, `sister_results`, `exclude_sister`, `derived`, `same_run_sisters`, and every `misjoin identify` parameter under its option name without the `--misjoin-` prefix, with underscores (`min_identity`, `flank`, `min_spanning`, ...). `ref_span_gate` and `hic_candidates` take true or false (the options are `--misjoin-no-ref-span-gate` and `--misjoin-no-hic-candidates`).

### Example config file

```toml
# Required
[required]
ref = "/path/to/reference.fasta"
query = "/path/to/assembly.fasta"
output_dir = "/path/to/output_directory"
ref_gff3 = "/path/to/reference.gff3"

# Common Options
[common]
threads = 32
plot = true
chr_like_minlen = 1000000

# Read Depth Analysis
[read_depth]
reads = "/path/to/reads.fastq.gz"
reads_type = "lrhq"
depth_target_coverage = 20.0
keep_depth_bam = true

# Reference Inputs For Classification
[reference_inputs]
centrifuger_idx = "/path/to/centrifuger/nt"
rdna_ref = "default"

# Misjoin calls (dnadis assess)
[misjoin]
break = true
break_min_confidence = "medium"
sister_results = ["/path/to/other_results"]

# Thresholds can be customized per section
[thresholds_chromosome]
assign_min_frac = 0.10
assign_min_ratio = 1.25
```

## Example Workflows

### Basic chromosome assignment (protein mode)

```bash
./dnadis.py assess \
    -r TAIR10.fasta \
    -q my_assembly.fasta \
    -o results/ \
    --synteny-mode protein \
    --ref-gff3 TAIR10.gff3 \
    -t 32

```

### Nucleotide mode for structural composition analysis

Use nucleotide mode when you want to detect chromosome-scale structural features like fusions, translocations, or homeologous exchanges. Nucleotide mode is the default and uses whole-genome nucleotide alignment; it is suitable for both within-species and cross-species comparisons.

```bash
./dnadis.py assess \
    -r reference.fasta \
    -q assembly.fasta \
    -o results/ \
    -t 32

```

Note: Nucleotide mode does not require `--ref-gff3`, but if provided, gene count statistics will be included in the output.

### Polyploid genome with cobiont screening

```bash
./dnadis.py assess \
    -r wheat_ref.fasta \
    -q wheat_assembly.fasta \
    -o results/ \
    --ref-gff3 wheat_ref.gff3 \
    --centrifuger-idx /path/to/centrifuger/nt \
    --rdna-ref default \
    -t 64

```

### Non-polyploid with subgenome suffix

```bash
./dnadis.py assess \
    -r rice_ref.fasta \
    -q rice_assembly.fasta \
    -o results/ \
    --ref-gff3 rice_ref.gff3 \
    --add-subgenome-suffix A

```

### Assess, review misjoins, scaffold

`dnadis assess` classifies the contigs and calls misjoins; `dnadis scaffold` then scaffolds the assessed assemblies in `results/scaffold/`.

```bash
# 1. Classify, and call misjoins from the other assemblies and the reads
#    (assemblies.tsv: path <tab> name <tab> reads)
./dnadis.py assess \
    -r reference.fasta \
    --ref-gff3 reference.gff3 \
    --fofn assemblies.tsv \
    -o results/ \
    -t 32

# 2. Review results/asm1/asm1.misjoins.tsv (with Hi-C contact maps where
#    available; with --hic and --assembly-agp in step 1, dnadis tests the
#    calls and the scaffold joins against Hi-C itself). To split at the
#    breaks that rest on sister assemblies alone as well as those reads confirm:
./dnadis.py misjoin break --results results/ -a asm1 --min-confidence medium

# 3. Scaffold, on asm1's broken contigs (where step 2 made breaks) and the
#    other assemblies' input contigs
./dnadis.py scaffold results/ -t 32
```

To break at the `high`-confidence breaks in the assessment run instead, add `--break` to step 1 (`--break-min-confidence medium` for the `medium` ones too); `misjoin break --results` then is not needed. To edit the calls first, give the edited copy of `asm1.misjoins.tsv` to `misjoin break --results results/ -a asm1 --tsv asm1.edited.misjoins.tsv`.

Step 3 produces `results/scaffold/<name>/<name>.chrs.scaffolds.fasta.gz` (chromosome pseudomolecules, plus chromosome contigs not joined into one) and `<name>.chrs.scaffolds.agp` (AGP 2.0 describing scaffold structure); `*.chrs.fasta.gz` keeps the contig-level chromosomes. If RagTag is installed, it is used for ordering; otherwise, the built-in scaffolder orders contigs by reference position. The scaffold run reuses the assessment's reference work, caches and read alignments (see [Scaffolding options](#scaffolding-options)).

### With read depth analysis (HiFi reads)

```bash
./dnadis.py assess \
    -r reference.fasta \
    -q assembly.fasta \
    -o results/ \
    --ref-gff3 reference.gff3 \
    --reads hifi_reads.fastq.gz \
    --reads-type lrhq \
    -t 32
```

### With pre-aligned BAM for depth analysis

```bash
./dnadis.py assess \
    -r reference.fasta \
    -q assembly.fasta \
    -o results/ \
    --ref-gff3 reference.gff3 \
    --reads aligned_reads.bam \
    -t 32
```

### Using configuration file with verbose logging

```bash
# Generate config template
./dnadis.py assess --dump-config > wheat_config.toml

# Edit wheat_config.toml to set paths and parameters

# Run with config and verbose logging
./dnadis.py assess \
    --config wheat_config.toml \
    --verbose \
    --log-file wheat_analysis.log
```

### With downsampled reads for faster depth analysis

```bash
./dnadis.py assess \
    -r reference.fasta \
    -q assembly.fasta \
    -o results/ \
    --ref-gff3 reference.gff3 \
    --reads hifi_reads.fastq.gz \
    --reads-type lrhq \
    --depth-target-coverage 20 \
    -t 32
```

### With BUSCO completeness evaluation

```bash
./dnadis.py assess \
    -r reference.fasta \
    -q assembly.fasta \
    -o results/ \
    --compleasm-lineage embryophyta \
    -t 32
```

Compleasm runs once on the whole assembly; its results are split into chromosome-length contigs (`chrom_assigned` + `chrom_unassigned`) and other contigs. Results appear in `*.assembly_report.html` and (in multi-assembly runs) in `comparison_summary.tsv`. The pipeline auto-detects compleasm from a `compleasm` conda environment, or you can pass `--compleasm-path` explicitly.

### Multi-assembly mode (file-of-filenames)

Analyze multiple assemblies against a shared reference. The TSV file has columns `path`, `name`, and optionally `reads` (one assembly per row):

```bash
# assemblies.tsv: path <tab> name [<tab> reads]
./dnadis.py assess \
    -r reference.fasta \
    --ref-gff3 reference.gff3 \
    --fofn assemblies.tsv \
    -o multi_output/ \
    --compleasm-lineage viridiplantae \
    -t 32
```

Cross-assembly outputs (`comparison_summary.tsv`, `comparison_chromosome_completeness.tsv`, `comparison.comparison_report.html`) are written to `multi_output/` once all assemblies complete. `assess` also calls misjoins on every contig of every assembly, with the other assemblies as sisters, once they are complete (`multi_output/<name>/<name>.misjoins.tsv`).

### Multi-assembly mode with SLURM cluster

```bash
./dnadis.py assess \
    -r reference.fasta \
    --ref-gff3 reference.gff3 \
    --fofn assemblies.tsv \
    -o multi_output/ \
    --cluster \
    --partition cpuq \
    --max-threads-dist 32 \
    --max-mem-dist 128
```

Assemblies run concurrently; each submits its own SLURM jobs for compute-intensive phases.

## Algorithm Details

### Synteny Mode Details

See [Synteny mode selection](#synteny-mode-selection) for an overview of the two modes.

#### Nucleotide mode chaining

Minimap2 alignments use permissive chaining parameters to create continuous chromosome-scale blocks:
- `--max-chain-skip=300`: Chain through repetitive regions
- `-z 10000,1000`: Tolerate long gaps in alignment chains
- `-r 50000`: Large bandwidth (50kb) to accommodate structural variations
- `--no-long-join`: No joining of chains across long gaps, so a short insert of another chromosome inside a contig keeps its own alignment instead of being bridged over

This permissive approach chains through homopolymer runs, tandem repeats, and ambiguous regions that would otherwise fragment alignments. The resulting megabase-scale blocks are suitable for chromosome classification and compositional analysis, balanced by downstream filtering (identity thresholds, minimum alignment length, gate filtering) to prevent spurious assignments. A cached PAF or pairwise macro_blocks TSV is reused only if it was made with the same minimap2 options (recorded in `<paf>.args` and `<tsv>.args`), so alignments from earlier versions are redone.

#### Protein mode pipeline

Miniprot alignments are:
1. Filtered by alignment quality and identity
2. Mapped to reference genomic coordinates via GFF3
3. Overlapping hits filtered by identity (keeps highest-identity hit at each position)
4. Chained into collinear synteny blocks
5. Aggregated per contig × reference chromosome
6. Scored and ranked for assignment

### Gate-based assignment

Contigs must satisfy ALL gate criteria to be assigned to a chromosome (AND logic). This prevents spurious assignments from single conserved genes, repetitive sequences, or low-complexity regions. See [Chromosome assignment thresholds](#chromosome-assignment) for the full parameter list and mode-specific defaults.

### Reference assignment scoring

In nucleotide mode, each contig is assigned to the reference chromosome with the highest reference span fraction: `ref_span_bp / ref_length`. This metric answers the biologically meaningful question — what fraction of the reference chromosome does this contig represent? — and is size-normalized, preventing the raw-score bias toward larger chromosomes that would otherwise skew assignments in translocation cases. The metric is computed directly in chain parsing from reference lengths extracted from the PAF file.

After initial assignment, a dedicated pass (`_resolve_reciprocal_translocations()`) handles a specific edge case: when exactly two contigs are both assigned to the same reference chromosome and both share the same second-best reference (which has no contigs assigned), this is the signature of a reciprocal translocation. The weaker contig is reassigned to the partner reference.

In protein mode, span fraction falls back to raw synteny score (sum of chain scores; see `--assign-ref-score`) because miniprot PAF does not carry reference chromosome lengths.

Each contig is scored independently; this is not a conflict-aware or globally optimal assignment. Multiple contigs can be assigned to the same reference chromosome, which is expected and correct for polyploid assemblies.

### Chain scoring modes

The `--assign-chain-score` parameter controls how synteny chains are weighted for chromosome assignment:

| Mode | Formula | Description |
|------|---------|-------------|
| `matches` (default) | `matches` | Most permissive. Favors chains with high absolute matching base count, regardless of alignment quality. Best for initial assignments. |
| `qbp_ident` | `qbp × identity` | Balances coverage and identity. Favors chains that cover large query regions with good identity. Useful for discriminating between homeologs. |
| `matches_ident` | `matches × identity` | Most stringent. Heavily weights high-identity alignments. Use when reference and query are closely related and you want to penalize divergent matches. |

Where:
- `matches`: Total matching bases across chain
- `qbp`: Query base pairs (union of alignment intervals on query contig)
- `identity`: chain identity (gap-compressed, 1 − `de`, in nucleotide mode; matches / aln_len in protein mode)

The chain score determines ranking for `--assign-chain-topk` (default: top 3 chains per contig-reference pair contribute to assignment score).

### Subgenome discrimination

For polyploid genomes (e.g., wheat with A, B, D subgenomes), dnadis discriminates between chromosome sets using alignment identity distributions.

**How it works:**
1. Reference chromosomes are labeled with subgenome suffixes (chr1A, chr1B, chr1D)
2. Query contigs are assigned to reference chromosomes based on synteny evidence
3. Identity distributions distinguish homeologous chromosome sets
4. Visualization shows identity grouped by assigned subgenome with mean ± SD error bars

**Expected pattern:**
- Within-subgenome assignments show higher identity (e.g., query A-subgenome → reference chr*A: ~98-99% identity)
- Cross-subgenome assignments show lower identity (e.g., query A-subgenome → reference chr*B: ~94-96% identity)

**Identity calculation:** Identity is computed per (contig, reference) pair as the aggregate across all chains: `sum(matches) / sum(aln_len)`. For polyploid genomes, this metric effectively captures the evolutionary distance between homeologous chromosome sets.

**For non-polyploid genomes:** Use `--add-subgenome-suffix A` to add a single subgenome label to the reference. This can be used to "bootstrap" a synthetic hybrid reference chromosome set.

### Copy classes

Each contig that is not chromosome-length is aligned to the assembly's chromosome-length contigs (minimap2 asm20). A contig with ≥80% of its length in one window of a chromosome contig at ≥90% gap-compressed identity is a copy, and read depth sorts it:

1. **Without reads** - ≥99.9% identical copies are `false_duplication` (no read can tell them apart), the rest `redundant`.
2. **Contig at >0.75× single-copy depth** - `extra_copy`. Where the matched chromosome contig holds two collapsed copies (~2×, see Collapsed copies), depths here are relative to its depth instead, since a haplotig of it sits at ~1×.
3. **Contig below 0.3×** - `false_duplication`: the reads went to the other copy.
4. **In between** - the reads of both copies are pooled at each base where the copies differ. Where both bases are carried by the reads, the copies are alleles; where one base is carried by almost none, it is an assembly error. An error verdict makes the contig `false_duplication`; otherwise it is `haplotypic_duplication` at ≥ `--haplotig-min-identity` with contig + region depth ≤ `--haplotig-max-depth-sum`, else `extra_copy`.

Reads land on whichever copy they match better locally, so along a false duplication depth trades off between the two copies while averaging about half each; the bases where the copies differ separate it from an allelic pair, which depth cannot. The depth BAM is kept until this test has run, then removed unless `--keep-depth-bam`. The same alignment gives the sample's heterozygosity (`comparison_summary.tsv` `heterozygosity`): two-allele sites per base over single-copy windows of the chromosome contigs. Long-read basecalling errors can recur at one position in many reads of one strand (at single positions, and along microsatellites and homopolymers, where reads of one strand can miscall a stretch the others call correctly), so only primary alignments at MAPQ ≥ 20 are counted (supplementary pieces, mostly a few kb of reads aligned elsewhere placed on another copy of a repeat, carry the differences between copies), and a site counts only when reads of both strands carry both bases in about the same proportion (two-sided Fisher exact p ≥ 0.001 on the strand × base table). The run log gives how many two-base sites this left out. Real sites fail the strand rule too when an allele's few reads all fall on one strand (about 1% of them at 30× single-copy depth, more at lower depth), so the estimate reads somewhat low at low depth. An estimate recorded under the earlier rules is recomputed from the alignment, or, when the alignment is gone, left empty with a warning that says how to recompute it. Each sampled chromosome contig also gets its own estimate (contig_summary.tsv `heterozygosity`, `het_callable_bp`), which the assembly report shows in its per-chromosome summary beside the assembly's estimate in its summary table. A record from a dnadis version that kept no per-contig counts is recomputed while the alignment exists; once it is gone, the assembly's estimate is kept (and shown in the report's summary table) and the per-contig columns stay empty.

Contigs that are not copies are `unplaced`, whatever their reference homology.

### Cobiont visualization

When cobionts are detected (with `--centrifuger-idx`) and plotting is enabled (the default; disable with `--skip-plot`), dnadis includes a **cobiont table** in the assembly report (`*.assembly_report.html`): an interactive HTML table showing top cobionts ranked by abundance (depth × length if depth data available, otherwise total length). Features include species-level aggregation with binomial names, inline gradient bars for Total Mb and Depth columns, colored domain badges, family grouping, and min-max spread values for multi-contig entries. HTML-only output (CSS gradients don't render to PDF).

The table filters to high-confidence cobionts (coverage ≥ `--cobiont-min-coverage`, default 0.50) to reduce noise from conserved gene matches. See [docs/output_formats.md](docs/output_formats.md#cobiont-table-visualization-html) for detailed documentation on the table format and interpretation.

## Glossary

| Term | Definition |
|------|------------|
| **Alignment identity** | Synteny chains: gap-compressed identity (1 − minimap2 `de`, an indel counted once) in nucleotide mode, fraction of matching columns (`matches / aln_len`) in protein mode. |
| **Synteny block/chain** | Group of collinear alignments chained together based on query position, reference position, and diagonal offset. Represents a contiguous region of conserved gene order. |
| **Union bp** | Total non-overlapping base pairs covered by alignments, computed by merging overlapping intervals. Measures breadth of alignment coverage. |
| **Gate-based filtering** | Chromosome assignment requires passing ALL criteria (AND logic): minimum segments, genes, span bp, and span fraction. Prevents spurious assignments from single conserved genes or repetitive elements. |
| **Homeologs** | Corresponding chromosomes from different subgenomes in a polyploid (e.g., chr1A vs chr1B in wheat). Show sequence similarity (85-95% identity) but are distinct from homologs (between species) or paralogs (within genome). |
| **Subgenome** | One of multiple ancestral genome copies in a polyploid. Identified by single-letter suffix (A, B, C, etc.) on chromosome names. |

## Citation

If you use dnadis in your work, please cite it. The repository includes a
[`CITATION.cff`](CITATION.cff) file; GitHub displays a "Cite this repository"
button that exports BibTeX or APA formats.

A suggested citation:

> Ernst, E. (2026). *dnadis: genome assembly comprehension and curation tool for contig classification, homology assignment, and quality control* (Version 0.1.0) [Computer software]. https://github.com/eernst/dnadis

Please also cite the underlying tools that dnadis invokes:
- [miniprot](https://github.com/lh3/miniprot)
- [minimap2](https://github.com/lh3/minimap2)
- [gffread](https://github.com/gpertea/gffread)
- [centrifuger](https://github.com/mourisl/centrifuger) (if used)
- [taxonkit](https://github.com/shenwei356/taxonkit) (if used for cobiont visualization)
- [Infernal](http://eddylab.org/infernal/) and [Rfam](https://rfam.org/) (if rDNA consensus building was used for rRNA annotation):
  - Nawrocki EP, Eddy SR (2013). Infernal 1.1: 100-fold faster RNA homology searches. Bioinformatics, 29(22):2933-2935. <https://doi.org/10.1093/bioinformatics/btt509>
  - Kalvari I, et al. (2021). Rfam 14: expanded coverage of metagenomic, viral and microRNA families. Nucleic Acids Research, 49(D1):D192-D200. <https://doi.org/10.1093/nar/gkaa1047>

## License

BSD 3-Clause License. Copyright 2026 HHMI. See [LICENSE](LICENSE) for the full text.

## Author

Evan Ernst (eernst@cshl.edu)
