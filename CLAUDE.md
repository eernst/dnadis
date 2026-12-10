# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project Overview

`dnadis` is a bioinformatics genome assembly comprehension and curation tool that classifies contigs from *de novo* genome assemblies into biological categories (chromosomes, organelles, rDNA, cobionts, debris) using synteny evidence (protein-anchored or nucleotide whole-genome alignment), organelle/rDNA alignments, and taxonomic classification.

**Key concepts**:
- **Nucleotide mode** (default): Uses whole-genome nucleotide alignment (via minimap2) for structural composition analysis. Detects actual sequence-level identity, making it ideal for identifying structural features like chromosomal fusions, homeologous recombination, or introgression events.
- **Protein mode**: Uses protein homology (via miniprot) as the primary evidence source. Proteins are more conserved than nucleotide sequences, work across distantly related species, and are robust to repetitive sequences. Ideal for detecting conserved gene content.

## Development Commands

### Running tests

**Important:** Use the `dnadis` conda environment for testing. Integration tests require external tools (gffread, miniprot, etc.) that are installed in this environment:

```bash
conda activate dnadis
```

```bash
# Run all tests
pytest

# Run specific test file
pytest tests/test_dnadis.py

# Run specific test function
pytest tests/test_dnadis.py::test_parse_paf_chain_evidence_for_subgenome_assignment

# Run with coverage
pytest --cov=dnadis --cov-report=html

# Run only integration tests (may download large reference files)
pytest -m integration

# Skip integration tests
pytest -m "not integration"
```

### Running the tool
```bash
# Basic run (nucleotide mode - default)
# Output goes to output_dir/assembly/assembly.* (name derived from query filename)
./dnadis.py -r reference.fasta -q assembly.fasta -o results/

# Protein mode for gene-level classification (requires --ref-gff3)
./dnadis.py -r reference.fasta -q assembly.fasta -o results/ --synteny-mode protein --ref-gff3 reference.gff3

# With all features enabled (protein mode)
./dnadis.py -r ref.fasta -q assembly.fasta -o results/ \
    --synteny-mode protein --ref-gff3 ref.gff3 \
    --reads hifi.fastq.gz \
    --centrifuger-idx /path/to/index \
    --compleasm-lineage embryophyta \
    -v --log-file analysis.log

# Multi-assembly mode: analyze multiple assemblies against a common reference
# Using a file-of-filenames (TSV with columns: path, name, reads)
./dnadis.py -r ref.fasta --ref-gff3 ref.gff3 \
    --fofn assemblies.tsv -o multi_output/

# Multi-assembly mode: scan a directory of FASTA files
./dnadis.py -r ref.fasta --ref-gff3 ref.gff3 \
    --assembly-dir /path/to/assemblies/ -o multi_output/

# Distributed mode: submit compute phases as SLURM jobs via executorlib
./dnadis.py -r ref.fasta -q assembly.fasta -o results/ --ref-gff3 ref.gff3 \
    --cluster --partition cpuq --max-threads-dist 32 --max-mem-dist 64

# Multi-assembly + distributed: assemblies run concurrently, each phase is a SLURM job
./dnadis.py -r ref.fasta --ref-gff3 ref.gff3 \
    --fofn assemblies.tsv -o multi_output/ --cluster

# Remove bulky intermediates after a run (outputs, report inputs, rerun caches kept)
./dnadis.py cleanup results/ --dry-run
./dnadis.py cleanup results/

# Find contigs that join two reference chromosomes, call misjoins from sister assemblies (and reads), split them
./dnadis.py misjoin identify results/ -a asm1 --fofn assemblies.tsv --bam asm1=reads.bam
./dnadis.py misjoin break asm1.fasta.gz results/asm1/asm1.misjoins.tsv -o asm1.broken.fasta.gz

# Dump config template
./dnadis.py --dump-config > config.toml

# Run with config file
./dnadis.py --config config.toml
```

### Code style
```bash
# No formal linters configured - follow existing code style
# Use Python 3.11+ type hints with `from __future__ import annotations`
```

## Architecture Overview

### Package Structure

```
dnadis/
├── models.py              # Data models (ReferenceContext, Block, Chain, ContigClassification, etc.)
├── cli.py                 # Main entry point: prepare_reference(), run_assembly(), main()
├── cleanup.py             # `dnadis cleanup RESULTS_DIR` subcommand (dispatched at the top of cli.main)
├── misjoin/               # `dnadis misjoin {identify,break}` subcommand (dispatched at the top of cli.main)
│   ├── junctions.py       # Reference-chromosome switches along contigs, from macro_blocks.tsv
│   ├── sisters.py         # Sister-assembly alignment of junction regions, per-unit status, repeat copies
│   ├── reads.py           # Split-read clusters and spanning reads at a break (pysam)
│   ├── identify.py        # Calls, break positions, misjoins.tsv
│   ├── breaker.py         # Split a FASTA at accepted breaks; AGP to input coordinates
│   └── cli.py
├── data/                  # Bundled reference data
│   ├── rdna/              # Bundled 45S rDNA units for --rdna-ref (arabidopsis default, human)
│   └── rfam/              # Rfam 15.0 subset: eukaryotic rRNA covariance models (auto-pressed on first use)
├── alignment/             # Alignment and synteny block building
│   ├── external_tools.py  # Wrappers for miniprot, minimap2, gffread
│   ├── chain_parsing.py   # PAF/miniprot parsing → synteny blocks (O(n log n) interval tree)
│   ├── stats.py           # Alignment statistics
│   ├── pairwise.py        # Pairwise assembly-vs-assembly synteny (nucleotide mode)
│   └── sister_anchoring.py # Multi-assembly second pass: place weakly anchored contigs by sister-assembly votes
├── classification/        # Contig classification logic
│   └── classifier.py      # Gate-based assignment, orientation, confidence levels
├── detection/             # Feature detection modules
│   ├── blast.py           # BLAST wrappers (makeblastdb, blastn megablast)
│   ├── organelle.py       # chrC/chrM detection via BLAST (complete / partial set / debris)
│   ├── rdna.py            # rDNA detection via BLAST
│   ├── rdna_consensus.py  # Consensus 45S rDNA building and sub-feature annotation
│   ├── telomere.py        # Telomere calls at contig ends (tidk ends or built-in), repeat unit discovery
│   ├── debris.py          # Chromosome debris detection via minimap2
│   ├── cobiont.py     # Centrifuger taxonomic classification
│   └── compleasm.py       # Compleasm (BUSCO completeness) evaluation
├── analysis/              # Read depth analysis
│   ├── read_depth.py      # Read streaming, alignment, mosdepth depth, caching
│   ├── copy_number.py     # Single-copy depth, depth_ratio, collapsed_bp, collapsed copies
│   └── read_stream.py     # Streaming FASTQ sampler (bernoulli/head), base estimate
├── output/                # Output generation
│   ├── fasta_output.py    # Write classified FASTA files
│   ├── tsv_output.py      # TSV summary tables
│   ├── plotting.py        # R/ggplot2 visualization
│   ├── scaffolding.py     # Reference-guided scaffolded chromosome sequences
│   └── comparison.py      # Cross-assembly comparison TSVs
└── utils/                 # Shared utilities
    ├── io_utils.py        # File I/O, gzip handling, interval merging
    ├── sequence_utils.py  # FASTA reading/writing, reverse complement
    ├── reference_utils.py # Reference chromosome ID normalization
    ├── logging_config.py  # Custom logging with [info]/[warn]/[error] format
    ├── config.py          # TOML configuration file support
    ├── multi_assembly.py  # FOFN/directory parsing for multi-assembly mode
    ├── distributed.py     # Executor abstraction (LocalExecutor / executorlib SLURM)
    └── resource_estimation.py  # Per-phase resource estimation for SLURM jobs
```

### Data Flow

1. **Reference Preparation** (`cli.py:prepare_reference()` → `ReferenceContext`)
   - Build reference ID maps (handles polyploid naming like chr1A/chr1B)
   - Compute reference GC baseline
   - Call telomeres at reference sequence ends (`telomere.py:reference_telomeres()`, unless `--skip-telomeres`; cached in `reference.ref_telomeres.tsv` with a `.json` record of the reference file, `--telomere-*` settings and `TELOMERE_RULES_VERSION`, which must be bumped when the calling rules change) → `ref_lengths.tsv` `has_5p_telomere`/`has_3p_telomere`
   - Prepare organelle references (chrC/chrM)
   - Prepare rDNA reference
   - Compute `chr_like_minlen`
   - **Protein mode only**: Extract proteins from GFF3 using gffread
   - Returns `ReferenceContext` dataclass shared across all assemblies

2. **Read Depth Analysis** (`analysis/read_depth.py`) - OPTIONAL, phase 2, before synteny; its result is attached after classification
   - Auto-detect read format (FASTQ, BAM, CRAM)
   - Stream reads once (bgzip -@ / igzip / pigz / samtools fastq) through the in-process sampler (`--depth-target-coverage`, `--depth-sampling bernoulli|head`) into the mapper's stdin; no temporary read files
   - `-a` alignment (lr:hqae `--rmq=no -U50,200` by default; `--no-depth-fast-chaining`: lr:hqae as is), samtools sort, mosdepth → `read_depth/depth.regions.bed.gz`; the kept BAM (`--keep-depth-bam`) is read evidence for the fusion misjoin check (`misjoin/reads.py` needs CIGAR clips). Chaining-only PAF depth was benchmarked and rejected (off by tens of percent on repeat-rich scaffolds; `benchmarks/read_depth/`)
   - **Caching**: depth results cached with metadata validation (reads, assembly, sampling, mapper args, window size)
   - Optional BAM cleanup (default: delete BAM after depth calculation)

3. **Synteny Analysis** (`alignment/`) - **Mode-dependent**
   - **Nucleotide mode** (`--synteny-mode nucleotide`, default):
     - Run minimap2 whole-genome alignment (query vs reference)
     - Parse PAF output in `chain_parsing.py:parse_paf_chain_evidence_and_segments()`
     - Chain alignments into synteny blocks based on nucleotide identity
     - Gate-based filtering requires minimum segments and span (no gene count requirement)
   - **Protein mode** (`--synteny-mode protein`):
     - Run miniprot to align proteins to query assembly
     - Parse PAF output in `chain_parsing.py:parse_miniprot_synteny_evidence_and_segments()`
     - Filter overlapping hits using **interval tree** (O(n log n), not O(n²))
     - Chain alignments into synteny blocks based on protein hits
     - Gate-based filtering requires minimum genes, segments, and span

4. **Detection Pipeline** (`detection/`)
   - Organelle detection via BLAST (chrC, chrM)
   - rDNA detection via BLAST against reference rDNA (the other BLAST searches cover only non-chromosome contigs; the rDNA one covers every contig, `cli.py:_rdna_blast_all_contigs()`, since chromosome-level assemblies carry their arrays on chromosomes; chromosome contigs never become `rDNA`, but their hits seed the phase-14 consensus and are left out of their GC check, `rdna_consensus.py:gc_excluding_rdna_arrays()`)
   - Chromosome debris via minimap2 (`asm5` against the assembly's chromosome contigs: ≥ `--chr-debris-min-cov` of the contig aligned, ≥ `--chr-debris-min-identity` (0.98) gap-compressed identity, both over primary alignments (`debris.py:paf_coverage_identity()`; secondary alignments to a divergent paralog would add coverage at no identity cost; without `de`, identity comes from NM and the CIGAR); the PAF is reused only while `debris_vs_chrs.paf.inputs` matches the query file and both contig sets; BLAST identity counted indel columns as mismatches and failed 99%-identical copies carrying a few kb of indel. The gate does not read depth, so a full-depth copy ≥ 98% identical (a homeolog of a closely related subgenome) also passes; `organelle_debris` and rDNA calls take precedence over `chrom_debris`)
   - Cobiont screening via centrifuger with two-gate filtering:
     - Score threshold (default 1000, ~1kb matching sequence with k=31)
     - Coverage threshold (default 0.50, filters low-coverage hits that may represent conserved genes rather than a true cobiont)

5. **Classification** (`classification/classifier.py`)
   - **Gate-based assignment**: contigs must pass multiple criteria (min genes, segments, span) to be assigned
   - Orientation determination via synteny strand votes
   - Confidence level assignment (high/medium/low) based on multiple evidence factors
   - Debris/unclassified handling for remaining contigs (phase 8: minimap2 `asm20 -c` of the contigs left after phases 4–7 to the whole reference, submitted as a job like the other alignments; contigs with a `best_ref` are left out, since the decision tree makes them `chrom_fragment` or `chrom_debris` before it reads this evidence; `debris/debris_vs_ref.paf` is reused, without minimap2, while `debris_vs_ref.paf.inputs` matches the query and reference files (path, size, mtime), the contig set and the minimap2 settings; a failed job is logged and leaves those contigs without this evidence, so they become `unclassified`)

6. **Output Generation** (`output/`)
   - Classified FASTA files (chromosomes, organelles, rDNA, etc.)
   - TSV summary tables (contig_summary, evidence_summary, segments, macro_blocks, cobionts with taxonomic lineage)
   - Unified HTML report with embedded plots (enabled by default; skip with `--skip-plot`; requires rmarkdown + pandoc):
     - Chromosome overview, classification bar, read depth overview, cobiont table

### Pipeline Phases

`run_assembly()` logs each phase with a numbered prefix. Phases are sequential integers; optional phases are skipped with an info message.

| Phase | Description | Optional? |
|-------|-------------|-----------|
| 1 | Reading query assembly (lengths, GC, scaffold gaps → `gaps.bed`) | |
| 2 | Read depth analysis (read alignment needs only the assembly; with `--cluster` the job runs beside phases 3–11) | requires `--reads` |
| 3 | Synteny analysis (protein or nucleotide, mode-dependent) | |
| 4 | Organelle detection (BLAST) | `--skip-organelles` |
| 5 | rDNA detection (BLAST) | `--skip-rdna` |
| 6 | Chromosome debris detection (minimap2) | |
| 7 | Cobiont detection (centrifuger) | requires `--centrifuger-idx` |
| 8 | Debris/unclassified classification | |
| 9 | Gene count statistics | requires `--ref-gff3` |
| 10 | Orientation determination | |
| 11 | Telomere detection | `--skip-telomeres` |
| 12 | Classification (assign all contigs; then read depth, `depth_ratio`, organelle re-pick by depth, `redundancy_*` columns) | |
| 13 | Rearrangement detection | |
| 14 | rDNA consensus building | `--skip-rdna-consensus` |
| 15 | Compleasm (BUSCO completeness) evaluation | requires `--compleasm-lineage` / `--skip-compleasm` |
| 16 | Reference-guided scaffolding | `--scaffold` |
| 17 | Writing FASTA outputs | |
| 18 | Writing summary TSV | |

The phases fall into five groups: evidence (1–11), classification (12), annotation (13–15), scaffolding (16) and outputs (17–18). The depth result is collected at the start of phase 12, so in `--cluster` runs the wait for the read-alignment job counts toward phase 12's time. Without `--cluster` the step's result is taken at once, so its errors (and Ctrl-C) stop the run in phase 2; with `--cluster` a depth job that has already failed stops it before phases 4 and 7 (`_raise_if_failed()`), and `run_assembly()`, a wrapper around `_run_assembly_phases()`, cancels the depth job when the assembly fails before collecting it. A compleasm failure (phase 15) is logged and the run continues without BUSCO results, since the outputs come after it.

Reference preparation (`prepare_reference()`) runs before phase 1 and is not numbered — it produces the shared `ReferenceContext`. Multi-assembly orchestration (assembly headers, pairwise synteny, comparison report) also runs outside the per-assembly phase sequence.

The rDNA consensus module (`rdna_consensus.py`) uses internal "Step 1-4" numbering within phase 14.

### Key Design Patterns

**Unified assembly architecture**: `cli.py` is structured as three functions: `prepare_reference()` computes shared reference state once (returns `ReferenceContext`), `run_assembly()` runs the full per-assembly pipeline, and `main()` is a thin dispatcher. Single-assembly mode (`-q`) and multi-assembly mode (`--fofn`/`--assembly-dir`) flow through the same code path — single-assembly simply produces a 1-element assembly list. Both use `--output-dir` (`-o`) with a uniform layout: reference files go under `{output_dir}/reference/` and each assembly gets its own `{output_dir}/{name}/` subfolder. In single-assembly mode, the assembly name is derived from `--assembly-name` or the query filename stem. If one assembly fails, others continue; a summary is logged at the end. Cross-assembly comparison outputs are produced when there are ≥2 assemblies.

**Gate-based assignment**: Contigs must satisfy ALL criteria for chromosome assignment (AND logic). This prevents spurious assignments from single conserved genes or repetitive sequences. Gate requirements differ by mode:
- **Protein mode**: Requires ≥5 segments, ≥3 genes, ≥50kb span, ≥20% span fraction (configurable via `--miniprot-min-*` flags)
- **Nucleotide mode**: Requires ≥1 segment (hardcoded), ≥50kb span, ≥20% span fraction. Lower segment threshold because perfect full-length alignments produce fewer segments than fragmented protein hits.

**Interval tree optimization**: `chain_parsing.py:_filter_overlapping_hits_by_identity()` uses the `intervaltree` package for O(n log n) overlap detection instead of O(n²). This is critical for large assemblies with many protein alignments.

**Reference ID normalization**: `reference_utils.py` handles polyploid naming conventions (chr1A/chr1B) and organelle aliases (chrC/Pt, chrM/Mt). Configurable via `set_ref_id_patterns()`.

**Depth caching**: `read_depth.py` caches alignment and depth results with metadata validation (query MD5, window size, etc.) to avoid re-running expensive alignment steps. Cache is automatically invalidated if inputs change.

**Logging infrastructure**: Custom formatter in `logging_config.py` provides `[info]`, `[warn]`, `[error]`, `[done]` prefixes. Use `logger.phase()` for major pipeline phases, `logger.step()` for timed steps inside a phase (they do not close the phase's clock; decorate the function that runs them with `@closes_steps` so its last step closes on return), and `logger.done()` for completion messages.

**TOML configuration**: `config.py` provides schema-based config file support. CLI arguments override config file values.

**Distributed computing** (`--cluster`): Optional SLURM job submission via [executorlib](https://github.com/pyiron/executorlib). When `--cluster` is set, compute-intensive phases (synteny alignment, BLAST detection, debris detection, cobiont screening, reference homology of remaining contigs, read depth, compleasm) are submitted as individual SLURM jobs with per-job resource control. The coordinator process orchestrates submission and waits on futures. Two levels of parallelism: intra-assembly (independent phases like organelle + rDNA BLAST run as parallel SLURM jobs) and inter-assembly (multiple `run_assembly()` calls run concurrently via ThreadPoolExecutor, each submitting its own SLURM jobs). When `--cluster` is not set, `LocalExecutor` provides synchronous execution with zero overhead — behavior is identical to the non-distributed code path. If `--cluster` is set but executorlib (or its optional dependencies pysqa/h5py) is not installed, the tool exits with a clear error message and install instructions. Resource estimation (`resource_estimation.py`) sizes each job based on input file sizes and caps against `--max-threads-dist`, `--max-mem-dist`, `--max-time-dist`.

### Critical Security Notes

**Command injection prevention**: `alignment/external_tools.py` validates extra arguments against shell metacharacters using regex pattern `[;&|` `$(){}[\]<>!\\'"#]`. This prevents command injection via user-provided arguments like `--miniprot-extra-args`.

**TOCTOU race condition fix**: `utils/io_utils.py:file_exists_and_valid()` uses a single `stat()` call instead of separate `exists()` + `getsize()` to avoid time-of-check-time-of-use vulnerabilities.

**Process cleanup**: After killing subprocesses, code calls `kill()` then `wait()` to reap zombie processes and prevent resource leaks.

## Common Gotchas

**GC deviation returns None**: The GC deviation helpers `_gc_deviation_vs_ref()` and `_gc_deviation_vs_asm()` (inner functions of `classifier.py:classify_all_contigs()`) return `None` (not 0.0) when GC std < 0.001. This prevents division-by-zero and ensures low-confidence classification for contigs when GC comparison is meaningless.

**Subsample fraction validation**: `read_depth.py` validates `--depth-target-coverage` is non-negative. Invalid fractions raise `ValueError` with clear error messages.

**Depth mapping settings** (`read_depth.py:BAM_FAST_CHAIN_ARGS`): in maize (85% transposons) lr:hqae spends most of its time chaining through high-copy minimizers; base-level alignment is a small part of its CPU, so dropping `-a` saves little. `--depth-fast-chaining` (default; `--no-` to turn off) adds `--rmq=no -U50,200` to lr:hqae (same depth, 2–2.75× less mapping CPU, 93–98% of misjoin clip sites). map-hifi chaining on lr:hqae's seeds (`-x map-hifi -k25 -w51`) is faster still but loses ~20% of clip sites and shifts scaffold depth. `benchmarks/read_depth/README.md` has the timings and agreement. Changing the arguments invalidates cached depth (`map_args` is in the cache metadata).

**Head sampling and read order**: the default is `bernoulli`. `--depth-sampling head` assumes file order is unrelated to depth: not true for files joining runs or plants (on merged L53 ONT reads the first reads put unplaced scaffolds ~30% low) or reads in genome order. `plan_sampling()` switches to `bernoulli` for BAM/CRAM with `SO:coordinate`, and `calculate_depth_metrics()` redoes a head sample whose bp-weighted `breadth_1x` over contigs ≥ 1 Mb is under 0.5 (`_looks_position_ordered()`); the redo records `requested_sampling`, so a later head request reuses it.

**Organelle calls** (`detection/organelle.py:call_organelles()`, phase 4): each contig is assigned to the organelle it matches best (aligned fraction × identity), since chloroplast fragments also hit plastid-derived stretches of the mitogenome. A contig is `organelle_complete` when it covers ≥ `--organelle-min-ref-cov` (0.95) of the reference (merged subject intervals; for chrC, `one_to_one_ref_intervals()` counts each contig and reference position once, longest HSP first, since IR cross-matches let a contig with one IR copy partly missing cover the whole reference; not chrM, whose complete contigs reach the reference only through repeat cross-matches; the partial set cover and concatemer windows use the same intervals), ≥ `--organelle-min-cov` (0.90) of the contig aligns, and its length ratio to the reference is within `--chrC-min/max-len-ratio` (0.90–1.50; above, concatemers) or `--chrM-min/max-len-ratio` (0.50–3.00: mitochondrial references carry repeat copies assemblies collapse, and assemblies walk the recombination graph). A chrC contig must also close (`OrganelleThresholds.closed_circle`), whether or not the assembler marked it circular (the mark is not always right): `end_join()` measures the reference between the positions of its last and first aligned bases (same-strand pairs of HSPs ≥ `_END_MIN_HSP` within `_END_SLACK` of the ends; up to `_END_MAX_FILL` of unaligned end sequence fills a gap down to 0, since more may be chimeric), which must be ≤ `--chrC-max-end-gap` (1000); hifiasm linear plastomes often stop 3–7 kb short and still cover >95%. Ends on opposite strands are open. With overlapping ends, the period (contig position aligned to the start HSP's first reference base) gives a one-copy unit (first aligned base + period) on the contig's main strand, set as `OrganelleHit.unit` (written like a cut unit; the whole contig goes to debris as `chrC_untrimmed`, or `chrC_concatemer` when ≥2 copies); an overlap beyond the gap limit with no unit in the length window is open (an end piece aligning elsewhere mimics one). Candidates rank whole circles first (chrC: `junction_missing_bp()` = 0, the reference bp between the positions of the last and first aligned bases before unaligned end sequence fills them, whatever the assembler's mark, since a reference of another species can sit closer in length to a contig missing sequence; chrM, whose ends are not tested: marked circular), then those within `_LENGTH_STEP` (0.5% of the reference) of the best |written length − reference| by end overlap (trimmed copies of one genome differ by a few bp; a cross-species reference differs in length), the rest by length. `apply_organelle_swaps()` refreshes the `organelle_*` fields via `organelle_fields()`, so a depth re-pick of a trimmed contig keeps its unit. Before ranking, `blast_genome_grouper()` megablasts every contig assigned to the organelle against the candidates; candidates ≥ `--organelle-same-genome-identity` (0.99) identical over half their length are one genome (single linkage; identity over non-overlapping best HSPs, since pooled HSPs include mito repeat cross-matches). The genome with ≥2× the assigned bp of the next is ranked alone; otherwise all candidates are ranked and `complete_candidates`/`genome_groups` are kept, and after read depth `repick_by_read_depth()` picks the genome with the most read bases (median depth × length); `classifier.py:apply_organelle_swaps()` swaps the complete contig and `cli.py` renames. Another species' organelles in the sample can pass every test and sit closer to the reference length, and identity to the reference cannot decide, since the sample's own genome may be the more divergent one; mito splits are one contig against one, so only depth separates them. Losers stay `organelle_debris`. With no complete chrC, `_cut_concatemer()` tries oversized contigs (circular, then shortest): `find_concatemer_unit()` takes the period from same-strand recurrences of reference anchor positions in the existing HSPs (no self-alignment), tests each one-period window starting at the reference start against the complete criteria plus ≥80% of the window on the main strand (head-to-head copies fail), cuts only if the contig's genome holds ≥ half the bp assigned to the organelle, and sets `OrganelleHit.unit`; `ContigClassification.organelle_unit` makes `fasta_output.py` write the unit as `chrC` and the whole contig to debris as `chrC_concatemer`. chrM is never cut (graph walks, not tandem arrays). Otherwise a greedy set cover picks the fewest contigs (each at the query-coverage floor, no length cap) reaching `--organelle-set-min-ref-cov` (0.90): `organelle_partial`, named `chrM_1…` in selection order, kept by `assign_contig_names(overwrite=True)` and written to `organelles.fasta.gz`. `comparison_summary.tsv` `chrC_found`/`chrM_found` are `yes`/`partial`/`no`; a cut unit counts as `organelle_complete` bp and the rest of its concatemer as `debris`. `call_organelles()` sets `OrganelleHit.layout` to the reference layout (`organelle_layout()`: the strand with the most aligned bp over non-overlapping HSPs, `_minus_strand_main()`, since repeat cross-matches skewed pooled votes on mitogenomes; a unit's own strand; a circle (circular, a unit, or a linear contig with `end_join()` gap 0) starts at the contig position aligned to reference base 1; partial set members are only oriented, from the reference-strand HSP that starts or ends nearest the reference ends). `detect_organelles()` then runs `apply_organelle_layouts()` (`OrganelleThresholds.layout`, `--organelle-layout`): `refseq` (default) gives chrC complete and complete-candidate circles `refseq_plastome_layout()`: start at the LSC end nearest psbA, reading into the LSC (psbA minus), as ~80% of RefSeq plastomes are (a 90-genome sample: 70 exact, most others within 100 bp, which is how far IR boundaries are ambiguous); IR copies from `plastome_regions()`/`inverted_repeat_pair()` (31-mers on neighbouring diagonals, joined across ≤ `_IR_MAX_KMER_GAP` bp without one, since IR copies of some assemblies differ by ~0.2%; the circle opened at three points a third apart), psbA from `find_psbA()` (miniprot, bundled D1 proteins in `data/psba`); without IRs, psbA, or with psbA in the IRs (some ferns) the reference layout stays. `assembled` writes contigs as they are. The SSC is never inverted (both isomers are real; `ssc_orientation()` reports it as `ssc_status`, from whether the SSC and LSC align mostly to the same strand of the reference). `prepare_organelle_references(layout=)` puts chrC references in the RefSeq layout (`normalize_plastome()`) unless `reference`. `organelle_fields()` passes the layout to complete and partial contigs (`ContigClassification.organelle_layout`), `organelle_sequence()` writes it, and `contig_summary.tsv` has `organelle_origin`/`organelle_layout`/`organelle_ssc`. oatk's pathfinder instead rotates plastids to the start of the graph segment holding psbA, choosing strand and isomer by gene order against Arabidopsis. `find_concatemer_unit()` tries windows at other anchor positions when no window starting at the reference start fits (a rotated reference left a 1.7-copy concatemer uncut). Apart from `repick_by_read_depth()` choosing between genomes, read depth is not used (reads split across the many organelle copies an assembly holds). Partial sets are not grouped by genome: members cover different parts of the reference, so mutual identity cannot link them.

**Organelle references** (`detection/organelle.py:prepare_organelle_references()`): every organelle sequence in `--ref` is used, found by `reference_utils.find_organelle_sequences()` from the FASTA headers: an organelle name (`_ORGANELLE_ALIASES`, listed in the README), optionally followed by one of the nuclear subgenome suffixes (`reference_species_tags()`) as a species tag (`chrCA`, `chrC_P`, `Pt.T`); bare `C`/`M` only when nuclear chromosomes are `1..n` or Roman; else an NCBI-style description (`organelle_from_description()`). Untagged organelle sequences are used too. A clash on (organelle, tag) keeps the longest. `--chrC-ref`/`--chrM-ref` replace that organelle's sequences (all sequences in the file, tags parsed the same way). The written `chrC_ref.fa`/`chrM_ref.fa` name sequences `chrC` or `chrC_<tag>`, which are the BLAST subjects (chrC sequences in the RefSeq layout unless `--organelle-layout reference`, see above); `call_organelles()` assigns each contig to its best subject (`OrganelleHit.ref_name`, `ref_margin` = identity margin over the next species of that organelle), runs every per-contig test against that subject's length, builds partial sets within one subject, and records `OrganelleCalls.ref_name` per organelle. No organelle sequence and no flag: detection is skipped for that organelle (not an error).

**Synteny mode selection**: The tool supports two synteny modes controlled by `--synteny-mode`:
- **nucleotide** (default): Uses minimap2 whole-genome nucleotide alignment with permissive chaining for structural composition analysis. Calls `parse_paf_chain_evidence_and_segments()`.
- **protein**: Uses miniprot protein-anchored synteny. Requires `--ref-gff3`. Calls `parse_miniprot_synteny_evidence_and_segments()`. Both parsers in `chain_parsing.py` produce compatible `ChainEvidenceResult` objects.

**Permissive synteny chaining in nucleotide mode**: Nucleotide mode always uses permissive minimap2 chaining parameters (`--max-chain-skip=300 -z 10000,1000 -r 50000 --no-long-join`) to create megabase-scale synteny blocks by chaining through repetitive regions and small gaps (kb-scale). This approach:
- Works well for both within-species and cross-species comparisons
- Chains through homopolymer runs, tandem repeats, and ambiguous regions that would otherwise fragment alignments
- Produces clean chromosome-scale blocks suitable for compositional analysis and visualization
- Is appropriate for dnadis's goal (chromosome classification and architecture) rather than fine-scale SV detection

The permissive parameters are balanced by downstream filtering (identity thresholds, minimum alignment length, gate filtering) to prevent spurious assignments. The command also passes `-f1`, which sets minimap2's minimizer occurrence cutoff to 1 (`mid_occ = 1` in the log): only minimizers that occur once in the reference seed alignments. On weakly anchored, repeat-dense contigs, raising it (10, 50, the default ~400, 2000) lowered agreement with sister-assembly placements, so repeat-dense contigs are handled by `--sister-anchoring` rather than by relaxing this filter.

`--no-long-join` turns off minimap2's long-join heuristic, which joins chains across gaps longer than the chaining bandwidth. Where a chromosome contig carries a short insert of another chromosome (a misjoin or a translocated segment), the chains on either side of it are joined into one; the insert's own chain overlaps that chain on the contig, is dropped as secondary, and is not restored when z-drop splits the joined chain during alignment, so the insert gets no alignment at all. The same bridging across N-gaps of scaffolded inputs made a block span the gap and inflated reference footprints. The same command is used for pairwise synteny. `run_minimap2_synteny()` writes the options to `<paf>.args` (`synteny_minimap2_options()`, without threads, batch size or paths), and a cached PAF is reused only when its record matches (`synteny_paf_is_current()`); a pairwise macro_blocks TSV carries its own record (`<tsv>.args`, written with the TSV in nucleotide mode and removed when the TSV is rewritten) and is recomputed when that record is missing or differs (`pairwise.py:pairwise_cache_is_current()`); in protein mode a TSV with a record is nucleotide-made and is recomputed. The checks survive `dnadis cleanup`, which removes pairwise PAFs (nucleotide and miniprot) and their records. The query is read as one mini-batch (`external_tools.py:query_batch_option()`, `-K` from the query FASTA size): minimap2 spreads a batch across threads one sequence at a time and chains each sequence on one thread, so the default 500M batch of a chromosome-level query kept most threads idle. Holding every chromosome at once costs ~15 bytes per query base (`resource_estimation.py:minimap2_memory_gb()`, which costs a query smaller than the 500M default batch at its own size; the synteny and nucleotide pairwise job requests, `minimap2_request_gb()`, are sized so that the job gets the whole batch); `minimap2_batch_bp()` shrinks the batch to fit the memory available (`available_memory_gb()`: the SLURM allocation, else the smaller of RAM and MemAvailable, either way capped by the cgroup limits of the process and every ancestor, since systemd caps the user slice above the session and SLURM the job above the step). `-K` changes neither the alignments nor their order, so it is not in the options record.

**Segment counts differ by mode**: In nucleotide mode, perfect full-length alignments often produce very few segments (even just 1!) because they're continuous matches. In protein mode, the same chromosome produces many segments (fragmented protein hits). The gate filtering accounts for this: nucleotide mode requires ≥1 segment (hardcoded), while protein mode requires ≥5 segments (configurable).

**Chain identity** (`chain_parsing.py:_identity()`): in nucleotide mode a chain's identity is 1 − `de` (minimap2 gap-compressed divergence) weighted by aligned query bp; matches/aln_len counted every indel column as a mismatch, and permissive chaining aligns through kb-scale indels, so it put whole chromosomes at 0.55–0.75 against a sister-species reference (0.84–0.96 gap-compressed). A chain with any block lacking `de` (miniprot, protein mode) uses matches/aln_len. It is `qr_best_chain_ident`, `qr_ident` (over kept chains: contig_summary `best_identity`/`second_identity`), macro_blocks/evidence_summary `identity`, `seq_identity_vs_ref`, and what `--assign-min-ident` and the `qbp_ident`/`matches_ident` scores read; the `matches`/`aln_len` columns stay raw PAF counts, and `qr_gc_ident` (subgenome inference) is unchanged. Identity thresholds are per mode (`FRAGMENT_DEBRIS_MIN_IDENTITY`, `_LOW_IDENTITY`, `_MEDIUM_IDENTITY`, `_FRAGMENT_DEBRIS_HIGH_IDENTITY` in `classifier.py`). Pairwise macro_blocks records carry `pairwise.py:PAIRWISE_TSV_RECORD_TAG`, so TSVs written with the older identity are recomputed: the first rerun recomputes every pairwise TSV, and realigns the pairs whose PAF `dnadis cleanup` removed. The report scales read the data: the comparison heatmap fills identity from the lowest assigned cell (rounded down to 5%) to 100%, and the assembly report's identity axis starts at the lowest identity.

**Rearrangement runs and protein-mode limits** (`detection/rearrangements.py`): off-target and inverted blocks are grouped into runs along the query (`_cluster_along_query()`: joins across gaps ≤ `_CLUSTER_MAX_GAP_BP`, never below `_MIN_RUN_DENSITY` aligned, never across a gap where sequence aligned elsewhere covers ≥ `_GAP_MAX_OTHER_FRACTION`; in nucleotide mode `_trim_sparse_ends()` then splits small sparse pieces off run ends), and each run is gated, scored and written as its own `rearrangements.tsv` row; summing all blocks to a reference made scattered repeat hits into high-confidence translocations. Translocation and inversion runs, and the runs that make a partner reciprocal (which pass every run gate, `_passing_runs()`), need ≥ `_MIN_REF_SPAN_RATIO` (0.5) as much reference as query (`_clears_ref_span()`, `_ref_query_bp()`), on the run partner only (in protein mode a run holds homeologs, and a stretch aligned to two of them would count its reference twice), by two measures: merged chain ranges (`ref_start`–`ref_end`, `qstart`–`qend`) and merged alignment-block intervals, which chain parsing appends to each macro-block row after the 19 TSV columns (not written to the TSV). Each catches repeat copies the other passes: a chain can join copies whose hits lie megabases apart on the reference, so its range spans them all; block intervals ignore density, so copies spread sparsely along the query that land on different parts of a short reference stretch align about as much reference as query (Col-0 pericentromeric copies at ~0.90 identity against TAIR10 passed the block measure alone). Copies of a repeat the reference holds a few kb of (centromeric satellite, retrotransposons whose minimizers are unique in a reference with collapsed centromeres) chained into runs of 0.07–5 Mb of query over 10–35 kb of reference, `high` reciprocal translocations among them. A single-copy segment covers about as much reference as query whatever its divergence; a tandem duplicate made after the move sits at 0.5 and passes. Fusion sides skip it (`_passing_runs(ref_span_gate=False)`): they have their own reference-footprint ratio (`_FUSION_MIN_REF_RATIO`). In protein mode a translocation run whose partner is a homeolog of the assigned chromosome (`_is_homeolog()`) is at most `low`, and blocks to all homeologs of one chromosome number are grouped into one run (`_partner_key()`), reported against the homeolog with the most aligned bp (`_run_partner()`): a protein aligns about equally well to both homeologs, and even runs of 45–90 consecutive genes align to the contig's own chromosome in nucleotide mode, so no gene count separates exchanges from best-hit switches. In either mode a translocation run between the two sex chromosomes (`_is_gametolog()`) is at most `low`: pseudoautosomal and gametologous sequence aligns to either. Protein-mode calls also need ≥ 3 genes, so they rarely resolve events under a few hundred kb; small translocations and homeologous exchanges need nucleotide mode. A `fusion` (`_detect_fusions()`) is two chromosomes end to end (`_fusion_chromosomes()`: organelles and unplaced sequences, by name via `_UNPLACED_REF_RE` or shorter than half the smallest nuclear-pattern chromosome, are excluded; other names count whether or not they match a nuclear pattern, so chrX and linkage groups do), built from per-reference runs (`_fusion_runs()`): each chromosome's side is its runs ≥ `_FUSION_SIDE_RUN_FRAC` of its largest; the two sides overlap ≤ `_FUSION_MAX_OVERLAP`, fill ≥ `_FUSION_MIN_FILL` of the contig, have no runs past the junction, stay collinear (`_FUSION_MAX_REF_STRETCH`), and are each chromosome-scale or meet at a chromosome end; otherwise the translocation calls report a segment exchange. Two chromosome-scale sides can still meet inside both chromosomes: when another contig assigned to one of them carries the rest of both beyond the junction (`_exchange_contig()`/`_carries_rest()`), no fusion is called and both contigs report reciprocal translocations. A partner run inside the fused contig's own side does not count, so a shared repeat does not withhold a fusion. At most one fusion per contig, `high` only when both sides span > 1 Mb, `low` with a protein-mode homeolog partner; `_fold_into_fusion()` drops the translocation calls the fusion's partner side duplicates. A `fission` (`mark_fission_pieces()`, run in `classify_all_contigs()` between `assign_ref_copies()` and `demote_split_copies()`, since it changes names and chromosome-scale status; `_fission_calls()` writes one `high` row per piece in phase 13) is one copy (`ref_copy`) held by ≥ 2 `chrom_assigned` contigs with telomeres at both ends (`TelomereResult.telomere_5p_outward`/`_3p_outward`; an assembly break inside a head-to-tail interstitial telomeric array leaves one side pointing inward, `wrong_strand`; a break inside a head-to-head array is not caught), whose end-to-end footprints (`end_to_end_footprints()`: first and last blocks along the contig, end blocks chosen by ≥ 20 kb of contig span rather than aligned bp, which in protein mode is exon bp) each span ≥ `_FISSION_MIN_PIECE_FRAC`, pairwise overlap ≤ `_FISSION_MAX_OVERLAP` of the shorter and together span ≥ `--chr-scale-ref-coverage` of the reference (`min_cover`). Pieces get `ref_piece` (reference order), stay chromosome-scale, are named `_p1`/`_p2` (`_c<k>_p<i>` beside other copies), count as one copy in `_subgenome_copies()` (the other pieces take the representative's set) and `n_copies`, and make the copy `T2T`/`gapped` rather than `split`. Merging all of a chromosome's contigs (the fission rule before) fired on homeolog and haplotype copies; any other chromosome in several contigs shows in the contiguity state (`split`, `fragments_only`).

**Why permissive chaining**: Even for byte-for-byte identical sequences, minimap2's conservative default parameters split alignments at complex repetitive regions (long homopolymer runs, tandem repeats). For chromosome classification and structural composition visualization, these kb-scale gaps are noise that obscures megabase-scale patterns. Permissive chaining creates continuous blocks that better represent biological chromosome architecture.

**Telomere calls** (`detection/telomere.py`, phase 11; reference ends in `prepare_reference()`): per end, `present` (an array ≥ `--telomere-min-bp` pointing out of the sequence: C-rich strand at the 5' end, G-rich at the 3' end, beginning within `--telomere-max-offset`), `not_terminal` (outward, beginning further in), `wrong_strand` (pointing inward, beginning within `--telomere-max-offset`: a break inside a head-to-tail interstitial array; further in it is `absent`, as tidk reports it), `fold_back` or `absent`; `TELOMERE_CALLS` (`present`, `not_terminal`, `fold_back`) set `has_*_telomere` and `telomere_*_outward` (which fission reads). `not_terminal` counts because the sequence beyond is an assembly tail on real chromosome ends (kb-long poly-A/T, degenerate variants, 1–6 kb of unrelated sequence on otherwise complete chromosomes); `wrong_strand` does not. A `wrong_strand` or `absent` end becomes `fold_back` when `fold_back()` finds an inward array beginning within the end window and an outward array of ≥ `--telomere-min-bp` right behind it (≤ `FOLD_MAX_GAP`, arrays of exact-copy runs within `FOLD_SEARCH_BP` of the end, read by `_fold_backs()` in a second pass over the FASTA for those contigs, after either caller and for the reference too): hifiasm folds back at telomeres and runs 5–35 kb along the other strand of the array, beyond the 10 kb end window, so only the inward arm reached the callers. `--telomere-caller auto` uses `tidk ends` (tidk ≥ `TIDK_MIN_VERSION` 0.5.0; error-tolerant arrays; output in `<asm>_classification/telomeres/`), else the built-in caller with the same rules over runs of `--telomere-min-repeats` exact copies; `tidk` exits at startup when tidk is missing; a tidk run that fails or writes unreadable output (`run_tidk_ends()` raises RuntimeError) falls back to the built-in caller, for the reference with the cache recorded as built-in so the next run tries tidk again. Without `--telomere-motif`, `reference_telomeres()` runs `tidk ends` without `-s` on the reference and takes the unit tidk reports (the most abundant repeat at the sequence ends; TTTAGGG with the built-in caller); when it is at fewer than half of the nuclear chromosome ends (or tidk reports none), `_reference_unit_tidk()` also runs `COMMON_TELOMERE_MOTIFS` and keeps the unit at the most ends, with a warning. Without `--telomere-motif`, `detect_telomeres(discover=True)` also runs tidk without `-s` on each assembly and uses the assembly's own unit when it gives more telomere ends among the contigs called than the reference unit (a distant reference); its calls are copied to `telomeres.ends.*`. A unit tidk reports with other characters than A/C/G/T is treated as none (`_canonical_or_none()`). Units are stored as `canonical_motif()` (G-rich strand, rotated to end in its longest G run), since `telomere_arrays()` and the built-in caller read orientation from the G-rich strand. The unit goes to `ReferenceContext.telomere_motif` (with `telomere_caller`), is used for every assembly (unless its own unit wins) and the multi-assembly fusion misjoin check, and is recorded in `reference/reference.telomere_unit.json` (`record_telomere_unit()`, also with `--skip-telomeres`), which `dnadis misjoin identify` reads when `--telomere-motif` is not given (`recorded_motif()`; falls back to `reference.ref_telomeres.tsv.json`). Bump `TELOMERE_RULES_VERSION` when the calls change; it invalidates the reference cache.

**Reference length normalization**: `reference_utils.py:get_min_nuclear_chrom_length()` filters out organelles (chrC/chrM) and non-chromosome sequences via `is_nuclear_chromosome()` when computing the smallest nuclear chromosome length, and sex chromosomes via `is_sex_chromosome()`, so a short Y or W does not lower `--chr-like-minlen` or `rearrangements.py:_fusion_chromosomes()`'s unpatterned-length floor. Sex chromosomes (`chrX/Y/Z/W`, plus `chrU/V` when the reference has both; `chr` prefix required, so a bare `X` stays Roman 10; none when the reference has `chr`-prefixed Roman names such as `chrII`, where `chrV`/`chrX` are chromosome numbers) are appended to the `_REF_ID_PATTERNS` presets by `get_ref_id_patterns()`, fitted to the reference by `configure_sex_chromosomes()` at the start of `prepare_reference()`, so they are nuclear everywhere else (best_ref candidates, completeness, `ref_lengths.tsv` `kind`, sister anchoring, phylogeny counts); `split_chrom_subgenome()` gives them no subgenome, so `_is_homeolog()` never pairs X with Y.

**rDNA consensus building**: The tool builds a species-specific 45S rDNA consensus from the query assembly by default and annotates rRNA sub-features (18S, 5.8S, 25S/28S, ITS1, ITS2). Use `--skip-rdna-consensus` to disable. Sub-feature annotation uses Infernal/cmscan with bundled Rfam 15.0 covariance models for structure-based boundary detection. The bundled Rfam database (`data/rfam/euk-rrna.cm`) contains 4 eukaryotic rRNA models (5S, 5.8S, 18S, 28S) and is automatically pressed (indexed) on first use. Requires Infernal (`conda install -c bioconda infernal`). Output includes a GFF3 file (`*.rdna_annotations.gff3`) with hierarchical features using proper Sequence Ontology terms (SO:0001637 for rRNA_gene, SO:0000252 for rRNA, SO:0000635 for ITS).

**rDNA reroute after naming**: Phase 14 reclassifies non-chromosome contigs and `chrom_fragment` contigs as `rDNA` when their rDNA *span* coverage (`rdna_consensus.py:rdna_span_coverage()`; hits bridged across hit-free stretches ≤ one repeat unit, split beyond) is ≥ `--rdna-min-cov`. With no consensus, fragments are rerouted from the phase-5 seed hits instead. This is the only reclassification after `generate_contig_names()`, so it calls `classifier.py:assign_contig_names(overwrite=True)` to drop chromosome-style names from rerouted fragments; `assigned_ref_id` is kept. Rerouted contigs are not scaffolded unless `--scaffold-rdna-contigs` (rDNA placement is ambiguous across NORs).

**rDNA references and repeat unit bounds**: `--rdna-ref` is a FASTA path or a preset name (`detection/rdna.py:RDNA_REF_PRESETS`: `arabidopsis`, the default, and `human`; files in `dnadis/data/rdna/`). Each preset carries the species' repeat unit range, which `rdna_period_bounds()` passes to the consensus step and the seed-hit reroute (`--rdna-unit-range` overrides it): period detection is limited to it, and its upper bound is the largest hit-free stretch joined into one array region. Plant units are ~10 kb (5–25 kb, also used for FASTA paths); human units are ~43–45 kb (30–60 kb), mostly IGS. The bundled human unit is only the transcribed region (KY962518.1:1-13332): its IGS holds Alu/L1/HERV copies that would hit across the genome. The query's own consensus does include its IGS, so `_merge_hits_into_loci()` drops loci that cover none of the transcribed region (first to last sub-feature: from Infernal, else `transfer_reference_features()` maps the reference's feature TSV, `rdna_features_path()`, through one megablast HSP per feature; with neither, no locus is dropped and cli.py skips the loci-based reroute, leaving the seed-hit fallback; `rdna_setup_error()` stops a run at startup on a FASTA `--rdna-ref` with neither Infernal nor `--rdna-ref-features` while the consensus step is on, an unresolved `--rdna-ref`, a missing features file or a bad `--rdna-unit-range`). A one-period consensus starts wherever its array was cut, so a gene can be split across its ends and Infernal keeps only its best piece; `_gene_start_offset()` rotates it to the 5' end of 18S and it is annotated again: on CHM13 acrocentrics IGS-only hits made hundreds of spurious arrays, and they fed `identify_rdna_contigs_from_loci()`, whose span coverage bridges one repeat unit.

**Rfam database auto-pressing**: The bundled Rfam covariance models are stored in text format and automatically pressed to binary indices (`.i1f`, `.i1i`, `.i1m`, `.i1p`) by Infernal on first use. The tool checks for existing indices and only presses if they're missing or outdated. This eliminates the need for manual database preparation.

**Sister-assembly anchoring** (`--sister-anchoring`, multi-assembly only, off by default): after every assembly's first pass, `cli.py:_run_sister_pass()` calls `alignment/sister_anchoring.py:run_sister_anchoring()`, which reads each assembly's contig_summary/evidence_summary/macro_blocks TSVs. Candidates (≥ `--sister-min-len`, < `--sister-max-ref-frac` of length reference-aligned, class in `chrom_assigned/chrom_fragment/chrom_unassigned/debris/unclassified`) are pooled into one FASTA and aligned (minimap2 `asm10`, one job per sister) to each sister's anchors — its `chrom_assigned`/`chrom_fragment` contigs at or above that fraction, taken from the **input** FASTA (with `--scaffold`, pairwise and the scaffold FASTA use scaffold names that do not match contig_summary). Votes use gap-compressed identity (`de` tag), label each hit by the anchor's *major* reference segment at the hit position (refs with ≥10% of the anchor's anchored bp; whole-contig labels mislabel translocated segments, fine-grained block labels inherit the same spurious hits as the candidate), and require `--sister-min-votes` agreeing sisters, `--sister-min-agree` agreement, and the closest sister in agreement. With reference evidence (≥ `--sister-min-ref-bp` chained bp), the call must match one of those chromosomes by chromosome number, else `conflict_keep_ref`. A call that would promote a second copy of own-chromosome sequence becomes `no_call_redundant` (`redundant_with_own_chromosome()`, from the first-pass `redundancy_*`/`depth_ratio`/`target_depth_ratio` columns: the shared rule `detection/redundancy.py:is_own_assembly_copy()` with a 98% haplotig floor: ≥50% covered and ≥99.9% identity, or ≥98% with both depth ratios ≤0.75 of the matched chromosome contig's `depth_ratio` (floor 1); full-depth homeologous regions in polyploids are kept). Assemblies with `assigned`/`reassigned` calls are rerun via `run_assembly(sister_calls=...)`, where `apply_sister_calls()` overrides `best_ref` after the synteny gate and reciprocal-translocation resolution; orientation of chromosome-length contigs comes from the sisters; status becomes `SISTER`. With `--scaffold`, sister-placed contigs are passed to `scaffold_chromosomes(no_join=...)` and emitted on their own: they have too little reference sequence for RagTag to locate them (it places them at a scaffold end with near-zero location confidence), and its AGP orientation would override the sisters'. Only first-pass assignments act as anchors (no iteration). Inputs are rewritten only when their content changes, so the alignments are cached across runs.

**Chromosome-scale is not full-length**: `classifier.py:classify_chromosome_scale()` sets `is_chromosome_scale` from telomeres at both ends, length ≥80% of the reference chromosome, or reference span coverage ≥ `--chr-scale-ref-coverage`; `chromosome_scale_basis` records which. Only the telomere basis means the whole chromosome, so reports call a contig full-length/T2T only with telomeres at both ends. `assign_ref_copies()` groups each reference's `chrom_assigned` contigs into copies by footprint overlap (`ref_copy`; tiling contigs share a copy) and `demote_split_copies()` then clears chromosome-scale status from the pieces of a multi-piece copy (all but its largest piece with two telomeres, if any, and every piece of a fission copy, `ref_piece`), so they are named `_f`; `_subgenome_copies()` still counts such a copy as a homeolog through its largest piece. Contigs without a footprint on their reference (sister-placed) get no `ref_copy`. The per-chromosome contiguity `state` (`comparison.py:_chrom_contiguity_state()`, mirrored by `reports/common.R:compute_chrom_contiguity()`; `tests/test_report_templates.py` checks they agree) is the least contiguous copy's state (`CHROM_STATE_LEVELS`: T2T, gapped, single, split; a fission copy whose contigs all have `ref_piece` is T2T, or gapped when a piece has gaps), with the copy count reported separately (`n_copies`, ×N badge).

**Scaffold gaps in the input**: phase 1 runs `sequence_utils.py:scan_fasta_gaps()` (runs of ≥ `GAP_MIN_N` = 10 N, joined across line breaks) and writes `<prefix>.gaps.bed` when any exist; `cli.py` sets `ContigClassification.n_gaps`/`gap_bp` right after `classify_all_contigs()`, and they go to contig_summary.tsv. Gaps do not change `is_chromosome_scale` (a telomere-to-telomere scaffold still spans the chromosome), but a one-contig copy with both telomeres is `T2T` only when gap-free and `gapped` otherwise. `build_assembly_result(qry_gaps=...)` adds `n_gaps`, `gap_bp` and `contig_n50`/`contig_l50` (pieces between gaps) to `comparison_summary.tsv`, and `chromosome_completeness.tsv` gets `n_gaps`. The assembly report reads `gaps.bed` through the `__GAPS__` placeholder; the comparison report finds each assembly's `gaps.bed` beside its contig summary. With `--scaffold`, `scaffolding.py:_place_fragments_in_gaps()` places fragments into these gaps before T2T handling and RagTag (see "Gap placement" below).

**Gap placement** (`scaffolding.py`): per scaffold group, each gap of a gapped `chrom_assigned` contig gets a `_GapBracket` from its nearest macro blocks (≥ `MIN_FLANK_BP` = 20 kb; `ev.macro_block_rows` with reference coordinates) on each side (a flank shorter than `INVERTED_STUB_BP` = 50 kb, on the strand opposite both the other flank and the next block out on its side, is passed over for that next block; `_GapBracket.passed_over` keeps the reference spans of that block and any shorter blocks between it and the new flank, and a fragment overlapping one by ≥ half its span does not fit); a block across the gap, a missing side, or same-strand flanks running backwards (by more than `BRACKET_SLACK` = 50 kb) leave the gap closed. `_GapBracket.fit()`: with same-strand flanks, the fragment footprint (first to last macro block on the reference) must lie between the flanks' reference positions ± `BRACKET_SLACK`; with opposite-strand flanks, it must continue the reference from exactly one flank within `BRACKET_SLACK`. A fragment fitting exactly one gap is placed; fragments of one gap that overlap on the reference by ≥ half the shorter are all left out. Fragments that carry other-chromosome sequence are never placed (`chimeric_fragment`): those with ≥ `OFF_TARGET_MAX_BP` (= `BRACKET_SLACK`) of macro-block span on nuclear chromosomes (`is_nuclear_chromosome()`) with another chromosome number and on none of the group's chromosome number in any subgenome (`_off_target_bp()`; homeolog double alignments and homeolog-only stretches are on target, as are blocks on another sex chromosome for a sex-chromosome group (pseudoautosomal/gametologous stretches), organelle and unplaced-reference blocks are ignored). The contig_summary `chimeric` flag is not used: `contig_total` sums union bp over references, so a fragment aligned to both homeologs has primary fraction ≈0.5 and is flagged. They are excluded rather than split at their internal N-gaps: an off-target end block need not sit behind a gap, and split pieces would be sequences with no contig_summary row, class or name, outside the rule that the scaffold set holds every `chrs` contig whole. Placement rests on the reference, not on fragment-flank sequence overlap (such overlaps are absent when the assembler broke the contig at the gap). A filled anchor is a *composite*: a list of `_Part`s (W sub-ranges of the anchor around each filled gap, fragment W parts, gap parts) that `_expand_composites()` substitutes for the anchor's W part (flipped if reversed) in the T2T/trivial emit, the built-in scaffolder and the RagTag AGP translation; RagTag is given the filled sequence under the anchor name. `_render_parts()` builds every scaffold's sequence and AGP. Unplaced fragments beside a T2T contig get `scaffold_exclusion` `chimeric_fragment`/`gap_ambiguous`/`no_gap_bracket`; beside other contigs they go on to RagTag/built-in ordering, which can still join a chimeric fragment end to end. AGP readers count components with `distinct`/`n_distinct`, since a composite anchor has several W rows.

**RagTag reference-order guard** (`scaffolding.py:_out_of_order_fragments()`): `_scaffold_from_ragtag_agp()` drops each `chrom_fragment` RagTag joined beside a component whose footprint contains the fragment's footprint midpoint and is at least as wide (equal-width fragment copies: the later one), re-comparing new neighbours until none is dropped; a fragment within a neighbour that is itself dropped in the same round waits for the next round; dropped fragments are emitted on their own with `scaffold_exclusion` = `out_of_reference_order`, and the log gives both footprints and RagTag's location confidence. Footprints (`_footprints()`) are the reference span of a contig's first and last macro blocks along the contig on the group's own reference (end blocks chosen among blocks ≥ `MIN_FLANK_BP`, all blocks if none; position ties go to the longest block), not min/max over all blocks, since interior transposed blocks and stray hits inflate min/max and would block in-order joins, and a short repeat-copy hit at a contig end can align megabases away. RagTag's `location_confidence` (covered bp ÷ span between the contig's outermost alignments) is logged but not used: on fragmented hifiasm assemblies against a divergent reference most correct fragment placements score < 0.2, so no floor separates good joins from bad. Gap-placed fragments are inside composites before RagTag runs and are not tested.

**Misjoin calls** (`dnadis misjoin`, `misjoin/`): a subcommand rather than a pipeline phase, since it reads finished results (and, in multi-assembly runs, every assembly's) and its output is a list to review before `break` changes an input. The one exception is the fusion check: in multi-assembly mode, after the per-assembly loop and the sister pass, `cli.py:_run_fusion_misjoin_check()` calls `misjoin/fusion_check.py:run_fusion_misjoin_check()`, which runs `identify()` with `contigs=` limited to contigs with a `fusion` row plus the contigs of their partner junctions (every junction on those contigs is still called, since short inserts and nested runs are judged from neighbouring junctions, and a partner's shared segment sets two breaks), every result as a sister, reads from an aligned, indexed BAM `reads` path (`detect_read_format()`; unaligned HiFi BAMs are not alignments) or the depth BAM kept with `--keep-depth-bam` only when `AssemblyResult.mean_chrom_depth` is set (this run's depth step made or validated it), and `misjoin_work/` (query FASTAs and PAFs are named by the region set, so they are reused by reruns of the pass, not by an unrestricted `misjoin identify`); a failed sister alignment is dropped from the sisters (`_collect()`; all failed raises, so the columns stay empty rather than reading `reference_only`), and a BAM that cannot be opened or read, or whose contig lengths differ from the junction contigs' (another assembly's alignment with the same hifiasm names), leaves that assembly's calls without reads; `annotate_rearrangements_tsv()` writes the junction between the call's two references nearest `junction_pos` (`RearrangementCall.junction_pos`, set by `_detect_fusions()`) into the `misjoin_*` columns (`tsv_output.py:REARRANGEMENT_MISJOIN_COLUMNS`, written empty in phase 13; per-break lists are `;`-separated with `NA` for a break without reads), `no_junction` when there is none. With `--cluster`, `identify(executor=, cluster_config=)` submits each sister alignment as a job (`_run_alignments()`). Off with `--skip-fusion-misjoin-check`; a failure leaves the columns empty. Reports rendered in the per-assembly runs do not read these columns; the comparison report binds every assembly's rearrangements.tsv, so `common.R:read_dnadis_tsv()` reads `misjoin_*` as character (one break in one file, a `;` list in another) and `junction_pos` as double. `junctions.py` finds reference-chromosome switches from macro blocks on nuclear chromosomes only (`kind` in `ref_lengths.tsv`; unplaced scaffolds are transparent; runs < `--min-side-bp` dropped smallest first). `sisters.py` aligns each junction's region (merged per contig; query) to every other assembly's `chrs.fasta.gz` (target; minimap2 `asm20 -c --secondary=no`: indexing the sister and mapping the small regions is ~15× faster than the reverse) restricted to sisters with a subgenome of the junction; the target assembly is never its own sister. Units are `(assembly, query_subgenome)`; per unit the best contig on each flank is chained (local diagonal drift ≤ `chain_tol`) and the unit `carries`/`nearby`/`carries_same_genotype`/`spans`/`contradicts`/`ends`/`absent`; flanks come from the macro-block junction, which a repeat array or sequence the reference holds on the other chromosome can move into one side's sequence, so when `contradicts`/`ends` units start a right chain inside the left flank or end a left chain inside the right flank, every unit is evaluated again on flanks either side of the furthest left chain end and the earliest right chain start (`sisters.py:refined_flanks()`: from the sources within `--close-identity-delta` (0.5%) chain identity of the closest one (`closest_stops()`: ranked once over all stopping units, same-genotype units left out unless none other, at least two sources), since a divergent sister's chain can run on past the switch along the other homeolog or a repeat copy, then dropping the most extreme of them, so one stray anchor does not set them; clamped to the aligned region, none when a flank would hold < `min_flank_bp`; a left chain ending early, a divergent sister, does not trigger it); a unit that finds no contig on a side it had one on keeps its first evaluation (a sister broken at the switch otherwise has one contig with the most sequence in both flanks and carries the join). Same-genotype carriers (identity ≥ 99.95%) do not count, because a scaffolded or re-run version of the same contigs inherits their misjoins; but ≥ `--min-genotype-carriers` of them with no same-genotype contradiction make the call `genotype_specific` (review), since independent assemblies of one inbred line are that close too; a same-genotype unit continuing past one flank only does not contradict when its chain on the other side stops ≥ `min_extend` short of the closest other sisters' (`_lacks_sequence()`, one stray source dropped; flag `same_genotype_lacks_sequence`): a haplotype missing one copy of a segmental duplication matches one flank to another copy, and its contig on the other side starts where the missing copy ends, while a correct sister stopping at a chromosome end or a repeat break stops where the others do. `--derived NAME=OF` excludes a pair from each other's sisters; `cli.py` adds the same exclusion for assemblies of one hifiasm run (`sisters.py:same_run_groups()`, from FASTA paths differing only in `.hap1`/`.hap2`/`.p_ctg`, or names and FASTA file names where an assembly has no such path; off with `--same-run-sisters`), since a target's own haplotype contradicting a join says nothing independent. `SisterAssembly.covers()` drops units that hold < `--min-chrom-frac` of a junction chromosome (near-empty haplotypes); `held_bp()` is the larger of the contigs assigned to it and the merged reference span of the unit's macro blocks on it (`load_sister()` reads them), because a chromosome fused to another is assigned to that one; blocks of contigs of another subgenome with the same chromosome number (homeolog alignments) are left out, and `load_sister()` shrinks a block sparser than the sister's blocks overall to the span its aligned bp cover at their density (no fixed density cutoff). Units of derived assemblies share a `source` (`sisters.py:sources()`), and `decide()` counts each status once per source (`_votes()`). `mark_short_inserts()` turns misjoins around a run < `--max-insert-bp` (contig extent) between two runs of one chromosome into `insertion` (not at scaffold gaps; aligned bp or density do not separate knob inserts from misjoined segments: a read-confirmed one was 613 kb at density 0.11, inserts 0.02–0.2); a run inside the other side's extent (`sisters.py:nested()`, flag `nested_runs`) is evaluated with the inner run as its flank and the outer run beside it as the other (`junction_flanks()`), and is `review` unless reads split it, as is the junction at the inner run's other edge where the outer chromosome resumes (`mark_nested_edges()`); `switch_interval()` puts a nested junction's region and fallback breaks at the inner run's edge, since the junction interval reaches to the end of the outer run; `ends` units above a tenth of those with evidence cap confidence at medium; a junction whose two runs are both aligned over < `--min-side-density` (0.1) of their contig extent (knob or satellite repeat hits) is `review` with flag `sparse_sides`. `identify.py:locate_breaks()` takes the furthest left-chain end and earliest right-chain start over non-carrying units (divergent sisters stop early); a chain end of a unit outside the closest ones (`sisters.py:closest_stops()`: chain identity within `close_identity_delta` of the highest) counts only up to their switch (a left end not past their earliest right start, a right start not before their furthest left end), since a divergent sister's chain can run on past the join along the other homeolog or a repeat copy; overlapping chains give a shared segment. A second pass aligns a probe (break ± 20 kb) with `-N 200 -p 0.1`; `copy_profile()`/`repeat_runs()` find bins with a median of ≥ 3 copies per sister, and a run within 2 kb of the break interval turns it into two breaks at the run's edges (`repeat_misjoin`): a swap through a repeat copy must be cut on both sides. Reads (`--bam`) refine positions and override the action, but never break a `sister_supported` join (`review`). A single break's spanning count is the fewest reads through any point of its interval (`tiled_reads()`; the junction can lie anywhere in it), a repeat break's the reads across the whole shared segment. The largest split cluster counts only when ≥ `--min-split-share` (0.5) of the reads at its position end there (`ReadEvidence.split_supported()`): transposon copies give clusters that most reads run through. Split and spanning reads together demote a `break` to `review` (`reads_mixed`), since split clusters also form at true joins in repeats. Reads that leave a shared segment at one edge only, with ≥ `--min-spanning` running through the other edge (`ReadEvidence.edge_through`, over the edge widened outwards across repeat runs by `edge_window()`) and < 2 covering the segment, cut only the split edge (`_one_split_edge()`; `repeat_misjoin` becomes `misjoin`, flag `reads_one_edge`): the segment belongs to the side the reads run into. `reads.py:tandem_run()` finds a tandem array at each break, or at an end of its interval (sister chains stop at an array the junction lies in), from the contig sequence; there, spanning reads must cover the whole array and clipped ends inside it are ignored (reads from other arrays of the same satellite align inside it, clipped and with a MAPQ). `identify.py:mark_telomere()` finds telomere arrays (`detection/telomere.py:telomere_arrays()`, runs merged per strand) near the break whose chromosome end points at it (`telomere_side`); a single break moves to the array's outer edge and `misjoin`/`repeat_misjoin` calls with action `break` become `high`, other actions are unchanged (a sister-carried join of chromosome ends is a shared fusion). `breaker.py` cuts at `break_pos` (0-based, cut before that base), names pieces `_b1…`, and writes AGP v2.1 with every output sequence.

**Report templates and TSV versions**: generated `.Rmd` files inline `common.R` (`plotting.py:inline_common_r()`), so they never run helpers from another dnadis version. Each template's params carry `output_schema`; bump it when a template starts to read TSV columns or values that older runs did not write. `refresh_reports.py` refuses to re-render a report whose generated `.Rmd` records an older schema (or none), since its TSVs predate the template; a dnadis rerun regenerates them. Templates check required columns with `require_columns()` instead of falling back silently.

**Compleasm (BUSCO) evaluation**: Phase 15 runs compleasm once on the full assembly; `compleasm.py:derive_chrs_non_chrs_compleasm()` splits the full table into chromosomal contigs (`chrom_assigned` and `chrom_fragment`) and non-chromosome contigs (everything else). Requires `--compleasm-lineage` (e.g., `eukaryota`, `viridiplantae`, `embryophyta`). Optionally specify `--compleasm-library` for pre-downloaded lineage files to avoid runtime downloads. Results are stored as `CompleasmResult` dataclass fields on `AssemblyResult` (`compleasm_chrs`, `compleasm_non_chrs`) and included in `comparison_summary.tsv` columns (`compleasm_lineage`, `compleasm_chrs_S/D/F/I/M`, `compleasm_non_chrs_S/D/F/I/M`). The detection module is in `detection/compleasm.py`, which parses compleasm's `summary.txt` output format. Cached results are reused if the output directory already contains a `summary.txt`. The reference gets one run too (`compleasm.py:submit_reference_compleasm()`, called in `main()` inside the executor scope, stored as `ReferenceContext.compleasm`, a `ReferenceCompleasm`: submitted at once with `--cluster`, else on first use, since the local executor runs jobs on submission), in `reference/compleasm/`; `derive_reference_compleasm()` splits it into nuclear chromosomes and the rest, and `reference/reference.compleasm_summary.tsv` (comparison_summary's `compleasm_*` columns) is the reference row of both reports' BUSCO tables (`__REF_COMPLEASM__`, `common.R:read_reference_compleasm()`). The species tree's reference leaf uses the same run (`run_phylogeny(ref_compleasm_future=)`, `None` with `--phylo-skip-reference`). `main()` collects it before the executor closes, which cancels jobs nobody waited for.

**Own-assembly redundancy evidence** (`detection/redundancy.py`, does not change classes): phase 6 also submits `detect_redundancy()`, an `asm20 -c` alignment of every non-chromosome-length contig (minus organelle calls; rDNA calls stay in, so a copy of a chromosome's NOR array is reported) to the chromosome-length contigs. Per contig and target it keeps the best window (about 1.5× the contig's length) by query coverage, with gap-compressed identity from the `de` tag; repeat-only hits scatter and do not fill a window. In phase 12, once read depth is in, the best window and the median depth over it (`target_depth_ratio`, from `read_depth/depth.regions.bed.gz`) go to the `redundancy_*` contig_summary columns. Input FASTAs are rewritten only when their content changes (`io_utils.py:replace_if_changed`) and the PAF is reused only while newer than both. This is stage 1 of replacing the `chrom_debris`/`debris` classes with evidence-defined ones (haplotig, assembly duplicate, extra copy); classes do not use it yet. `is_own_assembly_copy()` is used by sister anchoring (`no_call_redundant`, 98% haplotig floor) and by `scaffolding.py:_own_assembly_copies()` (90% floor; the haplotig arm only against a contig assigned to the fragment's own reference, since half-depth gametologs and paralogs also align; copies overlapping a chromosome end and extending past it are excluded too, because RagTag does not merge overlaps), which keeps such `chrom_fragment` contigs out of scaffold joins, emits them on their own and sets `scaffold_exclusion` = `own_assembly_copy`: the reference-footprint demotion to `chrom_debris` misses haplotigs when the reference is divergent, and RagTag places them at a chromosome end with near-zero location confidence. Haplotig chrom_fragments are still `chrom_fragment` everywhere else (chrs FASTA, compleasm chrs, subgenome inference, phylogeny) until stage 2.

## Testing Philosophy

Tests are in `tests/` directory (7 test files, ~165 tests):
- Unit tests: Test individual functions with minimal dependencies
- Integration tests: Marked with `@pytest.mark.integration`, may download large reference files (Arabidopsis TAIR10)

**Integration test caching**: Downloaded reference files are cached in `data/` directory to speed up subsequent test runs.

**Test data**: Tests use real biological data (Arabidopsis TAIR10 reference) to ensure the tool works with real-world inputs, not just synthetic test cases.

## External Dependencies

**Required command-line tools**:
- miniprot - protein-to-genome alignment
- gffread - GFF3/FASTA processing
- blastn - organelle/rDNA detection

**Optional command-line tools**:
- minimap2/mm2plus - nucleotide synteny and read alignment
- samtools - BAM/CRAM handling
- mosdepth - window depth from the sorted read BAM
- isa-l (igzip) / pigz - fast decompression of non-BGZF gzipped reads
- centrifuger - cobiont detection
- infernal (cmscan) - structure-based rRNA annotation with Rfam models (rDNA consensus building; enabled by default, skip with --skip-rdna-consensus)
- cd-hit (cd-hit-est) - sequence clustering for rDNA consensus building (enabled by default, skip with --skip-rdna-consensus; falls back to a BLAST-based representative when absent)
- compleasm - BUSCO completeness evaluation (requires `--compleasm-lineage`; skip with `--skip-compleasm`; **install in a separate conda environment** due to dependency conflicts — see README.md)
- mafft, trimal, iqtree - per-gene MSA, trimming, and ML tree inference for the cross-assembly species tree (multi-assembly + `--compleasm-lineage`; skip with `--skip-phylogeny`)
- Rscript (with ggplot2, dplyr, etc.; ggtree + ape for the species-tree plot) - visualization

**Python packages**:
- intervaltree - efficient overlap detection
- executorlib + pysqa + h5py (optional) - SLURM job submission for `--cluster` mode (`conda install -c conda-forge executorlib pysqa h5py`)

All external tools are called via subprocess with proper error handling. Use `utils/io_utils.py:have_exe()` to check availability before calling.

## Output Files Reference

**FASTA outputs** (bgzip-compressed by default via `io_utils.py:BgzfWriter`; `--uncompressed-fasta` for plain): `*.chrs.fasta.gz`, `*.organelles.fasta.gz`, `*.rdna.fasta.gz`, `*.cobionts.fasta.gz`, `*.circles.fasta.gz`, `*.debris.fasta.gz`, `*.unclassified.fasta.gz`, per-subgenome `*.chrs.<sg>.fasta.gz`. With `--scaffold`: `*.chrs.scaffolds.fasta.gz` (+ per-subgenome splits) and `*.chrs.scaffolds.agp`; `chrs` stays contig-level. Every classification maps to exactly one class FASTA (`fasta_output.py:_CATEGORY_BY_CLASS`). Redundant copies are symlinks: a per-subgenome file when one subgenome holds every chromosome contig, and `chrs.scaffolds` when scaffolding made no joins. `scaffold_chromosomes()` places fragments into input scaffold gaps where the reference brackets them, and emits every chromosome contig it did not join (fragments beside a T2T copy that fit no single gap, `extra_copy` contigs, own-assembly copies, sister-placed contigs, RagTag-unplaced) on its own, so the scaffold set covers the whole `chrs` class. Pairwise synteny reads `AssemblyResult.chrs_fasta` (scaffolds when present: the comparison report lays out pills from the AGP). `fasta_output.py:find_stale_outputs()` warns about FASTA/AGP files at the prefix that the run did not write.

**TSV outputs**:
- `*.contig_summary.tsv` - Per-contig classification with all evidence fields
- `*.gaps.bed` - Scaffold gaps (runs of ≥10 N) in the input sequences; only when the input has gaps
- `*.evidence_summary.tsv` - Synteny evidence per contig × reference
- `*.segments.tsv` - Individual synteny segments from chain parsing
- `*.macro_blocks.tsv` - Aggregated synteny macro-blocks
- `*.ref_lengths.tsv` - Reference chromosome lengths, kind and telomere calls at each end (cached in `reference.ref_telomeres.tsv`; drawn as rounded reference pill ends in the comparison synteny plot)
- `*.cobionts.tsv` - Detailed cobiont summary with taxonomic lineage (if cobionts detected)
- `*.rdna_annotations.tsv` - rRNA sub-feature annotations in TSV format (produced by default; skip with `--skip-rdna-consensus`)
- `*.rdna_arrays.tsv` - rDNA array locations per contig (produced by default when arrays are detected; skip with `--skip-rdna-consensus`)

**GFF3 outputs**:
- `*.rdna_annotations.gff3` - Hierarchical rRNA gene annotations with 18S, 5.8S, 25S, ITS1, ITS2 sub-features (produced by default; skip with `--skip-rdna-consensus`)

**Visualization** (enabled by default; skip with `--skip-plot`; requires rmarkdown + pandoc):
- `*.unified_report.html` - Self-contained HTML report with all plots (chromosome overview, classification bar, depth overview, cobiont table)
- Individual PDFs (`*.chromosome_overview.pdf`, etc.) are also exported from within the report

**Output directory structure** (uniform for single- and multi-assembly):
```
{output_dir}/
  reference/
    reference.ref_lengths.tsv
    reference.ref_proteins.fa           # protein mode
    reference.ref_gff3.filtered.gff3    # if GFF3 provided
    reference.ref_telomeres.tsv(.json)  # cached reference telomere calls
  {assembly_name}/
    {assembly_name}.contig_summary.tsv
    {assembly_name}.chrs.fasta.gz
    ...
  {assembly_name_2}/                    # multi-assembly only
    ...
  comparison_summary.tsv                # multi-assembly only (≥2 assemblies)
  chromosome_completeness.tsv           # multi-assembly only (≥2 assemblies)
```

See `docs/output_formats.md` for complete column documentation.
See `docs/phylogeny.md` for how per-leaf BUSCO single-copy accounting handles the different ploidy combinations (collapsed haploid, polyploid reference, polyploid query, polyploid both), tree rooting, and phylogeny-only outgroups.

**Phylogeny-only outgroups (`--phylo-outgroup-only NAME`)**: Marks a query assembly as a distant taxon used solely to root the species tree. Such an assembly runs a minimal pipeline — compleasm only, via `cli.py:run_outgroup_assembly()` — and is partitioned out of the `results` list in `main()` *before* the per-assembly loop, so it never reaches comparison TSVs, pairwise synteny, or reporting (exclusion is structural, not a per-site filter). It is collected into a separate `outgroup_results: list[OutgroupAssembly]` passed to `run_phylogeny()`, which builds its leaves with `phylogeny/busco_extraction.py:build_outgroup_only_leaves()` — subgenomes are inferred from the outgroup's *own* contig-name suffixes via `split_chrom_subgenome` (no classifications exist in the minimal path), and contigs without a suffix pool into one leaf. The outgroup auto-roots the tree (its leaf labels become the IQ-TREE outgroup clade), superseding `--phylo-outgroup`. The flag is repeatable, accepts comma-separated lists, requires multi-assembly mode + `--compleasm-lineage`, and requires ≥1 remaining non-outgroup assembly. Contrast with `--phylo-outgroup NAME` on a regular assembly, which runs the full pipeline and uses `build_outgroup_leaves()` (ploidy + reference-assignment-quality based).

## Plot Design Guidelines

When creating or modifying visualizations:

- **Maximum width**: 7.2 inches for all PDF outputs (fits standard page margins)
- **DPI**: 300 for print-quality output
- **Device**: Use `cairo_pdf` for better font rendering
- **HTML versions**: Create interactive HTML versions using ggiraph where appropriate
- **Font**: Use a consistent base font family (e.g., "Helvetica" or system default)
- **Colors**: Use colorblind-friendly palettes where possible

## Modifying Classification Logic

Classification happens in `classification/classifier.py:classify_all_contigs()`. The function applies a decision tree:

Before the decision tree, reference assignment runs for contigs that have synteny evidence. In nucleotide mode, each contig is assigned to the reference chromosome with the highest reference span fraction: `ref_span_bp / ref_length`. This metric is size-normalized and correctly handles translocations between chromosomes of unequal size by answering "what fraction of the reference chromosome does this contig represent?" — the biologically meaningful question for chromosome assignment. This metric is computed directly in `chain_parsing.py` from reference lengths extracted from the PAF file. In protein mode, raw synteny score is used because miniprot PAF does not carry reference chromosome lengths.

After initial assignment, `_resolve_reciprocal_translocations()` in `cli.py` detects and corrects a specific assignment error: when exactly two contigs are both assigned to the same reference chromosome and their shared second-best reference is empty, this is the signature of a reciprocal translocation. The weaker contig (lower ref span fraction for the disputed reference) is reassigned to the empty partner reference. Fragments whose second-best reference matches the resolved partner are also moved. The function guards against polyploid false positives by requiring exactly 2 competing main contigs and meaningful partner coverage (>5%) from both.

Each contig is scored independently. Multiple contigs can still be assigned to the same reference (valid for polyploids).

1. Organelle complete / partial set, then organelle debris (see **Organelle calls** under Common Gotchas; organelle debris is assigned here, ahead of every class below)
2. rDNA (if BLAST coverage ≥50%)
3. Chromosome assigned (if length ≥ `--chr-like-minlen` and passes ALL synteny gates)
4. Chromosome unassigned (if length ≥ `--chr-like-minlen` but failed synteny gates)
5. Cobiont (if centrifuger score ≥1000 AND coverage ≥0.50; two-gate filtering prevents false positives from conserved genes)
6. Chromosome debris (if high coverage/identity vs assembled chromosomes)
7. Chromosome fragment (if length < `--chr-like-minlen` but passed the synteny gate, i.e. has a `best_ref`, AND its reference footprint is not redundant with a longer placed contig). Redundant ones (footprint ≥80% contained in a longer contig at chain identity to the reference ≥ `--fragment-debris-min-identity`: 0.98 in nucleotide mode, 0.90 in protein mode, `classifier.py:FRAGMENT_DEBRIS_MIN_IDENTITY`) become chromosome debris instead. Containment is computed from each contig's merged reference intervals (`macro_block_rows`), using the reference as a shared coordinate system. Chromosome fragments are grouped with chromosomes for `chrs.fasta.gz`, the per-subgenome FASTAs, the compleasm `chrs` subset, phylogeny BUSCO extraction, and reference-guided scaffolding, but are excluded from full-chromosome-only quality metrics (chromosome-scale count, weighted identity) and rearrangement analysis. Fragments participate in `infer_query_subgenomes()` exactly like `chrom_assigned` fragments (`is_chromosome_scale=False`): they inform the cluster fit and receive a `query_subgenome`/`query_subgenome_grp` via nearest-cluster assignment, but are excluded from the chromosome-scale copy count that sets `k`. In scaffolding they are members (not anchors); when a reference has *no* `chrom_assigned` contig and survives only as fragments, those fragments seed a scaffold group keyed by their inferred subgenome group so the chromosome is still ordered against the reference.
8. Debris (if reference coverage >50% or protein hits ≥2)
9. Unclassified (no evidence)

After the decision tree, a **circular-element reroute pass** (`classifier.py:apply_circular_reclassification()`) runs before subgenome inference and naming. It sets `is_circular` on every contig (when circularity is known) and relabels a circular contig to `circular_element` **only** if its current classification is in an explicit allowlist — `{chrom_fragment, chrom_debris, chrom_unassigned, debris, unclassified}`. Circular organelles, cobionts, rDNA arrays, and confident `chrom_assigned` chromosomes are preserved (a circular chloroplast stays `organelle_complete`; a circular bacterial cobiont stays `cobiont`). Circularity is resolved once per assembly in `cli.py` via `sequence_utils.py:resolve_circular_contigs()` (from `--circular-fasta`/`--circular-list`, an auto-detected `*.circ.fasta*` sibling, or the hifiasm `ptg*c`/`utg*c`/`h1tg*c` name heuristic; organelle detection uses the same set to prefer circular candidates). Orthogonally, `depth_ratio` (contig `depth_median` ÷ single-copy depth) is computed after read-depth analysis as an amplification signal; it annotates but does not gate the class. Single-copy depth (`analysis/copy_number.py:single_copy_depth()`) is the lowest group of chromosome-scale `chrom_assigned` depth medians (all `chrom_assigned` when none is chromosome-scale; sorted, split at > 1.3-fold steps; sex chromosomes left out, since in the heterogametic sex large ones would make the lowest group) holding ≥ 25% of their bp, not their median: where an assembler kept one of two copies a percent apart (homeologs or haplotypes treated as alleles), about half the chromosome sequence sits at 2× and the median fell on it. `collapsed_bp()` counts each contig's bp in 10 kb bins at ≥ 1.5× that depth (repeats, and identical haplotype stretches, count too); `copy_number.py:n_collapsed_copies()` counts copies (`ref_copy`) with ≥ half their length collapsed (`n_collapsed`, mirrored in `common.R:compute_chrom_contiguity()`, `+Nc` badges), and the log names the chromosomes with collapsed copies (a share of chromosome bp would warn on diffuse high-depth stretches: up to 25% of one assembly's chromosome sequence with no copy above 0.34). `depth_ratio` needs only `--reads`; `collapsed_bp` also needs `read_depth/depth.regions.bed.gz` and stays empty without it (`n_collapsed` 0 in the reports, empty in `chromosome_completeness.tsv`, like `n_chr_collapsed`). `target_depth_ratio` divides by the same depth, so `is_own_assembly_copy()`'s haplotig arm compares both ratios with 0.75 × the matched chromosome contig's `depth_ratio` (`host_depth_ratio`, floor 1): where an assembler kept one of two copies, the contig is at 2× and copies it assembled apart sit at 1×. The limit follows the whole contig's median, so where a contig is collapsed over only part of its length a full-depth extra copy of one of its single-copy regions also passes. Flag only: classes, copy counts and subgenome sets do not use it. `circular_element` contigs get their own `*.circles.fasta.gz` and are excluded from `chrs.fasta.gz`, the compleasm `chrs` subset, phylogeny, and scaffolding (all of which key on `{chrom_assigned, chrom_fragment}`).

**Confidence levels** are assigned inline within `classify_all_contigs()` per category (gene proportion, GC deviation, coverage, identity, protein hits); `circular_element` is assigned high confidence since assembler circularity is strong structural evidence. GC deviations (and the assembly GC baseline) use GC with rDNA arrays left out (`cli.py:_gc_without_rdna_arrays()`, `rdna_consensus.py:rdna_gc_mask_spans()`; contigs more than half rDNA keep whole-contig GC), so a NOR array does not lower a chromosome's confidence. `blast.py` caches: `run_blastn_megablast()` reuses an output only while `<output>.args` records the same options (`reuse_unrecorded=False` for callers whose options changed since outputs lacked the record), and `run_makeblastdb()` only while `<db>.source` names the same input FASTA.

## When Modifying Synteny Block Building

The synteny block building algorithm in `chain_parsing.py` is critical for performance. Key optimizations:

- **Interval tree filtering**: Uses `intervaltree` package for O(n log n) overlap detection
- **Chain scoring**: Uses `assign_chain_topk=3` (configurable via `--assign-chain-topk`) to consider top-K chains per contig × reference, not just the best chain

If modifying chain parsing, ensure you handle both PAF (minimap2) and miniprot PAF formats correctly. Miniprot PAF includes gene IDs in alignment records.

## Configuration File Schema

`utils/config.py:CONFIG_SCHEMA` maps TOML sections to argparse argument names. To add new configurable parameters:

1. Add CLI argument in `cli.py:parse_args()`
2. Add mapping in `config.py:CONFIG_SCHEMA`
3. Update `--dump-config` template in `config.py:dump_config_template()`

CLI arguments always override config file values.
