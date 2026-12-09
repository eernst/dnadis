# One-copy chrM ("master circle") from a mitochondrial repeat graph

Status: design proposal with a prototype (`dev/organelle_graph/`). Nothing is
wired into the `dnadis` package yet.

## Problem

Plant mitochondrial genomes recombine across repeats, so an assembler's chrM
contig is often a walk through the repeat graph rather than one genome copy.
dnadis calls such a contig `organelle_complete` when it covers the reference
(`--chrM-max-len-ratio` defaults to 3.0 for this reason), but writes it as is.
It cuts a single unit only for chrC (`OrganelleThresholds.cut_units`,
`find_concatemer_unit()`), where a long contig is a tandem concatemer. A chrM
walk is not tandem: its repeat copies sit at varying offsets, and no
contig interval is one genome.

Goal: from any input assembly, write as chrM the **shortest circular sequence
that holds every supported base of the mitochondrial sequence once, passing
repeats as often as the topology needs**, and report the alternatives. Never
drop sequence because it is missing from the reference.

### Test case: SC566 sorghum (hifiasm ONT + UL, polished with dorado)

* chrM is `scaffold_13` = hifiasm `ptg000019l`, 866,743 bp, linear,
  `organelle_complete` with len_ratio 1.85 against BTx623 `NC_008360.1`
  (468,628 bp).
* hifiasm `p_utg` mito subgraph: 8 unitigs (95, 105, 127, 180, 236, 256, 271,
  300), 1,174,803 bp of segment sequence joined by 35-78 kb overlaps;
  `utg000236l` is a dead-end tip.

## Prior art

| Tool | Reads | How it chooses a path | Relevance |
|---|---|---|---|
| GetOrganelle (Jin et al. 2020, Genome Biol) | Illumina WGS | Labels graph contigs by seed database, estimates each contig's multiplicity from coverage under graph constraints, then enumerates every circular configuration consistent with it; `get_organelle_from_assembly.py` takes an external (SPAdes-style) graph | The multiplicity + "all configurations" approach is what the circulation step below does; not usable as a tool here (no WGS short reads; graph model assumes fixed k overlaps) |
| Oatk (Zhou et al. 2025, Genome Biol) | HiFi (syncasm); `pathfinder` also accepts external GFAs, hifiasm included | Annotates nodes as mito/plastid/nuclear with HMM gene profiles (OatkDB), estimates copy numbers from coverage, searches the best-supported path | Closest to this design; pathfinder on the hifiasm GFA is the natural external comparison. Mito and plastid, not plastid-only |
| PMAT2 (2025, iMeta) | ONT/HiFi/CLR | Extends from high-confidence seed contigs; BFS path resolution | ONT-native assembler; only abstracts read |
| MitoHiFi | HiFi | Picks the hifiasm contig closest to a reference, circularises by self-overlap | = option 1 below; designed for animal mitogenomes |

(Oatk and PMAT2 scoring details are from abstracts and search snippets; read
the methods or code before citing.)

## Options evaluated

### 1. Choose among input contigs

No general rule helps. Every SC566 assembly walks the graph differently:
hifiasm without UL 567 kb linear + 259 kb circular, hifiasm UL hap1 954 kb,
the collaborators' hifiasm 487 + 132 kb, Flye 8 pieces, and this one 866 kb.
None is one copy, and the read data below show none can be (SC566's
mitochondrial DNA is a mix of two arrangements). Choosing among contigs only
works when the assembler already wrote a master circle; dnadis does that
already (whole circles rank first, then length closest to the reference).

### 2. Walk an assembly graph (recommended, generalised)

Tried in two steps.

**2a. Segment-level walk on the hifiasm GFA** (`dev/organelle_graph/master_circle.py`).
Seed segments by alignment to `--chrM-ref` (≥ 50% of the segment aligned,
more to chrM than to chrC; this excludes the plastid unitigs 344/347 and the
nuclear unitigs with mito insertions), take the seed component holding the
most reference, add segments enclosed by it, then find the shortest closed
walk visiting every segment (Held-Karp over oriented segments).

* The dead end is an artefact: the free end of `utg000236l` (91 kb) is the
  reverse complement of `utg000256l` 22.8-113.9 kb and overlaps the prefix of
  `utg000300l-` by 24,566 bp. hifiasm dropped that link because a longer
  overlap (256+ -> 300-, 38.8 kb) leaves the same end. Suffix-prefix
  alignment of dead ends against segment starts restores it.
* After the repair, the shortest walk is **998,667 bp**. A string graph from
  long reads does not collapse repeats shorter than the reads: repeat copies
  sit inside different unitigs (e.g. 56 kb shared by `utg000095l` 10-67 kb
  and `utg000271l` 92-149 kb, with no link between them), so any walk that
  covers every unitig repeats that sequence. A segment-level walk on an
  overlap graph cannot give one copy.

**2b. Repeat-collapsed de Bruijn graph of the organelle sequence**
(`dev/organelle_graph/dbg_circle.py`). This is the recommended design (below).

### 3. Run an organelle assembler when `--reads` are given

Not recommended as the core. It adds heavy dependencies and a read-type
matrix (Oatk: HiFi; GetOrganelle: short reads; PMAT2: long reads, slow
correction), and the assembler's graph still needs the same path choice. Its
graph could be an optional extra input to the step below (`--organelle-gfa`).

## Recommended algorithm

Input: the sequence that already holds the organelle. That is the chrM
contig(s) dnadis selected (complete, or the partial set) and, optionally,
the organelle subgraph of an assembly GFA (step 2a's seeding). Also the reads
when `--reads` is given.

1. **Collapse repeats.** Build a compacted de Bruijn graph of the input
   sequences, k = 1001 (odd). Every repeat of ≥ k bp becomes one node
   whatever the input was (a walk passing it twice, unitigs each holding a
   copy, overlapping unitigs). A linear contig that ends inside a repeat is
   joined to the other copy's continuation by the shared k-mers, so dead ends
   inside repeats disappear without a link repair.
2. **Make near-identical repeat copies identical** (≤ `max_div`, 1%):
   simple bubbles (two one-unitig branches between the same nodes, lengths
   and alignment within `max_div`) keep the branch with more input copies;
   dead-end tips at an input end whose sequence matches the other branch out
   of the same node are trimmed off that end. Rebuild until stable. Copies
   of one repeat differ in a polished contig (and more so near its ends,
   where consensus is weakest); without this, every difference splits a
   repeat.
3. **Read support (with `--reads`).** Map the reads already aligned to the
   chrM contig(s) (dnadis keeps the read BAM for depth) to the node sequences.
   Each collapsed repeat is one target, so node depth is proportional to its
   copy number. Then:
   * single-copy depth = median depth of nodes ≥ 10 kb with depth within
     0.5-1.5x of the median;
   * nodes ≥ 5 kb below 0.15x of the median are **removed** (unsupported);
   * nodes below 0.5x of the median are **optional** (the walk may use them;
     short nodes are under-counted because reads spanning them align
     primarily to their neighbours; low-depth long nodes are minor
     arrangements);
   * copy-number caps: max(1, round(depth / single-copy depth)).
   Without reads every node is required and uncapped. All sequence is kept,
   so unsupported branches lengthen the circle; the report says so.
4. **Shortest covering circulation.** One integer variable per bidirected
   edge (a link and its reverse complement). Constraints: each node's two
   ends are used equally often (so one closed walk can pass them all); each
   required node is visited at least once; visits over a cap cost a large
   penalty (soft caps, so a circle always exists when the graph allows one,
   and the excess is reported); the used edges connect all required nodes
   (cuts added lazily on the node graph). Objective: total walk length,
   Σ visits × node length − Σ edge uses × overlap. Solved with HiGHS
   (`scipy.optimize.milp`) in well under a second for tens of nodes.
5. **Spell one circuit.** Hierholzer's algorithm on the chosen multigraph,
   taking first, at each repeat exit, the branch that continues along the
   reference by the smallest forward step. Count the circuits with the same
   multiplicities (BEST theorem): the number of alternative configurations.
   The circle is then oriented and rotated like any organelle circle
   (`OrganelleLayout`, basis `reference`).
6. **Checks.** Every input base and every GFA segment is in the circle
   (alignment, as in the table below); report reference coverage, collinear
   blocks, visits over the depth caps, removed and left-out nodes.

Visits over the caps mean the graph forces a repeat traversal the reads do
not support. Either a junction is missing from the input, or the genome is a
population of arrangements that no single circle holds. Read paths across
nodes (consecutive split alignments) tell which: a missing junction shows up
as reads joining two node ends that the graph does not link.

## Prototype results on SC566

All inputs used the polished `scaffold_13` and/or the p_utg mito unitigs;
k = 1001, max_div 1%. Reads: all SC566 ONT reads ≥ 5 kb (21 GB FASTQ),
minimap2 `map-ont` against the chrM sequence and BTx623 chrC; alignments
≥ 1 kb at ≥ 95% identity counted.

| Input | Nodes | Shortest circle | Notes |
|---|---|---|---|
| p_utg, segment walk (2a) | 8 segments | 998,667 bp | repeats inside unitigs counted per unitig |
| scaffold_13 | 77 → 21 (18 bubbles, 1 end tip) | 860,135 bp | contig fully contained; divergent copies force a second pass |
| p_utg unitigs | 6 | 601,016 bp | lacks the flank of the 12.4 kb repeat (in the contig only) |
| contig + unitigs | 134 → 27 | 1,118,690 bp | every divergent branch forks the repeats |
| contig + unitigs, read support | 27, 4 removed, 5 left out | **601,017 bp**, 2 configurations | see below |

**Most of the divergent sequence in scaffold_13 has no read support.** In
the contig-only graph, five branches (~100 kb, contig positions 128-310 kb)
run parallel to reference-like copies between the same repeat nodes and are
only 77-94% identical to BTx623 and to SC566's own copy. They are in the
unpolished hifiasm contig too (99.9%), so polishing did not cause them, but
in none of the p_utg unitigs; hifiasm probably patched them in from a few
ultra-long reads. Read depth over them in the contig (reads ≥ 95% identity):

| Contig interval | Divergent branch | Reference-like partner |
|---|---|---|
| 128-161 kb (32 kb) | 1.7x | 303x |
| 194-204 kb | 0x | 309x |
| 204-207 kb | 0x | 289x |
| 218-232 kb | 6.4x | 323x |
| 269-310 kb (41 kb) | **176x** | **49x** (528-569 kb) |

The first four (~58 kb) are unsupported. The fifth is reversed: the copy
that differs from BTx623 is the supported one, and is kept. In the combined
graph (contig + unitigs) the nodes removed for low depth are u5, u8, u12 and
u23 (79.5 kb, 0-14x); five short or minor nodes (18.3 kb, incl. u24 at 69x)
are optional and left out of the circle.

**Final circle (601,017 bp):**

* holds all 8 p_utg mito unitigs (≥ 99.96%) and 93.9% of scaffold_13 (the
  rest is the unsupported divergent sequence);
* covers the same fraction of BTx623 as scaffold_13 itself (0.9307 by
  minimap2 asm10, primary hits ≥ 1 kb), so no reference-matching sequence is
  lost;
* is collinear with BTx623 except for one extra pass through reference
  ~32-138 kb (`sc566_circle_vs_btx623.png`);
* 418 kb of distinct read-supported sequence; repeats passed u1 (103 kb) ×2,
  u3 (29.7 kb) ×3, u17 (24.4 kb) ×2.

**Why not ~470 kb.** With depth caps (single-copy depth 278x), the circle
still needs u1, u3 and u17 once more than their depth allows. The cause is
u1, 103 kb at single-copy depth (319x), whose last 12.4 kb is the BTx623
12.4 kb repeat (ref 12.9-25.3 kb = 126.2-138.7 kb). In SC566 reads:

* depth over that 12.4 kb is single-copy (336-388x against ~330x over the
  rest of u1);
* reads leave it to u2 (150 reads) or to u25 (184 reads), together about the
  single-copy depth;
* u2 and u25 are entered only from u1 (other junctions at u1, u2 and u25:
  one read each). Of the read-spanned junctions with ≥ 2 reads, only two
  have no graph path between the node ends: u23+ -> u15+ (46 reads; u23 is
  the removed 14x node, a minor variant beside u14) and u17+ -> u9+
  (2 reads). Neither touches u1. (Split alignments skip short nodes, so a
  read junction counts as missing only when no graph path of ≤ 10 kb joins
  the two ends.)

So SC566's mitochondrial DNA is a population of two arrangements at about
45:55 at this repeat, and no single circle holds u2, u25 and one copy of u1.
The earlier "~470 kb distinct" estimate included the ~58 kb of unsupported
divergent sequence; read-supported distinct sequence is ~418 kb, and 601 kb
is the shortest single circle that holds it. dnadis should write it and
report the over-cap visits, not force a shorter sequence.

## CLI and output changes

New behaviour for chrM (and any organelle not in `cut_units`) when a complete
or partial-set call exists and its length ratio exceeds a threshold, or
always with the option on:

* `--chrM-master-circle {auto,off}` (default `auto` once validated; `off`
  keeps today's behaviour). `auto` builds the circle when the selected chrM
  contig is longer than `--chrM-circle-min-ratio` (1.2) x the reference or
  when the call is a partial set.
* `--organelle-gfa PATH` (optional, repeatable per assembly in FOFN mode):
  assembly graph whose organelle subgraph (seeded by `--chrM-ref` alignment)
  is added to the input sequence. hifiasm `p_utg`/`r_utg` and any GFA 1 with
  `<n>M` overlaps.
* `--organelle-graph-k` (1001), `--organelle-repeat-max-div` (0.01).
* Reads come from `--reads` (the existing depth BAM, reads on the chrM
  contigs remapped to the node sequences). No new read option.

Outputs:

* `*.organelles.fasta.gz`: `chrM` is the circle, oriented and rotated as
  today (`organelle_origin`, `organelle_layout` describe it).
* `*.debris.fasta.gz`: the input contig whole, as `chrM_walk` (like
  `chrC_concatemer`/`chrC_untrimmed`), and any input contig the circle
  replaced as `chrM_walk_2`, ...
* TSV: the contig's row stays `organelle_complete`; `organelle_unit` stays
  empty (the circle is not a contig interval). New column `organelle_graph`:
  `circle;len=601017;nodes=27;removed=4;left_out=5;repeats=u1x2,u3x3,u17x2;over_cap=u1+1,u3+1,u17+1;configurations=2`
  (empty when no circle was built). `organelle_ref_cov` etc. describe the
  circle.
* `<asm>.chrM_graph.gfa`: the repeat graph (S with `LN`, `dp` depth, `cn`
  cap, `vs` visits; L with `rc` spanning-read counts) and the circle as a P
  line; loads in Bandage.
* `<asm>.chrM_graph.tsv`: one row per node: length, input copies, read
  depth, cap, visits, status (`required`, `optional_used`, `optional_left_out`,
  `removed_unsupported`), reference interval and strand.
* Summary: `chrM_found=yes` with `chrM_n_contigs` = input contigs used.

Code: a new `dnadis/detection/organelle_graph.py` (dBG, homogenise,
circulation, circuit, checks), called from `call_organelles()` after
selection; the circle sequence travels in `OrganelleCalls` (e.g.
`constructed[organelle]`) and `ContigClassification` gets
`organelle_constructed: bool`, so `write_classified_fastas()` writes it
instead of `organelle_sequence()` and puts the contig in debris.

Dependency: `scipy` (HiGHS) for the integer program, imported lazily; without
it the feature logs a warning and stays off. Alignment uses the existing
minimap2/mm2plus wrapper. Cost on SC566: < 1 min for the graph and
circulation; read remapping is bounded by the reads on the chrM contigs.

## Limitations and open questions

* **One circle is a representation, not the molecule.** When reads show
  arrangements at comparable frequency (SC566: 45:55), the shortest circle
  passes some single-copy sequence twice. Option for later: also write the
  minimum set of circles consistent with the depth caps (the circulation
  without the connectivity cuts), as `chrM_sub1`, ... in a separate FASTA.
* **Thresholds from one genome.** The depth rules (0.15x removal, 0.5x
  optional, ≥ 5 kb) and max_div 1% are tuned on SC566 only. Test on L53 and
  Cateto chrM, on a plastome (should reduce to today's unit), and on a
  simulated recombining mitogenome before turning `auto` on.
* **Without reads** nothing is removed, so assembler-patched junk (like the
  SC566 divergent copy) lengthens the circle. Read support should be the
  default whenever `--reads` is given; without it, report the circle as
  `unverified`.
* **Homogenising drops copy variants.** A real SNP between two copies of a
  repeat is collapsed into one; the edit count is logged. The threshold must
  stay well below the divergence of genuinely different sequences.
* **Repeats shorter than k** are not collapsed. Plant mitogenomes have many
  short repeats, but those do not affect the walk length.
* **Missing junctions.** When a repeat's second entry is in neither the
  contig nor the GFA, dnadis cannot invent it; read paths can show it but
  the graph has no sequence for it. Report the over-cap nodes and the
  junctions reads support.
* **Equal alternatives.** Configurations are counted, one is written (the
  most reference-collinear by the greedy circuit). Writing all of them is
  cheap for small counts (SC566: 2).
* **chrC.** The same machinery would replace `find_concatemer_unit()`, and
  the two plastome isomers come out as the 2 configurations. Not proposed
  until the chrM path is validated.

## Files

* `dev/organelle_graph/master_circle.py`: segment-level prototype (GFA
  subgraph seeding, tip detection and suffix-prefix repair, Held-Karp walk).
* `dev/organelle_graph/dbg_circle.py`: de Bruijn prototype (homogenise,
  circulation with optional nodes and soft caps, guided Hierholzer, BEST
  count). Needs scipy (`~/miniconda3/envs/alignment` has it).
* `dev/organelle_graph/supported_circle.py`: two-pass driver for the
  read-supported circle (write node FASTA; map reads; rerun with the PAF).
  Writes `*.circle.fa`, `*.nodes.tsv` (depth, cap, visits, status) and
  `*.junctions.tsv` (read-spanned junctions, in graph or not, circle uses).
  Reproduces the 601,017 bp SC566 circle.
* `dev/organelle_graph/sc566_circle_vs_btx623.png`: scaffold_13 and the
  circle against BTx623 chrM.
* SC566 working files (not in the repo):
  `al-tolerance/results/sc566_chrM/master_circle/`: logs per run,
  `combined_supported_half.circle.fa` (601 kb circle),
  `reads_vs_s13.paf`, `reads_vs_unitigs.paf`, `combined_unitigs.fa`,
  `combined_capped.log`, `sc566_supported.{circle.fa,nodes.tsv,junctions.tsv,summary.txt}`, dotplot.
