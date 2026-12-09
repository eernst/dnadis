# One-copy chrM ("master circle") from a mitochondrial repeat graph

Status: design proposal with a prototype (`dev/organelle_graph/`). Nothing is
wired into the `dnadis` package yet.

## Problem

Plant mitochondrial genomes recombine across repeats. As a result, an
assembler's chrM contig is often a walk through the repeat graph rather than
one copy of the genome.

dnadis calls such a contig `organelle_complete` when it covers the reference,
but writes it out unchanged. `--chrM-max-len-ratio` defaults to 3.0 for this
reason.

dnadis cuts out a single unit only for chrC (`OrganelleThresholds.cut_units`,
`find_concatemer_unit()`), because a long chrC contig is a tandem concatemer.
A chrM walk is not tandem: its repeat copies sit at varying offsets, so no
contig interval is one genome.

Goal: from any input assembly, write as chrM the **shortest circular sequence
that holds every supported base of the mitochondrial sequence once, passing
repeats as often as the topology needs**, and report the alternatives. Never
drop sequence because it is missing from the reference.

### Test case: SC566 sorghum (hifiasm ONT + UL, polished with dorado)

* chrM is `scaffold_13` = hifiasm `ptg000019l`. It is 866,743 bp, linear, and
  `organelle_complete` with len_ratio 1.85 against BTx623 `NC_008360.1`
  (468,628 bp).
* The hifiasm `p_utg` mito subgraph has 8 unitigs (95, 105, 127, 180, 236,
  256, 271, 300): 1,174,803 bp of segment sequence, joined by 35-78 kb
  overlaps. `utg000236l` is a dead-end tip.
* **dorado polish rewrote ~70 kb of `scaffold_13`.** The unpolished
  `ptg000019l` matches the unitigs and BTx623 throughout; the polished
  scaffold does not. See "Polished input" below. Unless stated otherwise,
  results here use the unpolished sequence.

## Prior art

| Tool | Reads | How it chooses a path | Relevance |
|---|---|---|---|
| GetOrganelle (Jin et al. 2020, Genome Biol) | Illumina WGS | Labels graph contigs with a seed database. Estimates each contig's multiplicity from coverage under graph constraints. Enumerates every circular configuration consistent with it. `get_organelle_from_assembly.py` takes an external (SPAdes-style) graph | The multiplicity and "all configurations" approach is what the circulation step below does. Not usable as a tool here: no WGS short reads, and its graph model assumes fixed k overlaps |
| Oatk (Zhou et al. 2025, Genome Biol) | HiFi (`syncasm`). `pathfinder` also accepts external GFAs | Annotates nodes as mito, plastid or nuclear with HMM gene profiles (OatkDB). Estimates copy numbers from coverage. Searches for the best-supported path | Closest to this design. Covers mito and plastid, not plastid only. Run on SC566 below |
| PMAT2 (2025, iMeta) | ONT/HiFi/CLR | Extends from high-confidence seed contigs; BFS path resolution | Assembler built for ONT. Run on SC566 below |
| MitoHiFi | HiFi | Picks the hifiasm contig closest to a reference and circularizes it by self-overlap | Same as option 1 below. Designed for animal mitogenomes |

(Scoring details for Oatk and PMAT2 come from their abstracts and READMEs.
Read the methods or code before citing them.)

## Options evaluated

### 1. Choose among input contigs

No general rule helps, because every SC566 assembly walks the graph
differently:

| Assembly | chrM contigs |
|---|---|
| hifiasm without UL | 567 kb linear + 259 kb circular |
| hifiasm UL, hap1 | 954 kb |
| collaborators' hifiasm | 487 + 132 kb |
| Flye | 8 pieces |
| this assembly | 866 kb |

None of them is one copy. The read data below show that none can be, because
SC566's mitochondrial DNA is a mix of two arrangements.

Choosing among contigs only works when the assembler already wrote a master
circle. dnadis already handles that case: whole circles rank first, then the
contig whose length is closest to the reference.

### 2. Walk an assembly graph (recommended, generalized)

Tried in two steps.

**2a. Segment-level walk on the hifiasm GFA** (`dev/organelle_graph/master_circle.py`).

1. Seed segments by alignment to `--chrM-ref`: at least 50% of the segment
   aligned, and more of it to chrM than to chrC. This excludes the plastid
   unitigs 344 and 347, and the nuclear unitigs that carry mito insertions.
2. Keep every seed component holding at least 10 kb of reference, plus the
   segments those components enclose.
3. Find the shortest closed walk that visits every segment (Held-Karp over
   oriented segments).

Findings:

* **The dead end is an artifact.** The free end of `utg000236l` (91 kb) is the
  reverse complement of `utg000256l` 22.8-113.9 kb, and it overlaps the prefix
  of `utg000300l-` by 24,566 bp. hifiasm dropped that link because a longer
  overlap (256+ -> 300-, 38.8 kb) leaves the same end. Aligning dead-end
  suffixes against segment prefixes restores it.
* **After the repair, the shortest walk is 998,667 bp.** A string graph from
  long reads does not collapse repeats shorter than the reads. Repeat copies
  sit inside different unitigs: for example, 56 kb is shared by `utg000095l`
  10-67 kb and `utg000271l` 92-149 kb, with no link between them. Any walk
  that covers every unitig therefore repeats that sequence, so a
  segment-level walk on an overlap graph cannot give one copy.
* **Oatk `pathfinder` on the same subgraph hits the same limit.** It was run
  with hifiasm's `rd:i` depth, and again with depth from SC566 reads mapped
  to the segments. It returns linear unitig-level paths of 866 + 177 kb
  (1.04 Mb), or 626 + 218 + 177 kb. These pieces contain every base of the
  601 kb circle below, so nothing is missing from the circle. Oatk's author
  advises against hifiasm graphs for organelles (oatk issues #3, #17).

**2b. Repeat-collapsed de Bruijn graph of the organelle sequence**
(`dev/organelle_graph/dbg_circle.py`). This is the recommended design
(below).

### 3. Run an organelle assembler when `--reads` are given

Not recommended as the core. It adds heavy dependencies and a matrix of read
types:

| Assembler | Read type |
|---|---|
| Oatk | HiFi |
| GetOrganelle | short reads |
| PMAT2 | long reads, with slow error correction |

The assembler's graph would still need the same path choice. Its GFA can be
passed as `--assembly-gfa` like any other assembly graph. PMAT2 and Oatk
(from reads) were run on SC566 for comparison; see "Comparison with
organelle assemblers".

## Polished input

Post-assembly polishers can rewrite repeat copies in organelle contigs. They
can do the same in other high-copy sequence such as rDNA.

On SC566 (dorado polish of the curated assembly, ONT SUP reads), the polish
VCF has 6,846 edits on `scaffold_13`. That is 79 per 10 kb, against 0.37 per
10 kb genome-wide.

Comparing 5 kb windows of the polished scaffold with the unpolished
`ptg000019l`:

* 14 windows (~70 kb, at 145-155, 195-205, 215-225 and 525-545 kb) are only
  79-93% identical to any part of the unpolished contig, to the hifiasm
  unitigs, and to BTx623.
* Every window of the unpolished contig matches the unitigs at ≥ 99.9%.

So the "divergent copies" of an earlier version of this document were made by
polishing. They were not patched in by hifiasm.

Reads confirm this:

* The altered stretches had 0-6x read depth, against ~300x for the unaltered
  copy.
* One altered repeat copy (node u15, ~75 edits over 12 kb) seemed to have
  more depth than the original (159x against 69x). That was an artifact of
  its 2.6 kb longer flank.
* Over the shared 11.8 kb, 148 of the 150 reads that span it match the
  original copy better (median 52 fewer differences).

The likely mechanism: dorado polish drops reads below MAPQ 1, and the copies
of a repeat in a ~300x organelle contig get MAPQ 0. This was diagnosed in the
al-tolerance polish-fix work, not here.

The same check on the other polished assemblies:

| Assembly | chrM | chrC-assigned scaffolds |
|---|---|---|
| L53 | ~15 kb altered (`scaffold_17` 425-440 kb) | 15-35 kb altered on 3 scaffolds |
| Cateto | unaltered | 30 kb altered on 1 scaffold |

Consequences for dnadis:

1. **Prefer unpolished organelle sequence.** The assembler's GFA has it, and
   so does the assembly before polishing. For SC566 the hifiasm unitigs alone
   give exactly the same 6-node graph as unpolished contig + unitigs. Hence
   the optional `--assembly-gfa` (below): when given, its organelle subgraph
   is the primary input.
2. **Use reads to flag polishing damage when only a polished contig is
   available.** Read support already removes most of it. From polished
   `scaffold_13` + unitigs, the read-supported circle differed from the
   correct one by only 85 bp: the u15 copy. Three signals should mark the
   chrM call as `suspect_polish` and log a warning naming the nodes:
   * nodes removed or left out for low depth;
   * read-spanned junctions absent from the graph;
   * two branches of one repeat (≤ 2% divergent) where reads aligned only to
     the sequence the branches share prefer one branch.

   The warning says: "chrM contig differs from the reads at N nodes (X kb);
   it may have been altered by polishing; pass the assembler GFA
   (`--assembly-gfa`) or the unpolished contig." The third signal compares
   reads over the shared sequence only, which is what would have caught u15.
3. **Document** in the README (organelles section) that organelle and rDNA
   contigs should be left out of post-assembly polishing. Users should run
   dnadis on the assembler's output or pass its GFA.

## Recommended algorithm

Input: the sequence that already holds the organelle, in order of
preference:

1. the organelle subgraph of `--assembly-gfa` (step 2a's seeding), when
   given;
2. the chrM contig(s) dnadis selected (complete, or the partial set);
3. the reads, when `--reads` is given.

With a GFA, the contigs are still aligned to the circle as a check (step 6),
and they are added to the graph only when they contain sequence the GFA
lacks.

1. **Collapse repeats.** Build a compacted de Bruijn graph of the input
   sequences, with k = 1001 (odd). Every repeat of ≥ k bp becomes one node,
   whatever the input was: a walk passing the repeat twice, unitigs each
   holding a copy, or overlapping unitigs. A linear contig that ends inside a
   repeat is joined to the other copy's continuation by the shared k-mers. So
   dead ends inside repeats disappear without a link repair.
2. **Make near-identical repeat copies identical** (divergence ≤ `max_div`,
   1%), then rebuild until stable:
   * In a simple bubble (two one-unitig branches between the same nodes,
     with lengths and alignment within `max_div`), keep the branch with more
     input copies.
   * Trim dead-end tips at an input end whose sequence matches the other
     branch out of the same node.

   Clean unpolished input needs no merging: 0 edits on SC566. Polished
   contigs need many (bubbles: 18 on polished `scaffold_13`). Every merge
   is logged and counts toward the `suspect_polish` check.
3. **Read support (with `--reads`).** Map the reads already aligned to the
   chrM contig(s) to the node sequences (dnadis keeps the read BAM for
   depth). Each collapsed repeat is one target, so a node's depth is
   proportional to its copy number. Then:
   * single-copy depth = the median depth of nodes ≥ 10 kb whose depth is
     within 0.5-1.5x of the median;
   * nodes ≥ 5 kb below 0.15x of the median are **removed** (unsupported);
   * nodes below 0.5x of the median are **optional**: the walk may use them.
     Short nodes are under-counted because reads spanning them align
     primarily to their neighbors, and low-depth long nodes are minor
     arrangements;
   * copy-number caps: max(1, round(depth / single-copy depth));
   * the `suspect_polish` signals above.

   Without reads every node is required and uncapped. All sequence is kept,
   so unsupported branches lengthen the circle, and the report says so.
4. **Shortest covering circulation.** One integer variable per bidirected
   edge (a link and its reverse complement). Constraints:
   * each node's two ends are used equally often, so one closed walk can
     pass them all;
   * each required node is visited at least once;
   * visits over a cap cost a large penalty. The caps are soft, so a circle
     always exists when the graph allows one, and the excess is reported;
   * the used edges connect all required nodes (cuts added lazily on the
     node graph).

   Objective: total walk length, Σ visits × node length − Σ edge uses ×
   overlap. Solved with HiGHS (`scipy.optimize.milp`) in well under a second
   for tens of nodes.
5. **Spell one circuit.** Run Hierholzer's algorithm on the chosen
   multigraph. At each repeat exit, take first the branch that continues
   along the reference by the smallest forward step. Count the circuits with
   the same multiplicities (BEST theorem): this is the number of alternative
   configurations. The circle is then oriented and rotated like any
   organelle circle (`OrganelleLayout`, basis `reference`).
6. **Checks.** Every input base and every GFA segment is in the circle
   (checked by alignment). Report reference coverage, collinear blocks,
   visits over the depth caps, removed and left-out nodes, and the
   `suspect_polish` nodes.

Visits over the caps mean the graph forces a repeat traversal the reads do
not support. Either a junction is missing from the input, or the genome is a
population of arrangements that no single circle holds. Read paths across
nodes (consecutive split alignments) tell which: a missing junction shows up
as reads joining two node ends that the graph does not link.

## Prototype results on SC566

Settings: k = 1001, max_div 1%.

Reads: all SC566 ONT reads ≥ 5 kb (21 GB FASTQ), mapped with minimap2
`map-ont` against the node sequences, with BTx623 chrC as a decoy.
Alignments ≥ 1 kb at ≥ 95% identity are counted.

Reference containment: BTx623 cut into 2 kb windows, each aligned to the
candidate (asm20), counting windows ≥ 90% aligned at the given identity.
(The previous version reported 0.9307 "reference coverage" from primary
alignments only. That undercounted: the windowed figure is 0.983 for every
candidate. The ~8 kb not contained appears to be absent from SC566.)

| Input | Nodes | Shortest circle | BTx623 windows at ≥ 99.5% | Notes |
|---|---|---|---|---|
| p_utg, segment walk (2a) | 8 segments | 998,667 bp | | repeats inside unitigs counted once per unitig |
| polished scaffold_13 | 77 → 21 (18 bubbles, 1 end tip) | 860,135 bp | | polishing-altered copies force a second pass |
| polished scaffold_13 + unitigs | 134 → 27 | 1,118,690 bp | | every altered branch forks the repeats |
| polished scaffold_13 + unitigs, read support | 27; 4 removed, 5 left out | 601,017 bp, 2 configurations | 0.966 | 85 bp differ from the clean circle (u15) |
| **p_utg unitigs, or unpolished `ptg000019l` + unitigs, read support** | **6, 0 merges** | **601,016 bp, 2 configurations** | **0.983** | identical graphs; 0 removed, 0 left out |

**Final circle (601,016 bp), from unpolished input:**

* Holds all 8 p_utg mito unitigs (100%) and 99.99% of `ptg000019l`.
* Contains 98.3% of BTx623 in 2 kb windows at ≥ 99.5% identity, the same as
  the unitigs themselves.
* Collinear with BTx623 except for one extra pass through reference
  ~32-138 kb (`sc566_circle_vs_btx623.png`, drawn from the 601,017 bp
  version).
* Walk: u2 u3 u4 u5 u3 u1⁻ u6 u5 u3 u1⁻. Repeats are passed as u1
  (103.2 kb) ×2, u3 (29.7 kb) ×3 and u5 (24.4 kb) ×2. Distinct sequence:
  424 kb.
* Every graph link is spanned by 150-281 reads, and no read-spanned junction
  (≥ 2 reads) is missing from the graph.

Node read depth (single-copy depth 302x):

| Node | Length | Depth | Cap | Visits |
|---|---|---|---|---|
| u1 | 103,220 | 319x | 1 | 2 |
| u2 | 9,107 | 187x | 1 | 1 |
| u3 | 29,662 | 501x | 2 | 3 |
| u4 | 207,647 | 285x | 1 | 1 |
| u5 | 24,353 | 355x | 1 | 2 |
| u6 | 50,130 | 236x | 1 | 1 |

**Why not ~470 kb.** The circle passes u1, u3 and u5 once more than their
depth allows. The cause is u1: 103 kb at single-copy depth, whose last
12.4 kb is the BTx623 12.4 kb repeat (ref 12.9-25.3 kb = 126.2-138.7 kb). In
SC566 reads:

* Depth over that 12.4 kb is single-copy (336-388x, against ~330x over the
  rest of u1).
* Reads leave it to u2 (150 reads) or to u6 (184 reads). Together that is
  about the single-copy depth.
* u2 and u6 are entered only from u1.

So SC566's mitochondrial DNA is a population of two arrangements, about
45:55 at this repeat, and no single circle holds u2, u6 and only one copy of
u1. 601 kb is the shortest single circle through these reads. dnadis should
write it and report the over-cap visits, not force a shorter sequence.

(Node names in the polished-input runs differ: there, u6 was u25 and u5 was
u17. Node numbering is now deterministic. Earlier prototype runs hashed
k-mers with Python's per-process salted `hash`, so names could change between
pass 1 and pass 2. The SC566 rerun with the fixed hash gives the same circle
and the same node set under new names.)

## Maize L53 and Cateto, from the assembly GFA alone

Inputs:

* the hifiasm `p_utg` GFA only (`--gfa`, seeded against B73 chrM, AGPv3);
* the pre-polish curated chrM contigs, used only as a containment check
  (`--check-fasta`);
* reads: L53 ULK reads, and all Cateto reads.

Containment is measured in 5 kb windows of each contig and 2 kb windows of
B73 chrM (569,630 bp), as for SC566. Aligning whole contigs at once
under-reports rearranged contigs. For example, it gave 84% for L53
`scaffold_35`, whose missing 34 kb is in the circle at MAPQ 60.

| | SC566 (GFA unitigs) | L53 | Cateto |
|---|---|---|---|
| mito unitigs (seed components) | 8 (1) | 26 (1) | 9 (1) |
| graph nodes, homogenizing edits | 6, 0 | 27, 0 | 18, 0 |
| distinct sequence | 424 kb | 556 kb | 533 kb |
| single-copy depth | 302x | 235x | 122x |
| removed / left out | 0 / 0 | 0 / 3 (1.6-1.8 kb, 0-1x) | 0 / 1 (1.3 kb) |
| **circle** | **601,016 bp** | **678,920 bp** | **566,042 bp** |
| configurations | 2 | 8 | 4 |
| visits over the depth cap | 3 nodes +1 | 7 nodes +1 | 2 nodes +1 |
| read junctions not in the graph (≥ 2 reads) | none | 6 (64, 13, 9, 5, 3, 2 reads) | 3 (15, 14, 8 reads) |
| input contigs in circle (5 kb windows ≥ 99.5%) | ptg000019l 1.000 | scaffold_17 1.000, _35 0.977, _38 1.000, _69 1.000 | scaffold_14 0.994 |
| reference windows in circle at ≥ 90% / ≥ 99.5% | 0.983 / 0.983 | 0.996 / 0.996 | 0.905 / 0.884 |

Observations:

* **One seed component covers each mitogenome.** With no polishing damage
  in the input, nothing needs homogenizing and almost nothing is removed.
  L53's four chrM pieces (`organelle_partial`, 988 kb in total) come out as
  one 679 kb circle. Cateto's 776 kb walk becomes a 566 kb circle.
* **L53 matches B73 closely** (99.6% of B73 windows at ≥ 99.5%). **Cateto
  does not:** 90.5% of B73 is present, and only 63% at ≥ 99.99%.
  * The ~59 kb of B73 chrM that Cateto's mito unitigs lack aligns only to
    nuclear unitigs, so it is probably absent from Cateto's mitogenome.
  * Cateto therefore carries a different cytoplasm from B73. The circle
    follows the reads, not the reference, as intended.
* **Over-cap visits and read junctions missing from the graph.** Both maize
  lines have read-supported junctions that the hifiasm graph lacks: L53
  u14- -> u16+ with 64 reads against 235x single-copy depth, and Cateto
  u2+ -> u4+ and u13+ -> u15- with 14-15 reads against 122x. These
  are minor arrangements at about 10-30% frequency, probably recombination
  across repeats shorter than k, which the graph cannot represent. They are
  also the likely reason the circle needs over-cap visits. Since dnadis
  cannot spell a junction the inputs do not contain, it reports them (see
  Limitations).
* L53's 8 configurations and Cateto's 4 are equally short circles. They
  differ only in the order of repeat exits.

## Comparison with organelle assemblers

| Tool | Input | Result |
|---|---|---|
| Oatk 1.0 `pathfinder` (OatkDB v20230921 magnoliopsida) | hifiasm p_utg organelle components | linear only: 866 + 177 kb (read depth) or 626 + 218 + 177 kb (hifiasm `rd:i`). Contains the whole 601 kb circle |
| Oatk 1.0, from reads (`syncasm`, k 1001 and 501) | SC566 reads | k 501: crashed (bus error) after k-mer counting. k 1001: *running* |
| PMAT2 2.2.0 `autoMito` (no correction, and in HiFi mode) | SC566 reads | *running*. Both runs logged an internal error (exit 134) from the bundled assembler and continued |

## CLI and output changes

New behavior applies to chrM, and to any organelle not in `cut_units`. It
runs when a complete or partial-set call exists and its length ratio exceeds
a threshold, or always when the option is on:

* `--chrM-master-circle {auto,off}`: default `auto` once validated; `off`
  keeps today's behavior. `auto` builds the circle when the selected chrM
  contig is longer than `--chrM-circle-min-ratio` (1.2) x the reference, or
  when the call is a partial set.
* `--assembly-gfa PATH` (optional; in FOFN mode, an optional `gfa` column):
  the assembly graph the input FASTA came from. For hifiasm this is `p_utg` or
  `r_utg`; any GFA 1 with `<n>M` overlaps and S-line sequence works.
  * The name is deliberately not organelle-specific. The master circle is the
    first user: it takes the graph's organelle subgraph (seeded by
    `--chrM-ref` alignment) as its preferred, unpolished input.
  * Later features can use the same graph, for example:
    * checking misjoins against unitig boundaries;
    * filling gaps between contigs that the graph links;
    * the chrC unit;
    * rDNA array structure.
  * A GFA without sequence (`noseq`) is rejected with a message.
* `--organelle-graph-k` (1001) and `--organelle-repeat-max-div` (0.01).
* Reads come from `--reads`: reads on the chrM contigs, taken from the
  existing depth BAM, are remapped to the node sequences. No new read option.

Outputs:

* `*.organelles.fasta.gz`: `chrM` is the circle, oriented and rotated as
  today. `organelle_origin` and `organelle_layout` describe it.
* `*.debris.fasta.gz`: the input contig whole, as `chrM_walk` (like
  `chrC_concatemer`/`chrC_untrimmed`). Any other input contig the circle
  replaced is written as `chrM_walk_2`, and so on.
* TSV: the contig's row stays `organelle_complete`, and `organelle_unit`
  stays empty because the circle is not a contig interval.
  `organelle_ref_cov` and the related columns describe the circle. New column
  `organelle_graph`, empty when no circle was built, for example:
  `circle;len=601016;source=gfa;nodes=6;removed=0;left_out=0;repeats=u1x2,u3x3,u5x2;over_cap=u1+1,u3+1,u5+1;configurations=2;suspect_polish=0`
* `<asm>.chrM_graph.gfa`: the repeat graph, with the circle as a P line.
  Loads in Bandage. S lines carry `LN`, `dp` (depth), `cn` (cap) and `vs`
  (visits); L lines carry `rc` (spanning-read counts).
* `<asm>.chrM_graph.tsv`: one row per node, with these columns:
  * length;
  * input copies;
  * read depth;
  * cap;
  * visits;
  * status: `required`, `optional_used`, `optional_left_out`,
    `removed_unsupported` or `suspect_polish`;
  * reference interval and strand.
* Summary: `chrM_found=yes`, with `chrM_n_contigs` = number of input contigs
  used.

Code:

* A new `dnadis/detection/organelle_graph.py` holds the dBG, homogenization,
  circulation, circuit and checks. It is called from `call_organelles()`
  after selection.
* GFA parsing (S/L lines, segment-to-reference seeding) goes in a small
  `dnadis/io/gfa.py`, so that later features can reuse it.
* The circle sequence travels in `OrganelleCalls` (e.g.
  `constructed[organelle]`), and `ContigClassification` gets
  `organelle_constructed: bool`. `write_classified_fastas()` then writes the
  circle instead of `organelle_sequence()` and puts the contig in debris.

Dependency: `scipy` (HiGHS) for the integer program, imported lazily.
Without it, the feature logs a warning and stays off. Alignment uses the
existing minimap2/mm2plus wrapper.

Cost on SC566: under 1 min for the graph and circulation. Read remapping is
bounded by the reads on the chrM contigs.

## Limitations and open questions

* **One circle is a representation, not the molecule.** When reads show
  arrangements at comparable frequency (SC566: 45:55), the shortest circle
  passes some single-copy sequence twice. An option for later is to also
  write the minimum set of circles consistent with the depth caps (the
  circulation without the connectivity cuts), as `chrM_sub1`, ... in a
  separate FASTA.
* **Thresholds from few genomes.** The depth rules (0.15x removal, 0.5x
  optional, ≥ 5 kb) and max_div 1% were tuned on SC566. On L53 and Cateto
  from the GFA they barely apply: no removals, and only 1.3-1.8 kb nodes are
  left out. Still to test before turning `auto` on:
  * L53 from its polished contig, to exercise `suspect_polish` (~15 kb
    altered);
  * a plastome (it should reduce to today's unit);
  * a simulated recombining mitogenome;
  * an assembly without a GFA (e.g. Flye).
* **Minor arrangements across short repeats.** Read junctions the graph
  lacks (L53, Cateto: 8-64 reads, 10-30% of single-copy depth) cannot be
  added, because the graph has no sequence for them. They should be listed
  in `<asm>.chrM_graph.tsv` with their read counts.
* **Polished contigs without reads or GFA.** Nothing can be checked. The
  circle is built from the contig as is and reported as `unverified`.
* **Homogenizing drops copy variants.** A real SNP between two copies of a
  repeat is collapsed into one, and the edit count is logged. The threshold
  must stay well below the divergence of genuinely different sequences.
* **Repeats shorter than k** are not collapsed. Plant mitogenomes have many
  short repeats, but they do not affect the walk length.
* **Missing junctions.** When a repeat's second entry is in neither the
  contig nor the GFA, dnadis cannot invent it. Read paths can show the
  junction, but the graph has no sequence for it. dnadis reports the
  over-cap nodes and the junctions the reads support.
* **Equal alternatives.** Configurations are counted, and one is written:
  the most reference-collinear, from the greedy circuit. Writing all of them
  is cheap for small counts (SC566: 2).
* **chrC.** The same machinery would replace `find_concatemer_unit()`, and
  the two plastome isomers would come out as the 2 configurations. Not
  proposed until the chrM path is validated.

## Files

* `dev/organelle_graph/master_circle.py`: segment-level prototype. GFA
  subgraph seeding, tip detection and suffix-prefix repair, Held-Karp walk.
* `dev/organelle_graph/dbg_circle.py`: de Bruijn prototype. Homogenization,
  circulation with optional nodes and soft caps, guided Hierholzer, BEST
  count. Needs scipy (`~/miniconda3/envs/alignment` has it).
* `dev/organelle_graph/supported_circle.py`: two-pass driver for the
  read-supported circle. Pass 1 writes the node FASTA; map the reads to it;
  pass 2 reruns with the PAF.
  * `--fasta` inputs, plus `--gfa`, `--gfa-paf` and `--target` for a GFA
    subgraph. Either kind of input alone is enough.
  * `--check-fasta` sequences are only checked for containment, not added to
    the graph.
  * Node names are deterministic (blake2b k-mer hash), so pass 1 and pass 2
    agree.
  * Writes `*.circle.fa`, `*.nodes.tsv` (depth, cap, visits, status) and
    `*.junctions.tsv` (read-spanned junctions, whether in the graph, circle
    uses).
* `dev/organelle_graph/sc566_circle_vs_btx623.png`: scaffold_13 and the
  circle against BTx623 chrM.
* SC566 working files (not in the repo), under
  `al-tolerance/results/sc566_chrM/`:
  * `master_circle/`: polished-input runs.
  * `unpolished_circle/`: `sc566_unpol.{circle.fa,nodes.tsv,junctions.tsv}`
    (601,016 bp) and `reads_vs_nodes.paf`.
  * `unitigs_only/`: the same graph from the unitigs alone.
  * `allele_u15_u24/`: the per-read allele test.
  * `oatk/`, `pmat2/`: tool comparisons.
* Maize working files: `al-tolerance/results/maize_chrM/{l53,cateto}/`
  hold `nodes.fa`, `reads_vs_nodes.v2.paf` and
  `<line>.{circle.fa,nodes.tsv,junctions.tsv}`.
