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

### Test case: a sorghum assembly (hifiasm ONT + UL, polished with dorado)

* chrM is one scaffold (`scaffold_M`) = one hifiasm contig (`ptg_M`). It is 866,743 bp, linear, and
  `organelle_complete` with len_ratio 1.85 against the sorghum reference
  (468,628 bp).
* The hifiasm `p_utg` mito subgraph has 8 unitigs (95, 105, 127, 180, 236,
  256, 271, 300): 1,174,803 bp of segment sequence, joined by 35-78 kb
  overlaps. `utg000236l` is a dead-end tip.
* **dorado polish rewrote ~70 kb of `scaffold_M`.** The unpolished
  `ptg_M` matches the unitigs and the sorghum reference throughout; the polished
  scaffold does not. See "Polished input" below. Unless stated otherwise,
  results here use the unpolished sequence.

## Prior art

| Tool | Reads | How it chooses a path | Relevance |
|---|---|---|---|
| GetOrganelle (Jin et al. 2020, Genome Biol) | Illumina WGS | Labels graph contigs with a seed database. Estimates each contig's multiplicity from coverage under graph constraints. Enumerates every circular configuration consistent with it. `get_organelle_from_assembly.py` takes an external (SPAdes-style) graph | The multiplicity and "all configurations" approach is what the circulation step below does. Not usable as a tool here: no WGS short reads, and its graph model assumes fixed k overlaps |
| Oatk (Zhou et al. 2025, Genome Biol) | HiFi (`syncasm`). `pathfinder` also accepts external GFAs | Annotates nodes as mito, plastid or nuclear with HMM gene profiles (OatkDB). Estimates copy numbers from coverage. Searches for the best-supported path | Closest to this design. Covers mito and plastid, not plastid only. Run on the sorghum assembly below |
| PMAT2 (2025, iMeta) | ONT/HiFi/CLR | Extends from high-confidence seed contigs; BFS path resolution | Assembler built for ONT. Run on the sorghum assembly below |
| MitoHiFi | HiFi | Picks the hifiasm contig closest to a reference and circularizes it by self-overlap | Same as option 1 below. Designed for animal mitogenomes |

(Scoring details for Oatk and PMAT2 come from their abstracts and READMEs.
Read the methods or code before citing them.)

## Options evaluated

### 1. Choose among input contigs

No general rule helps, because every assembly of this sorghum genome walks the graph
differently:

| Assembly | chrM contigs |
|---|---|
| hifiasm without UL | 567 kb linear + 259 kb circular |
| hifiasm UL, hap1 | 954 kb |
| collaborators' hifiasm | 487 + 132 kb |
| Flye | 8 pieces |
| this assembly | 866 kb |

None of them is one copy. The read data below show that none can be, because
The sorghum assembly's mitochondrial DNA is a mix of two arrangements.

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
  with hifiasm's `rd:i` depth, and again with depth from the sorghum reads mapped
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
(from reads) were run on the sorghum assembly for comparison; see "Comparison with
organelle assemblers".

## Polished input

Post-assembly polishers can rewrite repeat copies in organelle contigs. They
can do the same in other high-copy sequence such as rDNA.

On the sorghum assembly (dorado polish of the curated assembly, ONT SUP reads), the polish
VCF has 6,846 edits on `scaffold_M`. That is 79 per 10 kb, against 0.37 per
10 kb genome-wide.

Comparing 5 kb windows of the polished scaffold with the unpolished
`ptg_M`:

* 14 windows (~70 kb, at 145-155, 195-205, 215-225 and 525-545 kb) are only
  79-93% identical to any part of the unpolished contig, to the hifiasm
  unitigs, and to the sorghum reference.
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
of a repeat in a ~300x organelle contig get MAPQ 0. This was diagnosed in
separate polishing work, not here.

The same check on the other polished assemblies:

| Assembly | chrM | chrC-assigned scaffolds |
|---|---|---|
| maize A | ~15 kb altered (`scaffold_A1` 425-440 kb) | 15-35 kb altered on 3 scaffolds |
| maize B | unaltered | 30 kb altered on 1 scaffold |

Consequences for dnadis:

1. **Prefer unpolished organelle sequence.** The assembler's GFA has it, and
   so does the assembly before polishing. For the sorghum assembly the hifiasm unitigs alone
   give exactly the same 6-node graph as unpolished contig + unitigs. Hence
   the optional `--assembly-gfa` (below): when given, its organelle subgraph
   is the primary input.
2. **Use reads to flag polishing damage when only a polished contig is
   available.** Read support already removes most of it. From polished
   `scaffold_M` + unitigs, the read-supported circle differed from the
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

   Clean unpolished input needs no merging: 0 edits on the sorghum assembly. Polished
   contigs need many (bubbles: 18 on polished `scaffold_M`). Every merge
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

## Prototype results on the sorghum assembly

Settings: k = 1001, max_div 1%.

Reads: all the sorghum ONT reads ≥ 5 kb (21 GB FASTQ), mapped with minimap2
`map-ont` against the node sequences, with the sorghum reference chrC as a decoy.
Alignments ≥ 1 kb at ≥ 95% identity are counted.

Reference containment: the sorghum reference cut into 2 kb windows, each aligned to the
candidate (asm20), counting windows ≥ 90% aligned at the given identity.
(The previous version reported 0.9307 "reference coverage" from primary
alignments only. That undercounted: the windowed figure is 0.983 for every
candidate. The ~8 kb not contained appears to be absent from the sorghum assembly.)

| Input | Nodes | Shortest circle | Reference windows at ≥ 99.5% | Notes |
|---|---|---|---|---|
| p_utg, segment walk (2a) | 8 segments | 998,667 bp | | repeats inside unitigs counted once per unitig |
| polished scaffold_M | 77 → 21 (18 bubbles, 1 end tip) | 860,135 bp | | polishing-altered copies force a second pass |
| polished scaffold_M + unitigs | 134 → 27 | 1,118,690 bp | | every altered branch forks the repeats |
| polished scaffold_M + unitigs, read support | 27; 4 removed, 5 left out | 601,017 bp, 2 configurations | 0.966 | 85 bp differ from the clean circle (u15) |
| **p_utg unitigs, or unpolished `ptg_M` + unitigs, read support** | **6, 0 merges** | **601,016 bp, 2 configurations** | **0.983** | identical graphs; 0 removed, 0 left out |

**Final circle (601,016 bp), from unpolished input:**

* Holds all 8 p_utg mito unitigs (100%) and 99.99% of `ptg_M`.
* Contains 98.3% of the sorghum reference in 2 kb windows at ≥ 99.5% identity, the same as
  the unitigs themselves.
* Collinear with the sorghum reference except for one extra pass through reference
  ~32-138 kb (`chrM_circle_vs_reference.png`, drawn from the 601,017 bp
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
12.4 kb is the sorghum reference's 12.4 kb repeat (ref 12.9-25.3 kb = 126.2-138.7 kb). In
the sorghum reads:

* Depth over that 12.4 kb is single-copy (336-388x, against ~330x over the
  rest of u1).
* Reads leave it to u2 (150 reads) or to u6 (184 reads). Together that is
  about the single-copy depth.
* u2 and u6 are entered only from u1.

So the sorghum assembly's mitochondrial DNA is a population of two arrangements, about
45:55 at this repeat, and no single circle holds u2, u6 and only one copy of
u1. 601 kb is the shortest single circle through these reads. dnadis should
write it and report the over-cap visits, not force a shorter sequence.

(Node names in the polished-input runs differ: there, u6 was u25 and u5 was
u17. Node numbering is now deterministic. Earlier prototype runs hashed
k-mers with Python's per-process salted `hash`, so names could change between
pass 1 and pass 2. The sorghum rerun with the fixed hash gives the same circle
and the same node set under new names. Since cf72016, `build_dbg()` follows
links in sorted order, which renumbers these nodes again: the tables' u1,
u2, u3 and u4 are now u4, u3, u2 and u1. A read PAF made against older node
names fails the pass-2 length check. With the PAF's names remapped by node
sequence, the circle is the same 601,016 bp, base for base.)

## Maize assemblies A and B, from the assembly GFA alone

Inputs:

* the hifiasm `p_utg` GFA only (`--gfa`, seeded against the maize reference chrM);
* the pre-polish curated chrM contigs, used only as a containment check
  (`--check-fasta`);
* reads: maize A ULK reads, and all maize B reads.

Containment is measured in 5 kb windows of each contig and 2 kb windows of
the maize reference chrM (569,630 bp), as for the sorghum assembly. Aligning whole contigs at once
under-reports rearranged contigs. For example, it gave 84% for maize A
`scaffold_A2`, whose missing 34 kb is in the circle at MAPQ 60.

| | sorghum (GFA unitigs) | maize A | maize B |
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
| input contigs in circle (5 kb windows ≥ 99.5%) | ptg_M 1.000 | scaffold_A1 1.000, _A2 0.977, _A3 1.000, _A4 1.000 | scaffold_B1 0.994 |
| reference windows in circle at ≥ 90% / ≥ 99.5% | 0.983 / 0.983 | 0.996 / 0.996 | 0.905 / 0.884 |

Observations:

* **One seed component covers each mitogenome.** With no polishing damage
  in the input, nothing needs homogenizing and almost nothing is removed.
  Maize A's four chrM pieces (`organelle_partial`, 988 kb in total) come out as
  one 679 kb circle. Maize B's 776 kb walk becomes a 566 kb circle.
* **Maize A matches the maize reference closely** (99.6% of the maize reference windows at ≥ 99.5%). **Maize B
  does not:** 90.5% of the maize reference is present, and only 63% at ≥ 99.99%.
  * The ~59 kb of the maize reference chrM that maize B's mito unitigs lack aligns only to
    nuclear unitigs, so it is probably absent from maize B's mitogenome.
  * Maize B therefore carries a different cytoplasm from the maize reference. The circle
    follows the reads, not the reference, as intended.
* **Over-cap visits and read junctions missing from the graph.** Both maize
  lines have read-supported junctions that the hifiasm graph lacks: maize A
  u14- -> u16+ with 64 reads against 235x single-copy depth, and maize B
  u2+ -> u4+ and u13+ -> u15- with 14-15 reads against 122x. These
  are minor arrangements at about 10-30% frequency, probably recombination
  across repeats shorter than k, which the graph cannot represent. They are
  also the likely reason the circle needs over-cap visits. Since dnadis
  cannot spell a junction the inputs do not contain, it reports them (see
  Limitations).
* Maize A's 8 configurations and maize B's 4 are equally short circles. They
  differ only in the order of repeat exits.

## Human and Arabidopsis benchmarks (FASTA input only)

The dnadis human and Arabidopsis benchmarks hold finished assemblies only,
with no assembly graph and no reads. So these runs test `dbg_circle.py` on
`--fasta` input (marked `--circular`) and cannot test read support. Inputs
are the chrM of each assembly, with `--ref` set to CHM13v2.0 chrM (human) or
Col-CC v2 chrM (Arabidopsis), k = 1001 and max_div 1%. Working files are in
`dnadis_{human,arabidopsis}_benchmark/chrm_master_circle/` in the project
directory.

One input each:

| Input | Length | Graph | Circle | Against the input |
|---|---|---|---|---|
| CHM13v2.0 (= v1.0) | 16,569 | 1 unitig | 16,569 | exact rotation |
| HG002 v1.1 (= hybrid `hsa_chrM`) | 16,570 | 1 unitig | 16,570 | exact rotation |
| GRCh38 (rCRS) | 16,569 | 1 unitig | 16,569 | exact rotation |
| Col-CC v2 | 367,808 | 6 unitigs; repeats 4.2 kb and 6.6 kb x2 | 367,808, 1 configuration | exact rotation |
| TAIR10 | 367,808 | the same | 367,808, 1 configuration | exact rotation |
| Col-CEN v1.2 | 366,924 | 6 unitigs; repeats 4.2 kb and 6.6 kb x2 | 366,924, 1 configuration | the same sequence recombined across the repeats (3 blocks, one inverted, 0 differences) |
| Ler v2.0 (`tig00012238`) | 362,691 | 15 unitigs, 3 bubbles merged, then 6 | 362,696 | 5 bp longer: three 1-3 bp indels between repeat copies made identical |

* The human negative control passes: one unitig, one circle, the input
  unchanged.
* Col-0's two large recombining repeats are found, each passed twice. The
  shortest circle is the input itself. Col-CEN's chrM differs from Col-CC by
  rearrangement (7 collinear blocks), and it is the length of the 1997 C24
  mitogenome. The walk keeps every base and puts it in the reference's
  arrangement where the repeats allow.
* Ler shows that homogenizing also edits a single finished input. Repeat
  copies that differ by up to max_div are made identical, so real
  differences between paralogous copies are lost along with polishing
  errors. Here these are three small indels, possibly homopolymer errors in
  one copy; this run cannot tell.

Several assemblies of the same genome, given together in one FASTA. This is
a stress test, not the intended use. It stands in for redundant copies from
one assembly that differ slightly, such as a polished contig plus unpolished
unitigs, with a known answer. The independent assemblies (CHM13, HG002 and
GRCh38; or TAIR10 and Col-CC) share a single de Bruijn graph. Their
differences become bubbles, and merging keeps one allele at each:

| Inputs (assemblies combined) | Circle | Cause |
|---|---|---|
| CHM13v2.0 + HG002 + GRCh38, before the fix | 49,707 bp (3 passes) | variant bubbles across the inputs' common origin not merged |
| the same, after the fix | **16,569 bp**, 1 unitig, 100% of each input | 7 bubbles merged |
| TAIR10 + Col-CC v2 (1 bp insertion and 1 bp deletion apart, at 209 and 280 bp), before the fix | 541,419 bp, 2 configurations | bubble with a multi-unitig branch, not merged |
| the same, after the fix | **367,808 bp**, exactly Col-CC | bubble u1+u8/u9 merged |

* **Fixed: bubbles across a circular input's origin.** `_replace()` searched
  each input as a linear string, so a bubble branch spanning a circular
  input's end was never replaced. Every human reference starts in the
  D-loop, the most variable part of the mitogenome. It now rotates the
  circular input to start at that copy first.
* **Fixed: bubbles next to a repeat.** TAIR10 and Col-CC differ 209 and
  280 bp from their start, within k of the 4.2 kb repeat. One branch then
  runs through a repeat unitig (u7 u8 u1 u2 against u7 u9 u2), and
  `homogenize()` merged only bubbles of two one-unitig branches. Without
  reads every unitig must be visited, so the minority allele cost extra
  passes. Read depth would have made that allele optional.
  `homogenize()` now takes branches that are paths. From each node with
  two or more successors, `_branch_paths()` follows paths of up to 4k
  spelled bp, shortest first, up to 64 path ends per successor.
  `_rejoin_pairs()` lists the pairs that end at the same node w with no
  unitig in common, shortest first. w
  may be the start node, on a one-unitig circle. Each pair is tried in turn
  until one is merged. A pair must pass three checks before the length and
  identity tests, which are run on the spelled sequences:
  * Each path must end in a unitig whose only successor is w. A spelled
    path ends with k-1 bp that all successors of its last unitig share, so
    otherwise the replacement would also rewrite places where that unitig
    leads elsewhere.
  * Both spelled sequences must occur in an input. A walk through a repeat
    unitig can join flanks of different copies and exist only in the graph.
  * Identity alignments stop after 8 per pair of branches.

  Inner unitigs may be shared with other paths, such as the repeat unitig
  here. A branch's input copies are those of its least-covered unitig. Simple
  bubbles are the one-unitig case, and the sorghum, maize A and maize B circles
  are unchanged, base for base.
* **Fixed: bubbles with an empty branch.** Consider two alleles of a tandem
  array that differ by whole units. If the shorter array is exactly k-1 bp,
  every k-mer of it is also in the longer array. The shorter allele then
  has no unitig of its own: u links straight to w, while the longer allele
  runs u, a, ..., w. In a synthetic test (k = 101, 37 bp unit), arrays up
  to k-2 bp gave an ordinary two-unitig bubble, and arrays of k bp or more
  gave a loop, a copy-number difference that a bubble merge cannot settle.
  Only k-1 bp gave the direct link, and `homogenize()` left it unmerged.
  `_merge_direct()` now handles it, if no ordinary pair from the same two
  successors merges first:
  * The empty branch spells only the k-1 bp that u and w share, and those
    recur along the array. So both alleles are compared and replaced with
    one more base on each side: u's base before the shared k-1 bp and w's
    base after them. The empty allele is then the (k+1)-mer of the direct
    link, which occurs nowhere else.
  * Input copies are counted directly, because the empty branch has no
    unitig depth.
  * The path may be at most max(50 bp, max_div x its length) longer than
    the k-1 bp.
  * w may be u itself, on a one-unitig circle.

  None of the benchmarks or inputs here has such a bubble. Their circles
  are unchanged, with and without reads.

## Input type: assembly GFA vs contig FASTA

The same three lines were run from each kind of input alone:

* **GFA:** the hifiasm `p_utg` mito subgraph.
* **contigs:** the pre-polish chrM contigs. Maize A has 4 pieces, maize B
  `scaffold_B1`, the sorghum assembly `ptg_M`.
* **release:** the polished chrM contigs after the polish guard, as dnadis
  writes them for the release. Maize A has 2 pieces.
* **polished (maize A only):** all 4 chrM contigs from the polished assembly,
  to separate the effect of polishing from that of the release's selection.

Each was run without reads (`dbg_circle.py`) and with read support
(`supported_circle.py`). Node sets identical by sequence to a published
run's reuse its read PAF; the rest were mapped anew. Containment is measured
as in the sections above: the pre-polish contigs in 5 kb windows at
≥ 99.5% identity, and the reference in 2 kb windows at ≥ 90% / ≥ 99.5%.

| Line | Input | Graph (nodes, edits) | Circle without reads | Circle with reads | Contigs in circle | Reference in circle |
|---|---|---|---|---|---|---|
| sorghum | GFA | 6, 0 | 601,016 | 601,016, 2 configs | 1.000 | 0.983 / 0.983 |
| sorghum | contigs | 6, 0 (same nodes) | 601,016 | 601,016 (exact rotation of GFA's) | 1.000 | 0.983 / 0.983 |
| sorghum | release | 108 → 6, 34 bubbles | 601,056 | 601,056 (20 subst., 47 indels vs GFA's) | 1.000 | 0.983 / 0.983 |
| maize A | GFA | 27, 0 | 1,052,975, 36 configs | 678,920, 8 configs; 3 left out | 0.995 | 0.996 / 0.996 |
| maize A | contigs | 27 → 24, 1 bubble | 949,296, 8 configs | 678,920, 16 configs; 2 left out (same bases as GFA's, another configuration) | 0.995 | 0.996 / 0.996 |
| maize A | polished (all 4 contigs) | 59 → 24, 11 bubbles, 1 tip | 949,299, 32 configs | 678,923, 16 configs; 2 left out (3 indels vs GFA's) | 0.995 | 0.996 / 0.996 |
| maize A | release (2 of the 4) | 30 → 13, 3 dead ends | none | none (infeasible) | | |
| maize B | GFA | 18, 0 | 764,019, 4 configs | 566,042, 4 configs; 1 left out | 0.994 | 0.905 / 0.884 |
| maize B | contigs | 18, 0 (same nodes) | 764,019, 14 configs | 566,042 (same bases as GFA's, another configuration) | 0.994 | 0.905 / 0.884 |
| maize B | release | 18, 0 | 764,020 | 566,043 | 0.994 | 0.905 / 0.884 |

* **Unpolished contigs are as good as the GFA.** The contigs walk every
  hifiasm repeat junction the GFA holds, so the graphs are the same:
  identical for the sorghum assembly and maize B. Maize A's contigs lack one GFA unitig, u24
  (1,779 bp, no reads). It links the start of u12 to the end of u20, so
  without it u11+u12 and u20+u25 are each one unitig (23,457 and 35,835 bp).
  The GFA run with reads leaves u24 out anyway. The read-supported
  circles have the same length and bases. Where they differ, they are a
  different one of the equally short configurations: node numbering
  follows the input, and the walk breaks ties by node. So the configuration
  written is not stable across input types.
* **Reads are what make the circle short.** Without reads every unitig is
  required and copy numbers are uncapped. The maize A circle is then 1.05 Mb
  (GFA) or 0.95 Mb (contigs) instead of 679 kb, and maize B's is 764 kb
  instead of 566 kb. The sorghum assembly is the exception: its 6-unitig graph has no
  minority unitigs, so 601 kb comes out with or without reads. The FASTA-only
  benchmarks above are the no-read case; the Col-0 and human graphs have no
  minority branches, so they need no reads.
* **Polished input.** The sorghum assembly's release chrM still carries polishing
  differences between repeat copies. These are 34 bubbles, all merged, after
  which the graph is the same 6 nodes. The circle is 40 bp longer and differs
  from the unpolished one at 67 places, since merging keeps whichever copy
  has more input copies, polished or not. Maize B's release differs from its
  contig by two 1 bp insertions, with no substitutions.
* **The release's partial set loses sequence the circle needs.** dnadis's
  set cover kept 2 of maize A's 4 chrM contigs (`scaffold_A1` and `scaffold_A3`,
  90% of the maize reference), and wrote `scaffold_A2` and `scaffold_A4` to debris as
  `organelle_fragment`. Without them the graph has 3 dead ends and no
  circle, even with reads. Polishing is not the cause: all 4 polished
  contigs give a circle, 3 bp longer than the unpolished one with or
  without reads (11 bubbles from polishing merged). The circle step must take every contig assigned
  to chrM, the fragments included, not the selected partial set.
* **Read support pass 2 and stale PAFs.** A read PAF reused across node
  sets must have its names remapped by sequence, and its strand and target
  coordinates flipped where a node is stored reverse-complemented. Without
  the flip, depth is unaffected but read-spanned junctions are wrong. The
  pass-2 length check catches only a permutation of nodes with different
  lengths.

## Comparison with organelle assemblers

| Tool | Input | Result |
|---|---|---|
| Oatk 1.0 `pathfinder` (OatkDB v20230921 magnoliopsida) | hifiasm p_utg organelle components | linear only: 866 + 177 kb (read depth) or 626 + 218 + 177 kb (hifiasm `rd:i`). Contains the whole 601 kb circle |
| Oatk 1.0, from reads (`syncasm`, k 1001 and 501) | sorghum reads | k 501: crashed (bus error) after k-mer counting. k 1001: *running* |
| PMAT2 2.2.0 `autoMito` (no correction, and in HiFi mode) | sorghum reads | *running*. Both runs logged an internal error (exit 134) from the bundled assembler and continued |

## CLI and output changes

**Status (implemented in `dnadis/detection/organelle_graph.py`).** Built:
`--chrM-master-circle {auto,off}` (default `off` until the open tests below
are done), `--chrM-circle-min-ratio`, `--organelle-graph-k`,
`--organelle-repeat-max-div`; the circle in `*.organelles.fasta.gz`, the
carrier contig as `chrM_walk`, the `organelle_graph` column, and
`<asm>.chrM_graph.nodes.tsv` / `.junctions.tsv`. The circle runs in
phase 12 (after the read-depth re-pick, while the depth BAM exists), not in
`call_organelles()`, because it needs the reads. Its inputs are every
contig assigned to chrM, not only the selected ones: maize A's release call
kept two of the four contigs, which cannot close. Reads are those with a
primary alignment on the inputs in the depth BAM; on maize A they give the same
circle as all reads mapped directly (678,923 bp, identical). Not built yet:
`--assembly-gfa` and `dnadis/io/gfa.py`, `<asm>.chrM_graph.gfa`,
`suspect_polish`, and the summary's `chrM_n_contigs`.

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

Cost on the sorghum assembly: under 1 min for the graph and circulation. Read remapping is
bounded by the reads on the chrM contigs.

## Limitations and open questions

* **One circle is a representation, not the molecule.** When reads show
  arrangements at comparable frequency (the sorghum assembly: 45:55), the shortest circle
  passes some single-copy sequence twice. An option for later is to also
  write the minimum set of circles consistent with the depth caps (the
  circulation without the connectivity cuts), as `chrM_sub1`, ... in a
  separate FASTA.
* **Thresholds from few genomes.** The depth rules (0.15x removal, 0.5x
  optional, ≥ 5 kb) and max_div 1% were tuned on the sorghum assembly. On maize A and maize B
  from the GFA they barely apply: no removals, and only 1.3-1.8 kb nodes are
  left out. Still to test before turning `auto` on:
  * `suspect_polish` on maize A's ~15 kb altered by polishing: the polished
    contigs give a circle (see "Input type"), but the altered region was
    not checked;
  * a plastome (it should reduce to today's unit);
  * a simulated recombining mitogenome;
  * an assembly without a GFA (e.g. Flye).
* **Minor arrangements across short repeats.** Read junctions the graph
  lacks (maize A, maize B: 8-64 reads, 10-30% of single-copy depth) cannot be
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
  is cheap for small counts (the sorghum assembly: 2).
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
* `dev/organelle_graph/chrM_circle_vs_reference.png`: the sorghum chrM
  scaffold and the circle against the sorghum reference chrM.
* The working files of the three assemblies are outside the repo.
