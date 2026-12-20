# Hi-C and AGP evidence (design note)

Status: phases 1–2 implemented (`dnadis/hic/`, `dnadis/misjoin/hic.py`); phase 3 implemented in
`dnadis/hic/joins.py` and `dnadis/hic/scaffold_joins.py` (see "As implemented" under phase 3);
misjoin candidates from contact drops (phase 2b) in `HicEvidence.scan_drops()` and
`dnadis/misjoin/drops.py`.

## Why

Hybrid and triploid assemblies are scaffolded per subgenome set with YaHS and curated in
PretextView. Their Hi-C is weak: a poor library, and pairs at MAPQ 0 wherever homeologous or
haplotype copies are near-identical (98.6% between the two haplotypes of one subgenome in a test
assembly). YaHS leaves chromosomes in pieces and
makes some joins that no Hi-C supports. dnadis already calls misjoins from sister assemblies and
long reads, and scaffolds by the reference. This adds Hi-C as a third, independent line of
evidence, read from standard files only: a pre-aligned Hi-C BAM and AGP files. There is no sidecar
format and no dependency on any workflow.

## Inputs

All options take `NAME=PATH` (repeatable, one per assembly) and are recorded in `dnadis_run.json`
(new entries in `run_record.PATH_DESTS`, made absolute per value).

| Option | Meaning |
|---|---|
| `--hic NAME=BAM` | Hi-C pairs aligned to the assembly's contigs: bwa-mem `-5SP`, samblaster-marked, query-name sorted (what YaHS reads). No index needed. |
| `--hic-agp NAME=AGP` | Maps the BAM's reference names (contigs) to the input FASTA's sequences (scaffolds). Without it, the BAM's references must be the input sequences, unless `--assembly-agp` (below) already does that. |
| `--assembly-agp NAME=AGP` | AGP of the input FASTA: explicit components and gaps (today gaps come only from N runs). |
| `--assembly-agp-baseline NAME=AGP` | An earlier AGP of the same sequence, for example YaHS's output when the input is a PretextView curation (`pretext-to-asm`). Adjacencies new in the input are curator joins; baseline adjacencies absent from the input are curator breaks. |

**Naming.** The task proposed `--agp` and `--agp-baseline`. `dnadis scaffold --agp NAME=PATH`
already exists with another meaning (the AGP of a `--fasta` FASTA to the input contigs, for the read
lift), and one config file serves every command, so the dest `agp` would mean two things. Hence
`--assembly-agp` and `--assembly-agp-baseline`. The same four options go on `misjoin identify`.

**Composing AGPs.** AGPs chain when one's components are another's objects. `pretext-to-asm`
writes an AGP whose components are pieces of the YaHS scaffolds, while the Hi-C BAM is aligned to
the contigs that YaHS scaffolded. dnadis resolves every AGP down to *leaf* components (names that
are not an object of another given AGP), so:

* **lift for Hi-C:** BAM contig → (baseline) YaHS scaffold → (assembly AGP) curated sequence. Since
  the composition is automatic, `--hic-agp` is needed only when no given AGP links the BAM's
  references to the input. YaHS with no curation: `--assembly-agp` is `*_scaffolds_final.agp`,
  whose components are the BAM's contigs.
* **adjacency comparison:** both the input and baseline AGPs are expressed as oriented leaf
  intervals, and an adjacency is the pair of oriented leaf ends on either side of a join.

Checks: the AGP's objects and lengths must match the input FASTA (else an error at startup), and
each BAM reference must be a leaf component of the composed AGP with a matching length.

### Curator edits

* **Curator join:** an input adjacency whose leaf-end pair is not a baseline adjacency (within
  `--agp-snap-bp` on each leaf coordinate).
* **Curator break:** a baseline adjacency missing from the input, or a cut inside a baseline
  component. PretextView cuts at map resolution, and `pretext-to-asm` moves a cut to a nearby
  gap where it can. A cut that stays inside a component is an interval of ± `--agp-snap-bp`
  (default 50 kb, about the pixel size of a 32k map for a 0.4–1.6 Gb assembly). It is snapped to
  a baseline component boundary or gap inside that interval if one exists; otherwise it is
  recorded as a cut inside a contig at the given position.

Curator edits are written to `<name>/<name>.agp_edits.tsv` (kind, sequence, position or
interval, leaf ends, snapped to) and carry top confidence everywhere below.

## Phase 1: contact index

`dnadis/hic/contacts.py` (new package `dnadis/hic/`: `agp.py`, `contacts.py`, `evidence.py`).

**Streaming.** One pass over the BAM with pysam (`threads=` for BGZF). Records with the same name
next to each other are one pair; from each, the primary R1 and R2 are taken (secondary and
supplementary skipped). A pair is dropped when either mate is unmapped or marked duplicate
(0x400). Each mate's position is its 5' end, lifted through the composed AGP to the input sequence
(an interval lookup per contig; a mate in sequence the AGP leaves out is dropped). Pairs are
classed `unique` (both mates MAPQ ≥ `--hic-min-mapq`, default 10) or `low` (the rest). The low
class is kept so that a region whose pairs cannot be placed, such as homeologous or haplotype
copies at ~99% identity, reads as **uninformative** rather than unsupported.

**Index.** Kept in numpy arrays, accumulated in chunks of pairs:

* `cis_fine[class]`: per input sequence, a `(n_bins, D+1)` int32 array of contacts between bins i
  and i+d, d ≤ D. Bins are `--hic-bin` (5 kb) and D = 1 Mb / bin. This gives crossing counts for
  any point and window up to 1 Mb by prefix sums along each diagonal.
* `coarse[class]`: every pair, cis and trans, at 100 kb bins over one global bin axis, sparse
  upper triangle (keys + counts, int64/int32). It holds trans contacts, long-range cis, and the
  per-bin marginals used for normalization.

Size: for a 400 Mb set, ~64 MB per fine class before compression and a few MB coarse; written as
compressed `.npz`.

**Cache.** `<work>/hic/<name>.<bam stem>.contacts.npz`, in the misjoin work folder (`misjoin_work/`
of the results folder, or `--work-dir`), plus a `.json` record with the BAM path, size and mtime,
the SHA-1 of every AGP used in the lift, the input sequences and lengths, `--hic-min-mapq`, the bin
sizes and `HIC_INDEX_VERSION`. A matching record is reused; anything else rebuilds it. `cleanup`
does not remove it (it removes only listed globs). Under `--cluster` the build is one job, submitted
only when the cache is stale. Measured: 3–4 min and 1.5 GB for 7.5–10 GB BAMs (39–55 M
pairs), at about 0.2 M pairs/s with pysam.

## Phase 2: misjoin evidence

**Points tested** on each target assembly:

* every break of every junction (single breaks at `break_pos` over `[break_lo, break_hi]`;
  segment edges at each edge);
* every input join: every AGP component boundary (with or without a gap line), else every N run
  from `gaps.bed`.

**Windows.** For W in (100 kb, 1 Mb): the crossing count `n` is the number of unique cis pairs with
one mate on each side of x and the two at most h apart, with h = min(W, distance from x to the
nearest other tested point or sequence end). A junction's window is also clipped to its two side
runs, since the window must test this join and not a neighboring one. A junction bounding a 70 kb
insert of another chromosome shows why: its 100 kb ratio is 0.006 and its unclipped 1 Mb ratio 0.85. `n_low`
counts low-class pairs the same way.

**Expected.** Control points every `--hic-control-step` (20 kb) on the same sequence, at least h
from its ends and from every tested point, are measured with the same h. They give `ctrl_median`,
`ctrl_p05` and `n_ctrl`, as reads do with `expected_spanning`/`p_no_spanning`. With fewer than
`--hic-min-controls` (10), controls are pooled from every sequence of the assembly at the same h,
flagged `hic_genome_controls`.

**Informativeness.** The unique-class marginal of each near flank, `[x−f, x)` and `[x, x+f)` with
f = min(h, 100 kb) (crossing pairs come mostly from near the point), is compared with the median
near-flank marginal at the controls. A flank below `--hic-anchor-min-ratio` (0.5) of it cannot test
the join: flag `hic_low_mapq` when its all-class marginal is not low (pairs there but not placed
uniquely), else `hic_low_coverage`. Controls are held to the same standard: those whose flanks fall
below the threshold are dropped before the median and 5th percentile are taken. In the scaffold
sets of two haplotypes 98.6% identical, where most pairs place at MAPQ < 10, unfiltered controls
had a 5th percentile of 1–5 pairs at 100 kb, which left almost every join without power.

**Low-MAPQ crossing.** A window that would contradict, but whose crossing pairs at any MAPQ reach
`--hic-support-ratio` × the controls' any-MAPQ median, is flagged `hic_low_mapq` and left
uninformative: the join may be present, with its pairs placed on the other copy. (A join in one
such set: 0 unique crossing pairs at 1 Mb against a median of 241, but 1,261 at low MAPQ.)

**Verdict per window**, with power when `ctrl_p05 ≥ --hic-min-expected` (20 pairs), the controls
suffice and both flanks are informative:

* `supports`: n ≥ `--hic-support-ratio` (0.3) × `ctrl_median`;
* `contradicts`: n < `--hic-contradict-ratio` (0.1) × `ctrl_median` and n < `ctrl_p05`;
* `weak` otherwise.

The point's `hic_verdict` is `supports` if any powered window supports (a join with missing
sequence between its sides is low at 100 kb but supported at 1 Mb). It is `contradicts` if every
powered window contradicts. Otherwise it is `uninformative`, or `none` without Hi-C. Thresholds
are calibrated on the validation sets before they are fixed; the defaults above are starting
values.

**Trans partners.** For each flank, the coarse bins within h, the strongest partner *end*: an end
is the outer min(1 Mb, half the length) of another input sequence of at least 1 Mb (in one test assembly a 616 kb repeat-rich contig, with little unique coverage, was every flank's partner otherwise), or of the same sequence when
farther than 1 Mb along it. The score is observed / expected. Expected is the product of the two
ranges' factors, where a coarse bin's factor is its unique coverage × sqrt(2 × all unique trans
pairs) / total unique coverage. Coverage, not the trans marginal, is the base: with trans marginals,
the true partner end, which takes most of a flank's trans pairs, looked as expected as any other.
The normalization keeps the largest chromosome from being every flank's partner, as raw counts make
it in one test assembly. It also fixes end orientation where coverage is uneven: one scaffold's L end
has 294 pairs with its partner's end against 128 for its R end, but per unit coverage the contacts
rise steadily toward the R end (0.013 → 0.09–0.19 per covered pair), and the table ranks the R end
first.

**Rules** (`apply_hic()`, after reads and partner reads, before `apply_read_power()`; `Hi-C` means
the junction's verdict at all its breaks):

| Sisters / current call | Hi-C | Result |
|---|---|---|
| contradict (`break`) | contradicts | `break`; confidence `high`, flag `hic_contradicts`. This lifts the `medium` cap at scaffold gaps (with `--break-scaffold-gaps`) and the no-read cap. `apply_read_power()` treats it as confirmed, except that `reads_span_low_mapq` (reads at MAPQ ≥ 1 cross it) still sends it to `review`. |
| contradict, held for `review` (`misjoin`/`repeat_misjoin` at a scaffold gap, or with `copy_unconfirmed`, `sparse_sides`, `piled_side`, `nested_runs`) | contradicts | `break`, `high`, unless reads show the joined sequence (at any MAPQ ≥ 1: read power is measured there before the Hi-C rules); at a scaffold gap not with `--keep-scaffold-gaps` |
| contradict (`break`) | supports | `review` (`low`), flag `hic_supports`: a lineage structural variant. `keep` when reads also span it. Never `break`, even with a read split. |
| any | uninformative / none | unchanged (flag `hic_uninformative` when Hi-C was given) |
| `sister_supported` (`keep`) | contradicts | `review`, flag `hic_contradicts` (two lines of evidence disagree) |
| review calls (`unresolved`, `reference_only`, `insertion`, ...) | contradicts | unchanged action; flag `hic_contradicts` (sisters are needed to break) |
| inside a curator join | any | `keep`, `high`, flag `curator_join`; `curator_join_contradicted` and a warning when sisters contradict |

Scaffold gaps (decided 2026-12-16): a gap junction that sisters contradict but that was held for
`review` becomes a `high` `break` when Hi-C contradicts it too, by default, with or without
`--break-scaffold-gaps`. `--keep-scaffold-gaps` opts out: no break at any scaffold gap, and such
junctions stay `review`, flagged `hic_contradicts` (it cannot be combined with
`--break-scaffold-gaps`). Curator joins are exempt: a manual join (from PretextView, say) that the
`--assembly-agp-baseline` comparison finds stays `keep`, `high`, flagged `curator_join_contradicted`
with a warning, even when sisters and Hi-C both contradict it (`apply_curator()` runs last). Without a Hi-C BAM, or where Hi-C is uninformative, nothing changes:
`--break-scaffold-gaps` still breaks gaps on sister evidence alone at `medium` at most, and without
it they are reviewed. Hi-C still never breaks a join by itself.

**Outputs.**

* `misjoins.tsv` gains, per break: `hic_verdict`, `hic_n_100kb`, `hic_n_low_100kb`,
  `hic_expected_100kb` (control median), `hic_p05_100kb`, `hic_window_100kb` (h used), the same
  four for 1 Mb, `hic_left_partner`, `hic_right_partner` (`seq:L|R:obs/exp`), and `agp_edit`
  (`curator_join`/`curator_break`/empty). Columns stay empty without Hi-C or AGP.
  `docs/output_formats.md` and the report readers are updated; a schema bump only if a template
  reads them.
* `<name>/<name>.hic_joins.tsv`: one row per tested point (every input join, and every junction
  break), with the same metrics, the AGP join kind (gap type and evidence from the AGP), curator
  status, and the misjoin call when there is one. This is the full audit of the scaffolder's
  joins; joins that are not junctions are reported, never broken (no sister test there).
* `<name>/<name>.hic_ends.tsv`: for every pair of sequence ends (sequences ≥ `--hic-min-end-seq`,
  1 Mb), the unique contacts, obs/exp, the percentile of obs/exp among all end pairs of the
  assembly, and whether each end is the other's best partner. This is a coverage-normalized
  end-link table, and the scoring primitive phase 3 uses.

## Phase 2b: misjoin candidates from contact drops

Junctions come from switches between reference chromosomes or copies along a contig's macro
blocks, and Hi-C only scores junctions already proposed. A misjoined segment that barely aligns to
the reference (a head of another lineage's chromosome, with a few tens of kb aligned over several
hundred kb) gives no junction, and was missed. YaHS contig error correction finds such joins where
cis contacts drop inside a contig, but alone it is unsafe: in one test assembly most of its cuts
fell in continuous sequence that dozens of HiFi reads span. So contact drops only propose
candidates; sisters and reads decide them.

**Scan** (`HicEvidence.scan_drops()`, per input sequence):

* Every fine-bin boundary (5 kb) of a contig of a nuclear class (not organelle, rDNA, cobiont or
  circular-element contigs, whose own structure is no misjoin of the chromosomes) inside a
  stretch between gaps and AGP joins, at least
  `--hic-candidate-min-side` (100 kb) from both ends of the stretch, and not within
  `repeat_edge_tol` (2 kb) of a gap or join (those are tested in `hic_joins.tsv`).
* At the smallest window (100 kb, clipped to the room on each side), a boundary drops by the
  verdict rule of phase 2 on unique pairs (`n` < 0.1 × the controls' median and < their 5th
  percentile, with power, and unique plus low pairs < 0.3 × the controls' any-MAPQ median).
* Where a unique flank is below `--hic-anchor-min-ratio` of the controls' (sequence placed at low
  MAPQ, as between near-identical copies), pairs at any MAPQ are used instead, against the
  controls' any-MAPQ median times the coverage of the two flanks at any MAPQ relative to the
  controls' (each capped at 1, each at least `drop_min_flank`, 0.2): a flank with a fifth of the
  usual pairs still contacts the other side at a fifth of the usual rate when the join is real.
  These candidates are flagged `hic_drop_low_mapq`.
* Adjacent dropping boundaries form one drop, placed at the lowest ratio (ties: nearest the middle
  of the run).
* A drop is kept only when it holds at the largest window too (1 Mb, clipped to the room; halved
  down to about twice the smallest while the controls are too few, as on sequences shorter than two
  windows). Missing sequence or a local hole in mappability lowers the near contacts only; a join
  of unrelated sequence lowers the far ones as well. The 100 kb test alone proposed many local
  drops that 1 Mb supports.

**Candidates** (`misjoin/drops.py:propose()`): drops within the smallest window of a reference
junction's interval on the same contig are left out (that junction is tested there already). Each
remaining drop becomes a junction of type `hic_drop` (`<contig>:h<n>`), its interval the drop's
run of boundaries. Each side is the contig from the drop to the nearest gap, junction interval,
other drop or contig end; its chromosome is the reference chromosome with the most macro-block bp
on it (any block size: such a head often carries 10–30 kb of its source chromosome). A side with no
macro block has no chromosome (empty `left_ref`/`right_ref`, subgenome `*`): sisters of every
subgenome test it, and the coverage test (`--min-chrom-frac`) is skipped for it.

**Calls.** Sisters, reads, read power, tandem arrays and telomeres as for any junction (`decide()`,
`apply_reads()`, `apply_read_power()`); a candidate without sister evidence is `hic_only` rather than
`reference_only`. Hi-C proposed it, so its own contradiction is reported (`hic_verdict`, a
`hic_joins.tsv` row of kind `hic_drop`) but not applied: no `hic_contradicts` lift, and
`apply_read_power()` does not take it as confirmed. A `break` stands only on reads that split it
(`reads_split`, `reads_one_edge`: `high`), or, where sisters contradict it, on reads absent where a
real join would have them (`reads_absent`: `high`). Any other `break` becomes `review` (`low`, flag
`hic_drop_unconfirmed`), and without sister contradiction a candidate is `review` unless reads
split it.

**Separation.** Candidates are kept apart from reference junctions throughout: their own sister
query and probe files (`hic_regions.*`, `hic_probes.*` in the work folder), Hi-C pass and appended
rows. Partners, borrowed read verdicts, short inserts and nested runs concern reference junctions
only. A candidate's read-power controls stay out of every junction's interval; a reference
junction's ignore the candidates. The calls of reference junctions are the same with and without
candidates. `--no-hic-candidates`
(`--misjoin-no-hic-candidates` in `assess`, `[misjoin] hic_candidates`) turns the scan off.

**Validation.** On the misjoin evaluation set (assemblies with known chimeras and with YaHS cuts in
continuous sequence, both checked with HiFi reads), the scan found both chimeras the reference
junctions missed, each a head that barely aligns, one of them only by pairs at any MAPQ. It
proposed none at the continuous sites, and few other candidates beyond those near existing
junctions. A version without the 1 Mb persistence test, or with the any-MAPQ class unscaled by flank
coverage, either proposed many local drops or missed the low-MAPQ chimera. With the implemented
calls, no reference junction's row changed there or on read-backed sets without Hi-C. One of the two
chimeras is reviewed (it lies in a tandem array, where reads are uninformative); at the other, about
as many reads run through the drop as split there, so the read rules keep it, as they would a
reference junction with the same reads.

## Phase 3: scaffold (second round)

`dnadis scaffold` reads `--hic` and the AGPs from the run record. The index for a broken assembly
is rebuilt with the break AGP composed after the existing lift (BAM contig → input → broken piece).
That is one more streaming pass, cached by the same key; rebinning the index across cuts would be
inexact at bin edges.

* **Join scoring:** each join that RagTag or the built-in scaffolder proposes (two component ends
  with orientations, or a fragment placed into a gap: two such joins) is scored from
  `hic_ends`-style obs/exp against the background of all end pairs.
  * **Accept**, AGP evidence `proximity_ligation`: obs/exp at or above the background's
    `--hic-accept-percentile` (99th) and mutual best partners (or within 2× of best).
  * **Veto**: far fewer pairs than a real join of these stretch sizes would have, with power
    (`hic_absent`), or a strong rival scoring at least 3× the join at the same size
    (`hic_other_partner`; below). The component is written on its own (`scaffold_exclusion` =
    the reason), or the fragment is not placed.
  * **Reference only**, AGP evidence `align_genus`: otherwise (weak or uninformative Hi-C).
* **Locked blocks:** curator joins and Hi-C-supported input adjacencies are never reordered or
  reoriented, and no fragment is placed into their gaps. Curator breaks are never rejoined: a
  proposed join of the two ends of a curator break is vetoed (`curator_break`).

### As implemented

* **Index.** For an assembly scaffolded from its input FASTA, the assessment's cache
  (`misjoin_work/hic/`) is reused when its key matches. For a broken one, the break AGP is
  composed one level over the input (`agp.compose()`: an unbroken contig keeps its name in a break
  AGP, which `resolve()` would read as a cycle), and the index is cached in
  `<name>_classification/scaffolding/hic/`.
* **Stretches.** A component end is the outer min(1 Mb, half the length) of the sequence; ends of
  sequences shorter than two coarse bins (200 kb) are uninformative. A gap flank is up to 1 Mb of
  the anchor beside the gap, stopping at the next gap, and at least one coarse bin.
* **Matched size.** Obs/exp of adjacent stretches scales as about 1/size (contacts decay as about
  1/distance), so a join is scored with both stretches clipped to the smaller, in whole coarse
  bins at the join (`bins`), against a background of all pairs of ends of that many bins of
  sequences of at least `min_end_seq` (1 Mb). One background is built per size and cached; with
  100 kb bins and 1 Mb ends there are at most 10.
* **Rivals** are ends of the same size on other sequences of at least `rival_min_seq` (200 kb),
  with at least `partner_min_pairs`, plus the two ends of the other sequence of the join (so the
  far end of a short component is always a candidate: its other orientation); the join's other
  stretch is left out. An end of a sequence too short for ends of the join's size is scored at its
  own size (obs/exp with the stretch clipped to it, percentile among ends of that size) and
  divided by the controls' median adjacent obs/exp at that size over the join's size before it is
  set against the join (adjacent stretches score higher the smaller they are). A rival "pulls" its stretch when it is at the 95th percentile or above and
  scores above the join. Rivals decide acceptance (within 2× of both) and orientation, and which
  component a veto leaves out, and a strong one well above the join vetoes it (rival veto,
  below).
* **Power veto.** The controls are pairs of adjacent stretches of the join's two sizes inside
  sequences, every max(size) along each sequence, never spanning an input gap, with both stretches
  at 0.5–2× the median coverage of such stretches. Each control's pairs divided by its
  coverage-factor product, times the join's, is what the join would show if real. Coverage
  factors are capped per bin at `coverage_cap` (2) × the median bin's: a collapsed repeat (a
  satellite, knob or rDNA array assembled as one copy) has coverage scaled by its copy number, but
  its pairs with its neighbor are not (one 100 kb bin at 167× median coverage at the end of a
  short contig made a real maize join expect 29× too many pairs). Missing
  sequence at a join lowers that (measured on the triploid test assemblies, 1 Mb stretches keep 0.85 of
  their pairs across 100 kb, 0.42 across 1 Mb, 0.26 across 2 Mb, 0.10 across 5 Mb and 0.035
  across 10 Mb; 200 kb stretches keep 0.16 across 1 Mb and 0.03 across 5 Mb), so the test is
  against `absent_ratio` (0.1) of the controls: their counts times 0.1, Poisson or, when they
  vary more, negative binomial (method of moments), with the mean lowered by 1.645 standard
  errors, as for reads at a misjoin (`misjoin.reads.p_no_reads()`). The join is vetoed
  (`hic_absent`) when P(X ≤ observed) ≤ `max_p` (0.001). The test runs only with at least
  `min_controls` (20) controls and a lowered mean of at least `min_expected` (10) pairs; otherwise
  the join is `reference` with reason `hic_low_power`. A weak join that is present (more than
  about 0.1 of an adjacent join's pairs) is never vetoed, nor one whose stretches have too
  little unique coverage to tell.
* **Rival veto.** A join that is not accepted, whose power test can test it (as above), and where
  a stretch's rival pulls it (95th percentile or above) and scores at least `rival_veto_ratio`
  (3) times the join, both at the join's matched size (a shorter rival end at its own size,
  through the size factor), is vetoed too (`hic_other_partner`). A component placed next to its
  true neighbor's neighbor keeps many pairs, too many for the power veto (about 0.4 of an
  adjacent join's across 1 Mb), but its true neighbor scores several times more. Matched size
  removes the bias that made the earlier rival veto unreliable, a 1 Mb rival set against a short
  join stretch. A join the power test cannot test is not rival-vetoed: a stretch with too few
  unique pairs scores low against any rival (without this, 29% of repeat-dense true joins of
  2 Mb pieces were vetoed in the maize line with the fewest unique pairs). The test also needs
  20 controls, so in an assembly with few sequences of at least twice the stretch size (fewer
  than 20 places for an adjacent pair of 1 Mb stretches) neither veto runs for long joins, and
  they stay on the reference (`hic_low_power`). The absence test scales the controls' variance
  by 0.1² and leaves out the binomial-thinning term; for overdispersed controls its P is
  slightly low, which matters only near `max_p` (true joins' lowest P is 0.9).
* The thresholds (99th percentile, 2×, 95th, 3×, 0.1, 0.001, 10 pairs, coverage cap 2×) are constants of
  `JoinParams`, not options; `dnadis scaffold --no-hic` turns the scoring off.
* **Which component a veto leaves out.** When one end is pulled to a rival on another component
  of the same layout (or gap-fill chain), the component it was joined to is its odd partner and
  is left out. The exception is a rival on the pulled component's other neighbor whose join with
  it is `hic_orientation`: Hi-C then links the pulled component's ends the other way round, it
  may be reversed, and the join stays on the reference (reason `hic_rival_behind`, with a
  warning) instead of leaving out a component the conflict does not concern. Otherwise the
  shorter component is left out. The guard then reruns the out-of-order and telomere checks on
  the layout without the components Hi-C left out, the telomere ones from scratch (a component
  left out as beyond the telomere of one Hi-C then left out stays). Hi-C never reverses a
  component.
* **Orientation.** A join where a stretch's rival is the far end of the other component of the
  join, scoring above the join at the 95th percentile or above (a weaker one is noise between
  unlinked stretches and must not shield them from a veto), is `reference` with reason
  `hic_orientation`: never accepted (no
  `proximity_ligation` on an orientation Hi-C does not back) and never vetoed for this; the log
  names the component that may be reversed.
* **Locked gaps.** Since input sequences are the scaffolder's units, input adjacencies are never
  reordered anyway; the lock applies to gap filling. A gap is locked when it overlaps a curator
  join, or when Hi-C supports the join at the smallest window (100 kb) with a crossing count of at
  least `gap_lock_ratio` (0.8) of the controls' median: nothing is missing between the sides.
  "Supports" alone (0.3 of the median) is not enough, since with contacts decaying as ~1/distance
  a gap missing 50 kb keeps about half of the crossing pairs over 100 kb, and one missing 100 kb
  about 0.4, so fragments of up to 100–150 kb could never be placed. A gap supported only at 1 Mb
  stays open.
* **Outputs.** Gap lines of accepted joins carry `align_genus;proximity_ligation`; every scored
  join and fill is a row of `<name>.scaffold_joins.tsv`; `scaffold_exclusion` gains
  `hic_absent`, `hic_other_partner`, `curator_break`, `hic_gap_supported` and `curator_join_gap`.

## Validation (SLURM, scratch in `$TMPDIR`)

Three test assemblies:

* **Test assembly 1**, a triploid scaffolded per set with YaHS: the two haplotypes of one subgenome
  (hap1, hap2; 98.6% identical) and the third copy (sub2), each with its Hi-C BAM and YaHS AGP,
  against a synthetic lineage reference.
  * `hic_ends.tsv` should show the pieces of three chromosomes YaHS left apart as uninformative or
    unsupported.
  * A join a curator made in hap1 should be strongly supported (raw 707 vs end-pair median 45), with
    two joins in hap2 as a cross-check.
  * Signal ratio between the haplotype sets and sub2 should be about 7×.
* **Test assembly 2**, haplotype-resolved: a junction bounding a 70 kb insert of another chromosome
  contradicts at both clipped windows; the junction at its other end is reported.
* **Test assembly 3**, a hybrid with a contig joining chromosomes of two subgenomes at ~640 kb in a
  shared repeat array: contradicts at the junction, or uninformative if the array swallows the
  windows.
* Unit tests: AGP parsing, composition and snapping on synthetic AGPs. Pair streaming on a tiny
  pysam-written name-sorted BAM (duplicates, secondary, supplementary, unmapped mates, MAPQ
  classes). Crossing counts vs brute force. Window clipping. Verdicts and every rule in the table.
  Cache reuse and invalidation. Curator-join and curator-break detection, including a cut inside a
  contig.

### Results (2026-12-15)

Runs on SLURM, with code from exported commits.

* **Index.** Test assembly 1 (7.5–10 GB BAMs, 39–55 M pairs): 3–4 min, 1.3–1.6 GB each. Only 11% of
  the haplotype sets' pairs and 34% of sub2's are unique at MAPQ ≥ 10. Test assembly 2 (48 GB, 262 M
  pairs): 19–22 min, 2.4 GB.
* **Test assembly 1, YaHS joins** (`dnadis assess` on the three scaffold sets, sisters the run plus a
  cohort of related assemblies, `--misjoin-break-scaffold-gaps`). Of 270/295/226 joins, 221/245/196 are
  supported, none contradicted, the rest uninformative (mostly `hic_low_mapq`). All 33 junctions are
  `sister_supported`, and Hi-C supports most and contradicts none, so no call changed.
* **End pairs.** In hap1 the expected end pair ranks first (obs/exp 277, strong); in hap2 the two
  expected pairs rank first (both strong). Raw counts favored the other end of two of these
  scaffolds, but those ends have more coverage: per unit coverage, contacts rise toward the ends the
  table ranks. The unjoined pieces read as expected: of three pieces of one chromosome, two ends are
  strongly linked and the third piece is linked to neither; the two pieces of another are strongly
  linked; a third pair sits at the 75th percentile; in sub2 one pair is mutual best but at the 86th
  percentile only.
* **Test assembly 2, the 70 kb insert.** The junction at its gap end contradicts: 46 pairs at the
  65–70 kb window clipped to the insert, against a control median of 908–972. Unclipped, it would read
  as low MAPQ, with a 1 Mb ratio of 0.70. Its call is `insertion`, so it is flagged and stays `review`.
  The junction at the other end is `hic_low_coverage` (near flank 0.29 of controls) and stays a
  split-read `break`. Hi-C changed no call compared with the same run without it. Partner ends point
  to the insert's own chromosome once short sequences are excluded.
* **Test assembly 3.** A rerun of its assembly already cuts the chimeric contig at 640 kb (one break
  in each subgenome's scaffold), so there is no junction left to test.

### Phase 3 results (2026-12-15)

`dnadis scaffold` on the YaHS assessment of test assembly 1 above (three scaffold sets, hap1, hap2
and sub2, each with its Hi-C BAM and YaHS AGP; scaffolded from the input FASTAs, 16 min with
`--cluster`). Every join RagTag
proposed, and every gap fill, is in `scaffold_joins.tsv`:

| Set | Joins scored | Accept | Reference | Veto |
|---|---|---|---|---|
| hap1 | 7 joins + 3 gap-fill joins | 3 + 2 | 2 (1 `hic_orientation`) | 2 + 1 |
| hap2 | 6 joins | 3 | 3 | 0 |
| sub2 | 1 join + 2 gap-fill joins | 0 + 2 | 1 | 0 |

* **Expected joins accepted.** Two joins in hap1 (obs/exp 20 and, with a 103 kb end, 1,399) and
  two in hap2 (250–263), the ends the coverage-normalized end table pointed to; a third hap2 join
  is accepted at 248. Gap fills into one hap1 and one sub2 scaffold are accepted on both sides
  (obs/exp 112–375).
* **A veto as expected.** In one hap1 chromosome, RagTag laid out a 636 kb fragment and two
  scaffolds against a fourth. That scaffold's end is linked to the far one of the two (15.5,
  99.3rd percentile), so the fragment (0 pairs) and then the nearer scaffold (2.9) are left out
  as its odd partners (`hic_other_partner`), and the linked pair is joined with
  `proximity_ligation`. The fragment is also refused the gap it fit on the reference.
* **Weak joins stay on the reference.** Four joins at the 27th–98.6th percentile (two just
  under the accept threshold, neither end with a rival 3× stronger) keep `align_genus`.
* **Orientation.** In one hap1 chromosome, an end prefers the far end of its neighbor (277) over
  the near end RagTag puts beside it (199). The first run accepted the join (within 2×) and
  labeled it `proximity_ligation`. A profile of the first 500 kb of the one against the other's
  100 kb bins shows no gradient: the highest obs/exp is at the near tip (694, 10 pairs), the 277
  comes from a bump 1.4–1.6 Mb in (43 pairs), and counts are 2–25 pairs per bin. Hi-C links the
  two but does not settle the orientation. The `hic_orientation` rule was added for this case:
  the join now stays on the reference (`align_genus`) with a warning. It is the only accepted
  join of the three sets the rule changes.
* **Index reuse.** The first run rebuilt the three indexes (3–4 min each) instead of reusing the
  assessment's, because the scaffold run listed the sequences in FASTA order and the assessment in
  contig_summary order, and the cache key includes the order. `assessed_order()` now takes the
  assessment's order when the sequences are the same; the rerun reused all three (5.5 min in all,
  against 16).
* **Not exercised on real data:** curator edits (no baseline AGP here) and a broken assembly's
  composed index; both are covered by unit tests.
* **Stretch size (checked 2026-12-16).** Join stretches range from a fragment's 100 kb half-end
  to 1 Mb, while the background and the rivals are 1 Mb ends. With contacts decaying as about
  1/distance, obs/exp of adjacent stretches scales as about 1/size: in these sets two adjacent
  100 kb stretches inside a sequence score a median of 1,280–1,420, 1 Mb stretches 166–176; the
  99th percentile of the end-pair background is 43–193 for 100 kb ends and 5–12 for 1 Mb ends.
  Pairs farther apart than the stretches do not scale. Rescored at matched size (both stretches
  clipped to the smaller, against a background and rivals of ends of that size), every accepted
  join of the three sets stays at the 99.7th percentile or above, so no accept changes. One veto
  would be lost: at 300 kb the rival of the 1 Mb end beside the 636 kb fragment falls below
  `partner_min_pairs` (10), and the fragment (0 pairs) would be placed on the reference alone.
  This led to the matched-size accept, the power veto and the size-matched rival veto above
  (both stretches clipped to the smaller, the background and the rivals at that size, a rival
  of a shorter sequence at its own size through the size factor). Under these rules that veto
  does not come back: the fragment has 0 unique pairs at the join (0.1–0.6 expected), so it is
  untestable and neither veto applies.

### Matched-size accept and power veto (2026-12-16)

Scored on three plant assemblies with chromosome-scale contigs, a Hi-C BAM and a curated release:
one sorghum and two maize. At MAPQ ≥ 10 the sorghum index keeps 96 M pairs (24% of pairs, 132 k
per Mb), maize 1 122 M (7%, 50 k per Mb) and maize 2 294 M (18%, 132 k per Mb).

* **Truth set.** Contigs of 20 Mb or more were cut on coarse-bin boundaries into blocks of eight
  pieces of 100, 200, 300 and 500 kb and 1 and 2 Mb (up to six blocks per contig, at least 2 Mb
  apart), so the cut index is the contig index relabeled, with exact counts. Joins: true
  neighbors, true with a long neighbor, true with one piece flipped, skips of 1, 2 and 5 pieces,
  and pieces of different contigs (trans). Shares of all joins of a kind, for pieces of 200 kb
  to 2 Mb (100 kb pieces, with one-bin ends, are untestable under both scorings), previous
  scoring → this one:

  | | Sorghum | Maize 1 | Maize 2 |
  |---|---|---|---|
  | True, accepted | 99–100 → 99–100% | 89–95 → 88–95% | 99–100 → 98–100% |
  | True, vetoed | 0 → 0% | 0–3 → 0% | 0–1 → 0% |
  | True, untestable | 0 → 0–1% | 0 → 5–11% | 0 → 0–1% |
  | Flipped piece < 1 Mb, accepted | 99–100 → 0–1% | 88–90 → 1–4% | 98–100 → 1–4% |
  | Skip 1 < 1 Mb, accepted | 98–99 → 2–4% | 88 → 2–4% | 96–99 → 4–6% |
  | Skips ≥ 1 Mb, vetoed | 64–100 → 0% | 87–96 → 0–10% | 96–100 → 0–17% |
  | Trans, vetoed | 100 → 86–100% | 98–100 → 74–84% | 100 → 93–100% |

  Flipped and skipped short pieces were accepted before because only 1 Mb sequences were rivals;
  with rivals down to 200 kb and the partner's far end, they stay on the reference
  (`hic_orientation` for 85–99% of flipped pieces). A near-but-wrong join at 1 Mb or more is
  mostly no longer vetoed (its pairs are present, if fewer), but it is not accepted either
  (0–3%). Of the testable trans joins 97.8% are vetoed in sorghum (the rest are 0.5–2 Mb
  pieces, 33 of 44 at 2 Mb, at P 0.001–0.07) and 99.8–100% in maize; nearly all the others are untestable, with a
  low-MAPQ share of 0.8 or more (0.95 in maize 1), where the previous scoring vetoed from rival
  noise and also vetoed 2–8% of true joins.
* **Repeat-dense pieces** (the tenth with the highest low-MAPQ share; in maize 1 these have no
  unique pairs at all): true joins are accepted at 98% (sorghum), 27% (maize 1) and 92% (maize 2),
  as before, and none is vetoed (before: 0, 8 and 2%); the rest are untestable.
* **`max_p`.** True joins never come near the veto (lowest P 0.99 in sorghum, 0.90 and 0.91 in
  maize). At 0.01, trans vetoes gain 0–2 points, while vetoes of skip-5 joins (1–10 Mb of
  sequence missing, as at a real join across an unassembled centromere or NOR) rise from 0 to 2%
  in sorghum and from 7 to 19% and 26% in maize; `max_p` stays 0.001.
* **Real joins.** The joins of the curated releases: none is vetoed. Sorghum's one join is
  accepted as before. Of maize 1's seven, five are accepted, as before, but not the same five:
  one at the 98.7th percentile before reaches the 99.3rd at matched size, and one with 9–11
  pairs, accepted before at the 99.3rd, drops to the 98.75th and is untestable
  (`hic_low_power`), so it stays on the reference; one more stays on the reference at the 98.75th
  percentile under both. Of maize 2's ten, five are accepted as before; two curator joins around
  an 850 kb segment the curator moved, vetoed before by rivals, now stay on the reference (P 0.99
  and 0.12), and a join with 1–2 pairs is untestable. One join, of a 0.9 Mb contig whose last
  100 kb bin is at 167× median coverage, was vetoed until coverage was capped (6,922 pairs
  against 261,000 expected; capped, 11,000 expected and P = 1). Flipped variants of the curator
  joins are vetoed or not accepted; in maize 1 one accepted before is now `hic_orientation`.
* **Test assembly 1** (the phase-3 runs above), changes from the previous scoring:
  * The 636 kb fragment is no longer refused its gap: it has 7 unique pairs in all and its bins
    are entirely low-MAPQ, so the join is untestable (0.5 pairs expected) and it stays where the
    reference puts it. The previous veto came from the flank's rival, which is the anchor's own
    chromosome-end partner, not evidence about the fragment.
  * The nearer scaffold of that layout is still left out, now as `hic_absent` (P = 2 × 10⁻⁴).
  * Three joins of two long components (5–17 Mb pieces of one chromosome, joined by RagTag on
    the reference) are vetoed: 12, 16 and 79 pairs against 1,772, 1,082 and 4,694 expected. The
    pairs between each two are flat along their whole length (for example 5–17 per Mb window),
    with no rise at the joined ends, so Hi-C does not put them side by side, and the shorter is
    left out.
  * Two gap-fill joins go from accept to `hic_orientation`: the fragment's far end scores above
    its near end against the flank. The fragment is still placed.

### Rival veto (2026-12-17)

The matched-size scoring above, with the power veto alone, kept near-but-wrong joins of 1–2 Mb
pieces on the reference instead of vetoing them (their pairs are present, if fewer), and the
share of all wrong joins vetoed fell from 56–64% to 28–35%. The rival veto (above) brings them
back. Truth set as above, pieces of 200 kb to 2 Mb, vetoes of skips of 1/2/5 pieces:

| | Sorghum | Maize 1 | Maize 2 |
|---|---|---|---|
| 1 Mb: previous scoring | 85/99/100% | 87/91/93% | 96/100/100% |
| 1 Mb: power veto alone | 0/0/0% | 0/0/10% | 0/1/17% |
| 1 Mb: with rival veto | 84/98/100% | 83/86/85% | 95/97/97% |
| 2 Mb: previous scoring | 64/92/100% | 94/95/96% | 98/99/99% |
| 2 Mb: power veto alone | 0/0/0% | 0/1/4% | 0/1/5% |
| 2 Mb: with rival veto | 63/91/100% | 89/89/87% | 98/99/99% |
| 200–500 kb: with rival veto | 67–80/94–96/98–99% | 68–74/83–85/84–87% | 73–82/94–95/95–98% |
| Wrong joins vetoed, all | 56 → 34 → 90% | 62 → 28 → 80% | 64 → 35 → 93% |
| True joins vetoed | 2 → 0 → 0 | 22 → 0 → 0 | 4 → 0 → 1 |

The accept, orientation and untestable rates do not change. Short near-but-wrong joins, accepted
under the previous scoring, are now vetoed rather than kept on the reference. In maize 1 the
missing 11–17% are untestable (no unique pairs). Of 11,385 true joins, those with a long neighbor included, two are vetoed by
the rival: one in maize 2 and one in maize 1 beside a long neighbor, both in stretches 91–99% low-MAPQ with the rival 3.7× the
join. A ratio of 4 clears both but drops skip-1 vetoes of 1 Mb pieces from 84% to 34% in sorghum;
keeping stretches of 90% low-MAPQ or more out of the rival veto clears both but loses 4–28% of
the correct rival vetoes. The ratio stays 3. Replayed ratios, true/repeat-dense true joins vetoed:
2× vetoes up to 6% of repeat-dense true joins of 1 Mb pieces in maize 2, 3× up to 3% (one join), 4× and 5× none.

* **Real joins.** Sorghum's and maize 1's release joins: unchanged (none vetoed). In maize 2 the
  two curator joins around the 850 kb segment the curator moved are vetoed again, as under the
  previous scoring: Hi-C links the segment to another contig end at obs/exp 448, against 59 and
  25 for its curated neighbors (rivals 7.6× and 17.8×, 100th percentile), and the two contigs the
  segment was put between link directly at 260 (accepted). Hi-C disagrees with that move.
* **Test assembly 1:** no change from the power veto alone; the rival veto vetoes none of its
  joins. The 636 kb fragment stays untestable (no unique pairs) and is placed.
