#!/usr/bin/env python3
"""
Data models for dnadis.

Contains dataclasses for synteny blocks, chains, and classification results.
These have zero dependencies on other modules, making them safe to import anywhere.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import TYPE_CHECKING, Dict, List, Optional, Set, Tuple

if TYPE_CHECKING:
    from dnadis.detection.organelle_graph import MasterCircle


# ----------------------------
# Shared reference context for multi-assembly support
# ----------------------------
@dataclass
class ReferenceContext:
    """Shared reference state prepared once and reused across assemblies.

    Holds everything derived from the reference genome: chromosome lengths,
    ID normalization maps, GC baseline, GFF3 annotations, extracted proteins,
    organelle/rDNA reference sequences, and computed thresholds.
    """
    ref: Path
    ref_lengths_norm: Dict[str, int]
    ref_orig_to_norm: Dict[str, str]
    ref_norm_to_orig: Dict[str, str]
    ref_ids_raw: Set[str]
    ref_gc_all: Dict[str, float]
    ref_gc_mean: Optional[float]
    ref_gc_std: Optional[float]
    ref_gff3: Optional[Path]          # filtered GFF3 (or None)
    tx2loc: Dict                       # transcript → (chrom, start, end, strand)
    tx2gene: Dict                      # transcript → gene_id
    proteins_faa: Optional[Path]       # extracted proteins (protein mode only)
    chrC_ref: Optional[Path]
    chrM_ref: Optional[Path]
    rdna_ref: Optional[Path]
    chr_like_minlen: int
    ref_lengths_tsv: Path
    # Telomere repeat unit (G-rich strand) and caller (tidk / builtin) used
    # for the reference and every assembly
    telomere_motif: str = "TTTAGGG"
    telomere_caller: str = "builtin"
    # Reference nuclear GC with satellite arrays kept (ref_gc_mean/std leave
    # them out when --gc-satellite-mask is on), for contigs whose deviation GC
    # keeps theirs; None: same as ref_gc_mean/std
    ref_gc_mean_whole: Optional[float] = None
    ref_gc_std_whole: Optional[float] = None
    # Reference compleasm run (detection.compleasm.ReferenceCompleasm), set by
    # main() inside the executor scope; None when compleasm is off
    compleasm: Optional[object] = field(default=None, repr=False, compare=False)


# ----------------------------
# Synteny-block chaining (shared with both modes)
# ----------------------------
@dataclass
class Block:
    """Represents a single alignment block from PAF or miniprot output."""
    qs: int
    qe: int
    rs: int
    re: int
    matches: int
    aln_len: int
    mapq: int
    strand: str
    gene_id: Optional[str] = None
    # minimap2 gap-compressed divergence (de tag); None for miniprot hits
    de: Optional[float] = None


@dataclass
class Chain:
    """Represents a chain of alignment blocks."""
    last_qe: int
    last_r: int
    diag0: int
    q_intervals: list[tuple[int, int]]
    matches_sum: int
    alnlen_sum: int
    gene_ids: Set[str]
    # Sum of aligned query bp × (1 - de) over the chain's blocks, the bp behind
    # it, and the number of blocks without a de tag
    gc_ident_sum: float = 0.0
    gc_bp: int = 0
    n_no_de: int = 0


@dataclass
class TelomereResult:
    """Telomere detection result for a contig.

    Telomeres are repetitive sequences at chromosome ends. Their presence
    indicates assembly completeness - a contig with both telomeres represents
    a complete chromosome regardless of reference coverage.

    Attributes:
        has_5p_telomere: Telomere detected at 5' end
        has_3p_telomere: Telomere detected at 3' end
        telomere_5p_count: Longest telomere repeat run at 5' end (repeats)
        telomere_3p_count: Longest telomere repeat run at 3' end (repeats)
        telomere_5p_bp: Total bp of telomere repeat runs at 5' end
        telomere_3p_bp: Total bp of telomere repeat runs at 3' end
        telomere_5p_outward: The 5' telomere call rests mostly on runs that
            point out of the contig (the motif's reverse complement, as at
            the left end of a chromosome)
        telomere_3p_outward: The 3' telomere call rests mostly on runs of
            the motif itself, which point out of the contig at its right end
        telomere_5p_status, telomere_3p_status: ``present``,
            ``not_terminal`` (an outward array beginning further than
            --telomere-max-offset from the end), ``fold_back`` (an inward
            array at the end right behind an outward one: the assembly
            folded back at the telomere), ``wrong_strand`` (the array points
            into the contig) or ``absent``; ``present``, ``not_terminal``
            and ``fold_back`` are telomeres
    """
    has_5p_telomere: bool
    has_3p_telomere: bool
    telomere_5p_count: int
    telomere_3p_count: int
    telomere_5p_bp: int = 0
    telomere_3p_bp: int = 0
    telomere_5p_outward: bool = False
    telomere_3p_outward: bool = False
    telomere_5p_status: str = ""
    telomere_3p_status: str = ""


@dataclass
class ChainEvidenceResult:
    """Result container for chain evidence and segment parsing functions."""
    qlens_from_paf: Dict[str, int]
    qr_union_bp: Dict[Tuple[str, str], int]
    qr_matches: Dict[Tuple[str, str], int]
    qr_alnlen: Dict[Tuple[str, str], int]
    qr_gene_count: Dict[Tuple[str, str], int]
    contig_total: Dict[str, int]
    contig_refs: Dict[str, Set[str]]
    qr_score_topk: Dict[Tuple[str, str], float]
    qr_weight_all: Dict[Tuple[str, str], float]
    qr_nchains_kept: Dict[Tuple[str, str], int]
    best_ref: Dict[str, str]
    best_score: Dict[str, float]
    best_bp: Dict[str, int]
    second_ref: Dict[str, str]
    second_score: Dict[str, float]
    second_bp: Dict[str, int]
    chain_segments_rows: List[Tuple]
    # One tuple per kept chain: the 19 macro_blocks.tsv columns, then the
    # merged reference intervals of the chain's blocks and its merged query
    # intervals (both tuples of (start, end); not written to the TSV)
    macro_block_rows: List[Tuple]
    chain_summary_rows: List[Tuple]
    # Reference span coverage (extent-based, robust to divergence)
    qr_ref_span_bp: Dict[Tuple[str, str], int] = None  # (contig, ref_id) -> reference span bp
    # Identity of the highest-weight chain per (contig, ref_id): gap-compressed
    # (1 - de, weighted by aligned query bp) when every block carries a de tag
    # (minimap2 nucleotide mode), else matches / aln_len (miniprot)
    qr_best_chain_ident: Dict[Tuple[str, str], float] = None  # (contig, ref_id) -> identity
    # Identity over all kept chains per (contig, ref_id), measured the same way
    qr_ident: Dict[Tuple[str, str], float] = None
    # Gap-compressed identity (1 - de) per (contig, ref_id), weighted by aligned query bp over
    # all kept alignments; None when the PAF carries no de tags (e.g. miniprot)
    qr_gc_ident: Dict[Tuple[str, str], float] = None
    qr_gc_ident_bp: Dict[Tuple[str, str], int] = None  # aligned query bp behind qr_gc_ident
    # Reference coordinate ranges per (contig, ref_id) for scaffolding
    qr_ref_ranges: Dict[Tuple[str, str], Tuple[int, int]] = None  # (contig, ref_id) -> (ref_min, ref_max)
    # Collinearity score per (contig, ref_id) — fraction of aligned bp in reference order
    qr_collinearity: Dict[Tuple[str, str], float] = None  # (contig, ref_id) -> score [0.0, 1.0]
    # Blocks the collinearity score rests on (repeat-array copies left out)
    qr_collinearity_blocks: Dict[Tuple[str, str], int] = None


# ----------------------------
# Contig classification data structures
# ----------------------------
@dataclass
class ContigClassification:
    """Classification result for a single contig.

    Contains the classification category, confidence level, and supporting evidence
    for a query assembly contig.

    Classification categories:
    - chrom_assigned: Chromosome with reference assignment via synteny
    - chrom_unassigned: Chromosome-length without reference assignment
    - organelle_complete: Complete organelle genome (chrC or chrM) in one contig
    - organelle_partial: One of the contigs that together cover an organelle
      genome when no single contig does
    - organelle_fragment: Other organelle sequence
    - rDNA: Ribosomal DNA repeat unit
    - cobiont: Sequence from a co-occurring organism (symbiont, commensal, or other cobiont)
    - circular_element: Circular non-organelle/non-cobiont contig (extrachromosomal
      circular DNA candidate); circularity from the assembler, not part of a
      linear nuclear chromosome
    - haplotypic_duplication: Copy of a chromosome region carrying the other
      haplotype (contig and region together at about one chromosomal depth)
    - false_duplication: Copy of a chromosome region that the reads show to be
      the same sequence (assembly duplicate)
    - extra_copy: Copy of a chromosome region at full depth (segmental
      duplication, extra homeolog, collapsed repeat), or at haplotype depth
      beside a full-depth region
    - redundant: Copy of a chromosome region whose kind the evidence does not
      decide (no read depth, no depth over the region, or no single window
      of a chromosome contig holding it)
    - unplaced: Unique sequence with no chromosome placement

    During classification ``chrom_debris``, ``debris`` and ``unclassified``
    are interim classes; ``classification/copies.py:apply_copy_classes()``
    replaces them once read depth and the copy evidence are attached.

    Confidence levels (high/medium/low) are determined by:
    - Gene proportion: Fraction of reference genes aligned (for chromosomes)
    - GC deviation: Standard deviations from reference nuclear GC mean
    - Coverage: Alignment coverage fraction
    - Identity: Alignment identity
    - Protein hits: Number of miniprot alignments
    """
    original_name: str
    new_name: str
    classification: str  # see the class list above
    reversed: bool
    cobiont_taxid: Optional[int]  # NCBI taxonomy ID for cobionts
    cobiont_sci: Optional[str]  # Scientific name for cobionts
    assigned_ref_id: Optional[str]
    ref_gene_proportion: Optional[float]
    contig_len: int
    # Evidence strength fields (for classification confidence)
    gc_content: Optional[float] = None  # GC content (0.0-1.0)
    n_gaps: int = 0  # scaffold gaps (N runs >= sequence_utils.GAP_MIN_N) in the input sequence
    gap_bp: int = 0  # bp in those gaps
    gc_deviation: Optional[float] = None  # Deviation from reference mean in std devs
    synteny_score: Optional[float] = None  # Synteny evidence strength (0.0-1.0)
    cobiont_score: Optional[float] = None  # Cobiont evidence strength (0.0-1.0)
    cobiont_coverage: Optional[float] = None  # Cobiont alignment coverage (0.0-1.0)
    # Organelle alignment evidence (contigs assigned to chrC/chrM)
    organelle_ref_cov: Optional[float] = None  # Fraction of the organelle reference covered
    organelle_query_cov: Optional[float] = None  # Fraction of the contig aligned
    organelle_identity: Optional[float] = None
    organelle_len_ratio: Optional[float] = None  # Contig length / reference length
    # One unit cut from a tandem concatemer: (start, end, reverse), 0-based
    # half-open on the contig; written to the organelles FASTA instead of the
    # whole contig, which goes to the debris FASTA
    organelle_unit: Optional[Tuple[int, int, bool]] = None
    # How a complete or partial organelle is written: strand and rotation
    # (OrganelleLayout)
    organelle_layout: Optional["OrganelleLayout"] = None
    # Organelle reference matched best (chrC, chrC_A, ...) and the identity
    # margin over the next species' reference of the same organelle
    organelle_ref: Optional[str] = None
    organelle_ref_margin: Optional[float] = None
    # How a constructed organelle circle was built (--chrM-master-circle;
    # MasterCircle.summary()); the circle is written instead of the contig
    organelle_graph: Optional[str] = None
    classification_confidence: Optional[str] = None  # high/medium/low
    # Read depth fields (optional, from --reads analysis)
    depth_mean: Optional[float] = None
    depth_median: Optional[float] = None
    depth_std: Optional[float] = None
    depth_breadth_1x: Optional[float] = None
    depth_breadth_10x: Optional[float] = None
    # Chromosome-scale vs fragment classification
    ref_coverage: Optional[float] = None  # Fraction of reference chromosome spanned (0.0-1.0)
    is_chromosome_scale: Optional[bool] = None  # True if chromosome-scale, False if fragment
    # Evidence for is_chromosome_scale: "telomeres" (both ends), "length_ratio"
    # or "ref_span"; None when not chromosome-scale.
    chromosome_scale_basis: Optional[str] = None
    has_5p_telomere: Optional[bool] = None  # Telomere at 5' end
    has_3p_telomere: Optional[bool] = None  # Telomere at 3' end
    # Telomere call per end: present / not_terminal / fold_back / wrong_strand / absent
    telomere_5p_status: Optional[str] = None
    telomere_3p_status: Optional[str] = None
    # Query subgenome inference (when multiple contigs map to same ref)
    query_subgenome: Optional[str] = None  # "s1", "s2", etc. or None if not split
    query_subgenome_grp: Optional[int] = None  # Numeric cluster ID (1, 2, 3...)
    # How the set was decided on a split reference: "copy" (chromosome-scale copy),
    # "footprint" (the only set whose copies do not already cover the
    # fragment's reference region), "score" (nearest cluster score),
    # "extra_copy" (every set already covers the fragment's region; left
    # without a set; with --contig-sets: a copy of its own set covers it),
    # "contig_set" (the set given by --contig-sets), "no_contig_set" (in no
    # given set).  None when the reference is not split.
    subgenome_basis: Optional[str] = None
    # Label of the contig's set in --contig-sets (None: no sets, or in none).
    contig_set: Optional[str] = None
    # Copy of the assigned reference chromosome this chrom_assigned contig
    # belongs to (classifier.assign_ref_copies): contigs with the same value
    # tile the reference as pieces of one copy, contigs with different values
    # overlap on it.  None for all other classes.
    ref_copy: Optional[int] = None
    # Position along the reference (1 = leftmost) of a piece of a fission
    # copy (rearrangements.mark_fission_pieces): a copy whose pieces are
    # complete chromosomes, each with telomeres at both ends, that tile the
    # reference.  None for all other contigs.
    ref_piece: Optional[int] = None
    seq_identity_vs_ref: Optional[float] = None  # Sequence identity (0.0-1.0)
    # Collinearity score for assigned reference (fraction of aligned bp in reference order)
    collinearity_score: Optional[float] = None  # 0.0-1.0, None if no chains
    # Rearrangement hypothesis detection
    rearrangement_candidates: Optional[str] = None  # Comma-separated off-target chromosomes (e.g., "chr2A,chr5B")
    # Circularity + relative depth (orthogonal annotations; drive circular_element)
    is_circular: Optional[bool] = None  # Circular contig per assembler evidence; None if unknown
    depth_ratio: Optional[float] = None  # depth_median / single-copy depth (copy-number signal)
    # bp in 10 kb depth bins at >= 1.5x single-copy depth (analysis/copy_number.py):
    # copies assembled as one, or amplified sequence.  None without read depth.
    collapsed_bp: Optional[int] = None
    # Heterozygosity (analysis/heterozygosity.py): two-base sites per callable
    # base in the single-copy stretches sampled on this contig, and the bases
    # sampled.  None for contigs not sampled (only chrom_assigned contigs are).
    heterozygosity: Optional[float] = None
    het_callable_bp: Optional[int] = None
    # Own-assembly redundancy (detection/redundancy.py): the region of a
    # chromosome-length contig that best explains this contig, and the depth
    # of that region.  None for chromosome-length contigs and contigs with no
    # alignment.
    redundancy_target: Optional[str] = None  # target contig (new name)
    redundancy_region: Optional[str] = None  # "start-end" on the target (1-based)
    redundancy_cov: Optional[float] = None  # fraction of this contig in that region
    redundancy_identity: Optional[float] = None  # gap-compressed identity there
    target_depth_ratio: Optional[float] = None  # median depth of the region / single-copy depth
    # Pooled read support at the substitutions between the contig and its
    # region (redundancy.SiteSupport.as_text: allelic/error/ambiguous/low-depth
    # site counts) and the verdict it gives (allelic, error, or None).
    copy_sites: Optional[str] = None
    copy_verdict: Optional[str] = None
    # Why scaffolding kept this contig out of joins (own_assembly_copy,
    # chimeric_fragment, gap_ambiguous, no_gap_bracket,
    # out_of_reference_order, telomere_inward, beyond_telomere); None otherwise
    scaffold_exclusion: Optional[str] = None
    # Sister-assembly anchoring (multi-assembly second pass; None when not a candidate)
    sister_decision: Optional[str] = None  # assigned, reassigned, confirmed, conflict_keep_ref, no_call_*, no_vote
    sister_ref_id: Optional[str] = None  # Reference chromosome the agreeing sisters place the contig on
    sister_votes: Optional[str] = None  # "agreeing/voting" sister assemblies
    sister_identity: Optional[float] = None  # Median gap-compressed identity of the agreeing sisters


@dataclass
class RearrangementCall:
    """Structural rearrangement detected from macro_block patterns.

    Each instance represents one rearrangement event (translocation, inversion
    or fusion) with coordinates on both the query contig and the
    reference chromosome(s) involved.

    Attributes:
        contig: Query contig name (renamed).
        original_name: Original contig name before renaming.
        assigned_ref_id: Contig's primary assigned reference chromosome.
        rearrangement_type: One of 'reciprocal_translocation', 'translocation',
            'whole_arm_translocation', 'inversion', 'fusion'.
        partner_ref_id: Partner reference chromosome (translocations/fusions),
            or None for inversions.
        query_start: Start position on query contig.
        query_end: End position on query contig.
        ref_start: Start position on relevant reference chromosome.
        ref_end: End position on relevant reference chromosome.
        span_bp: Size of the rearranged region in bp.
        strand: '+' or '-' (meaningful for inversions).
        confidence: 'high', 'medium', or 'low'.
        evidence: Brief description of the supporting evidence.
        misassembly_mimic: Assembly artifact that could produce the same signature.
        junction_pos: Contig position of a fusion's junction (midway between
            its two sides); None for other types.
    """
    contig: str
    original_name: str
    assigned_ref_id: str
    rearrangement_type: str
    partner_ref_id: Optional[str]
    query_start: int
    query_end: int
    ref_start: int
    ref_end: int
    span_bp: int
    strand: str
    confidence: str
    evidence: str
    misassembly_mimic: str = ""
    junction_pos: Optional[int] = None


@dataclass
class CobiontHit:
    """Cobiont detection result for a contig."""
    taxid: int
    sci_name: str
    coverage: float  # Fraction of contig covered (0.0-1.0)
    score: int  # Centrifuger score


@dataclass
class CobiontHitExtended:
    """Cobiont hit with full taxonomic lineage.

    Extends CobiontHit with NCBI taxonomy hierarchy from TaxonKit.
    Used for phylogenetic breakdown visualizations (alluvial plots).
    """
    taxid: int
    sci_name: str
    coverage: float  # Fraction of contig covered (0.0-1.0)
    score: int  # Centrifuger score
    kingdom: Optional[str] = None
    phylum: Optional[str] = None
    tax_class: Optional[str] = None  # 'class' is a reserved keyword
    order: Optional[str] = None
    family: Optional[str] = None
    genus: Optional[str] = None
    species: Optional[str] = None


@dataclass(frozen=True)
class OrganelleUnit:
    """One unit cut from a tandem concatemer (0-based half-open on the
    contig; ``reverse`` when the unit reads on the contig's minus strand)."""
    start: int
    end: int
    reverse: bool
    ref_coverage: float
    query_coverage: float
    identity: float


@dataclass
class OrganelleLayout:
    """How an organelle contig (or its unit) is written.

    The sequence (the unit when one was cut or trimmed, else the contig) is
    read on the contig's minus strand when ``reverse`` and rotated so that
    the written sequence starts at offset ``origin`` of that oriented
    sequence (0 for a linear contig).  ``circle``: the sequence is a whole
    circle (rotation applies).  ``basis``: ``refseq`` (plastome start and
    strand from its own inverted repeats and psbA), ``reference`` (the
    reference's strand and start) or ``assembled``.  ``ssc_status``: for
    plastid circles, ``as_reference``, ``opposite_to_reference`` (the other
    isomer; the sequence is not changed) or ``no_inverted_repeats``; empty
    otherwise.
    """
    reverse: bool
    origin: int = 0
    circle: bool = False
    basis: str = "reference"
    ssc_status: str = ""


@dataclass
class OrganelleHit:
    """Organelle detection result for a contig.

    ``status`` is ``complete`` (one contig holds the organelle genome),
    ``partial`` (member of the set of contigs that together cover it) or
    ``debris``.
    """
    organelle_type: str  # "chrC" or "chrM"
    coverage: float  # Fraction of the contig covered by alignments (0.0-1.0)
    identity: float  # Alignment identity (0.0-1.0)
    length_ratio: float  # Contig length / reference length
    ref_coverage: float = 0.0  # Fraction of the reference covered by this contig
    status: str = "debris"
    # One unit cut from a tandem concatemer
    unit: Optional[OrganelleUnit] = None
    # Organelle reference this contig matches best (chrC, or chrC_A for a
    # species-tagged reference) and its identity margin over the next
    # species' reference of the same organelle (None with one reference)
    ref_name: str = ""
    ref_margin: Optional[float] = None
    # How the contig is written to the organelles FASTA (set for every hit)
    layout: Optional[OrganelleLayout] = None

    def __post_init__(self) -> None:
        if not self.ref_name:
            self.ref_name = self.organelle_type

    @property
    def is_complete(self) -> bool:
        return self.status == "complete"


@dataclass
class OrganelleCalls:
    """Per-assembly organelle calls from ``detect_organelles()``.

    ``partial`` maps an organelle to the contigs that together cover it when no
    single contig passes (in selection order); ``set_ref_coverage`` holds their
    combined reference coverage.  ``debris`` holds every other contig assigned
    to an organelle.
    """
    chrC_contig: Optional[str] = None
    chrM_contig: Optional[str] = None
    partial: Dict[str, List[str]] = field(default_factory=dict)
    set_ref_coverage: Dict[str, float] = field(default_factory=dict)
    debris: Set[str] = field(default_factory=set)
    hits: Dict[str, "OrganelleHit"] = field(default_factory=dict)
    # Complete candidates set aside because they belong to another genome
    # than the one holding most of the organelle sequence in the assembly
    other_genomes: Dict[str, List[str]] = field(default_factory=dict)
    # Organelle -> reference of the complete contig or partial set (chrC_A...)
    ref_name: Dict[str, str] = field(default_factory=dict)
    # When candidates come from more than one genome: every complete
    # candidate in ranking order, and the genome group of each candidate and
    # assigned contig (for the read-depth re-pick after depth analysis)
    complete_candidates: Dict[str, List[str]] = field(default_factory=dict)
    genome_groups: Dict[str, Dict[str, int]] = field(default_factory=dict)
    # Organelle -> its constructed circle (organelle_graph.MasterCircle),
    # written in place of the complete contig it is attached to
    circles: Dict[str, "MasterCircle"] = field(default_factory=dict)

    def organelle_contigs(self) -> Set[str]:
        """Every contig with an organelle call (complete, partial or debris)."""
        out = {c for c in (self.chrC_contig, self.chrM_contig) if c}
        for members in self.partial.values():
            out.update(members)
        return out | self.debris


@dataclass
class RdnaHit:
    """rDNA detection result for a contig."""
    coverage: float  # Fraction of contig covered by rDNA alignments (0.0-1.0)
    identity: float  # Alignment identity (0.0-1.0)


@dataclass
class DebrisHit:
    """Debris detection result for a contig."""
    coverage: float  # Fraction of contig covered by alignments (0.0-1.0)
    identity: float  # Alignment identity (0.0-1.0)
    protein_hits: int  # Number of protein hits
    source: str  # "chromosome" or "reference" indicating detection source


@dataclass
class BlastHitSummary:
    """Aggregated BLAST hits for a contig."""
    contig_name: str
    total_coverage: float
    best_hit_subject: str
    best_hit_taxid: Optional[int]
    best_hit_evalue: float
    total_aligned_bp: int


@dataclass
class RdnaSubFeature:
    """A sub-feature within a 45S rDNA repeat unit.

    Attributes:
        name: Feature name (e.g., "18S", "ITS1", "5.8S", "ITS2", "28S")
        start: Start position (0-based) relative to consensus
        end: End position (0-based, exclusive) relative to consensus
    """
    name: str
    start: int
    end: int


@dataclass
class RdnaSubFeatureLocus:
    """A sub-feature with coordinates mapped to a specific contig locus.

    Attributes:
        name: Feature name (e.g., "18S_rRNA", "ITS1", "5.8S_rRNA", "ITS2", "28S_rRNA")
        start: Start position on contig (0-based)
        end: End position on contig (0-based, exclusive)
    """
    name: str
    start: int
    end: int


@dataclass
class RdnaConsensus:
    """Consensus 45S rDNA repeat unit derived from the query assembly.

    Attributes:
        sequence: The consensus/exemplar DNA sequence
        length: Length of the consensus sequence
        n_copies_extracted: Number of individual 45S copies extracted
        n_copies_clustered: Number of copies in the largest cluster, among
            the copies clustered (an even sample of at most
            rdna_consensus.MAX_CLUSTER_COPIES when more were extracted)
        method: Method used to derive consensus ("cdhit+mafft", "cdhit_rep", "blast_central")
        sub_features: List of annotated sub-features (18S, ITS1, 5.8S, ITS2, 28S)
        source_contig: Contig from which the exemplar was extracted (if applicable)
        repeat_period: Tandem repeat period (bp) detected by self-alignment
    """
    sequence: str
    length: int
    n_copies_extracted: int
    n_copies_clustered: int
    method: str
    sub_features: List[RdnaSubFeature]
    source_contig: Optional[str] = None
    repeat_period: Optional[int] = None


@dataclass
class RdnaLocus:
    """An rDNA locus annotation on a contig.

    Represents a single rDNA hit found by BLASTing the consensus 45S
    against all assembly contigs.

    Attributes:
        contig: Contig name
        start: Start position on contig (0-based)
        end: End position on contig (0-based, exclusive)
        strand: "+" or "-"
        identity: Alignment identity to consensus (0.0-1.0)
        consensus_coverage: Fraction of consensus covered (0.0-1.0)
        copy_type: "full", "partial", or "fragment"
        sub_feature_loci: List of sub-features with mapped contig coordinates
        array_id: ID of the 45S rDNA array this locus belongs to, or None
    """
    contig: str
    start: int
    end: int
    strand: str
    identity: float
    consensus_coverage: float
    copy_type: str
    sub_feature_loci: List[RdnaSubFeatureLocus]
    array_id: Optional[str] = None

    @property
    def is_nor_candidate(self) -> bool:
        """Backward-compatible property: True if part of an rDNA array."""
        return self.array_id is not None

    @property
    def sub_features(self) -> List[str]:
        """Return list of sub-feature names for backward compatibility."""
        return [sf.name for sf in self.sub_feature_loci]


@dataclass
class RdnaArray:
    """A tandem 45S rDNA repeat array on a contig.

    Represents a cluster of tandem rDNA loci detected by proximity-based
    clustering. Arrays are first-class objects used for GFF3 annotation
    (as repeat_region parent features) and summary reporting.

    Attributes:
        array_id: Unique identifier (e.g., "array_1", "array_2")
        contig: Contig name
        start: Start position on contig (0-based, first locus start)
        end: End position on contig (0-based exclusive, last locus end)
        strand: Majority strand of constituent loci
        loci: Constituent loci, sorted by start position
        n_total: Total number of loci in array
        n_full: Number of full-length copies (copy_type == "full")
        n_partial: Number of partial copies
        n_fragment: Number of fragment copies
        identity_median: Median identity of constituent loci
        identity_min: Minimum identity
        identity_max: Maximum identity
    """
    array_id: str
    contig: str
    start: int
    end: int
    strand: str
    loci: List[RdnaLocus]
    n_total: int
    n_full: int
    n_partial: int
    n_fragment: int
    identity_median: float
    identity_min: float
    identity_max: float

    @property
    def span(self) -> int:
        return self.end - self.start


@dataclass
class CompleasmResult:
    """BUSCO completeness assessment from compleasm.

    Percentages are stored as parsed from compleasm's output rather than
    derived from counts, to preserve compleasm's own rounding.
    """
    lineage: str
    n_total: int          # N (total BUSCOs in lineage)
    n_single: int         # S count
    n_duplicated: int     # D count
    n_fragmented: int     # F count
    n_interspersed: int   # I count
    n_missing: int        # M count
    pct_single: float
    pct_duplicated: float
    pct_fragmented: float
    pct_interspersed: float
    pct_missing: float
    summary_path: Path
    full_table_path: Optional[Path] = None
    translated_protein_path: Optional[Path] = None
    # The executable of the run and a library with its lineage's cutoffs
    # (copied beside the run), which re-selecting hits on a subset of its
    # contigs (compleasm analyze) uses
    compleasm_exe: Optional[str] = None
    library_path: Optional[str] = None
    # A subset's result taken from the run's table rather than chosen again
    # from its own contigs' hits (BUSCOs whose best copy lies elsewhere count
    # as missing)
    from_run_table: bool = False

    def summary_line(self) -> str:
        """One-line summary string for logging (e.g. 'S:85.3% D:7.0% F:3.9% M:3.1%')."""
        return (
            f"S:{self.pct_single:.1f}% D:{self.pct_duplicated:.1f}% "
            f"F:{self.pct_fragmented:.1f}% M:{self.pct_missing:.1f}%"
        )

    def tsv_fields(self) -> list[str]:
        """Return [N, S%, D%, F%, I%, M%] as formatted strings for TSV output."""
        def _fmt(val: float) -> str:
            return f"{val:.2f}"
        return [
            str(self.n_total),
            _fmt(self.pct_single),
            _fmt(self.pct_duplicated),
            _fmt(self.pct_fragmented),
            _fmt(self.pct_interspersed),
            _fmt(self.pct_missing),
        ]


@dataclass
class PhylogenyResult:
    """Outputs from the cross-assembly species-tree pipeline."""
    supermatrix_fasta: Path
    treefile: Path
    leaf_order: List[str]
    n_genes_used: int
    n_columns: int
    outgroup: Optional[str] = None  # The taxon label used to root, or None for unrooted
    iqtree_prefix: Optional[Path] = None
    dropped_leaves: List[Tuple[str, float]] = field(default_factory=list)


@dataclass
class OutgroupAssembly:
    """A query assembly designated phylogeny-only via ``--phylo-outgroup-only``.

    Such an assembly runs a minimal pipeline — compleasm only — and never
    enters the ``results`` list that drives comparison TSVs, pairwise synteny,
    and the HTML report.  It contributes leaves to the species tree (and roots
    it) but produces no per-assembly outputs besides its compleasm directory.
    """
    assembly_name: str
    assembly_path: Path
    compleasm: Optional[CompleasmResult] = None


@dataclass
class DepthStats:
    """Read depth statistics for a contig.

    Computed from mosdepth output across window bins.

    Attributes:
        mean_depth: Mean read depth across the contig
        median_depth: Median read depth across the contig
        std_depth: Standard deviation of read depth
        min_depth: Minimum depth in any window
        max_depth: Maximum depth in any window
        breadth_1x: Fraction of bases with >= 1x coverage (0.0-1.0)
        breadth_10x: Fraction of bases with >= 10x coverage (0.0-1.0)
    """
    mean_depth: float
    median_depth: float
    std_depth: float
    min_depth: float
    max_depth: float
    breadth_1x: float
    breadth_10x: float


# ----------------------------
# Multi-assembly comparison
# ----------------------------
@dataclass
class ChromRefSummary:
    """Per-reference-chromosome summary for one assembly.

    ``n_contigs`` and the quality fields count chrom_assigned contigs only
    (the Overview pill heatmap uses these as a copy-number / identity signal).
    ``n_fragment``, ``n_copies`` and ``state`` describe how the
    chromosome is assembled, for the contiguity view.
    """
    ref_id: str
    ref_length: int
    n_contigs: int
    total_assigned_bp: int
    best_ref_coverage: Optional[float]
    is_chromosome_scale: bool
    has_both_telomeres: bool
    mean_identity: Optional[float]
    # Contiguity accounting (chrom_assigned + chrom_fragment)
    n_fragment: int = 0    # chrom_fragment contigs
    n_copies: int = 0      # copies among the chrom_assigned contigs (ref_copy values)
    state: str = "absent"  # see comparison.CHROM_STATE_LEVELS
    n_gaps: int = 0        # scaffold gaps in its chrom_assigned contigs
    # copies with >= copy_number.COLLAPSED_COPY_FRAC of their length at >= 1.5x
    # single-copy depth: each holds two or more copies of the chromosome
    n_collapsed: int = 0


@dataclass
class AssemblyResult:
    """Summary metrics from one assembly's analysis."""
    # Identity
    assembly_name: str
    assembly_path: Path
    outprefix: Path

    # Contiguity
    total_contigs: int
    total_bp: int
    n50: int
    l50: int
    largest_contig: int

    # Classification counts/bp
    classification_counts: Dict[str, int]
    classification_bp: Dict[str, int]

    # Chromosome completeness
    n_chrom_assigned: int
    n_chrom_unassigned: int
    n_chromosome_scale: int
    n_with_both_telomeres: int
    n_with_any_telomere: int
    mean_ref_coverage: Optional[float]
    n_chimeric: int

    # Quality (chrom_assigned contigs)
    mean_identity: Optional[float]
    # Aligned-bp-weighted identity of the chrom_assigned contigs:
    #   sum(seq_identity_vs_ref * best_ref_union_bp) / sum(contig_len)
    # Unmapped query bp contribute 0 to the numerator.  None in protein mode,
    # where best_ref_union_bp is coding-exon bp and the ratio collapses to gene
    # density rather than alignment quality.
    weighted_identity: Optional[float]
    # Identity-weighted reference coverage, the --assembly-sort-order identity
    # key: per nuclear reference chromosome, the best copy's min(1, summed
    # ref_coverage of its pieces) x their coverage-weighted identity, averaged
    # over chromosomes weighted by length (missing chromosomes count 0; a sex
    # chromosome with no contig is left out when the assembly holds another).  None in protein mode; the sort
    # falls back to mean_identity.
    ref_coverage_identity: Optional[float]
    mean_collinearity: Optional[float]
    mean_gc_deviation: Optional[float]

    # Cobionts
    n_cobionts: int
    total_cobiont_bp: int
    n_unique_cobiont_species: int

    # rDNA: rDNA contigs and their summed length; the arrays of the consensus
    # step and their summed span on chromosome contigs (chrom_assigned,
    # chrom_fragment) and on all others (None when the step did not run)
    n_rdna_contigs: int
    rdna_contig_bp: int
    n_rdna_arrays: int
    rdna_chr_bp: Optional[int]
    rdna_other_bp: Optional[int]

    # Organelles: "yes" (one contig), "partial" (organelle_partial set) or "no"
    chrC_found: str
    chrM_found: str

    # Read depth (optional)
    mean_chrom_depth: Optional[float]

    # Per-reference-chromosome detail
    chrom_ref_coverage: Dict[str, ChromRefSummary]

    # Full classifications list (for per-contig comparisons in Rmd)
    classifications: List[ContigClassification]

    # Output file paths (for Rmd template)
    summary_tsv: Path
    segments_tsv: Path
    evidence_tsv: Path
    macro_blocks_tsv: Path
    cobionts_tsv: Optional[Path] = None
    # Heterozygous sites per callable base in single-copy chromosome windows
    heterozygosity: Optional[float] = None
    rdna_annotations_tsv: Optional[Path] = None
    rdna_arrays_tsv: Optional[Path] = None
    agp_tsv: Optional[Path] = None

    # Oriented chromosome FASTA used for pairwise synteny: chrs.scaffolds
    # when --scaffold produced scaffolds, else chrs.
    chrs_fasta: Optional[Path] = None

    # Per-subgenome splits of chrs_fasta (polyploid references)
    per_subgenome_chrs: Dict[str, Path] = field(default_factory=dict)

    # Compleasm (BUSCO) completeness results.  ``compleasm_full`` is the
    # primary source (compleasm runs once on the full assembly); chrs
    # (chromosome-length contigs: chrom_assigned, chrom_unassigned) and
    # non_chrs (all other contigs) are derived by joining the full-table with
    # ContigClassification
    # so the per-subset views in the assembly report and comparison TSV stay
    # consistent with the underlying compleasm output.
    compleasm_full: Optional['CompleasmResult'] = None
    compleasm_chrs: Optional['CompleasmResult'] = None
    compleasm_non_chrs: Optional['CompleasmResult'] = None

    # Rearrangement calls
    rearrangements: List['RearrangementCall'] = field(default_factory=list)
    rearrangements_tsv: Optional[Path] = None
    # mosdepth window depths of the reads aligned to this assembly
    # (read_depth/depth.regions.bed.gz); None without read depth.
    depth_regions_bed: Optional[Path] = None
    # Scaffold gaps (N runs) in the input sequences, and N50/L50 of the
    # gap-free pieces (equal to n50/l50 when the input has no gaps).
    n_gaps: int = 0
    gap_bp: int = 0
    contig_n50: int = 0
    contig_l50: int = 0
    # Read depth of one copy (analysis/copy_number.py:single_copy_depth) and the
    # chromosome-set bp (chrom_assigned + chrom_fragment) at >= 1.5x that depth.
    # None without read depth.
    single_copy_depth: Optional[float] = None
    collapsed_bp: Optional[int] = None

    # Organelle contigs (1 when complete, the set size when partial) and the
    # fraction of the organelle reference they cover
    chrC_n_contigs: int = 0
    chrM_n_contigs: int = 0
    chrC_ref_cov: Optional[float] = None
    chrM_ref_cov: Optional[float] = None
    # Reference of the chrC/chrM call (chrC_A... with species references)
    chrC_ref_name: Optional[str] = None
    chrM_ref_name: Optional[str] = None
