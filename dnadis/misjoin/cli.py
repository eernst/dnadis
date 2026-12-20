"""Command line for ``dnadis misjoin {identify,break}``."""
from __future__ import annotations

import argparse
from pathlib import Path
from typing import Dict, List, Optional, Set, Tuple

from dnadis.misjoin import breaker
from dnadis.misjoin import identify as idf
from dnadis.misjoin import sisters as sis
from dnadis.utils.logging_config import get_logger, setup_logging

logger = get_logger("misjoin")


def _name_path_pairs(values: Optional[List[str]], what: str) -> Dict[str, Path]:
    out: Dict[str, Path] = {}
    for v in values or []:
        if "=" not in v:
            raise SystemExit(f"--{what} expects NAME=PATH, got {v!r}")
        name, path = v.split("=", 1)
        if name in out and out[name] != Path(path):
            # one BAM or AGP per assembly: merge Hi-C BAMs before the run
            raise SystemExit(f"--{what} gives {name} twice ({out[name]}, {path}); give one "
                             f"file per assembly")
        out[name] = Path(path)
    return out


def _fofn_paths(fofn: Optional[Path]) -> Dict[str, Path]:
    if fofn is None:
        return {}
    from dnadis.utils.multi_assembly import parse_fofn

    return {name: Path(path) for path, name, _ in parse_fofn(fofn)}


def _telomere_motif(given: Optional[str], results_dir: Path) -> str:
    """--telomere-motif as given ('' skips the check), else the repeat unit the
    dnadis run recorded for its reference, else the default."""
    from dnadis.detection.telomere import (
        DEFAULT_TELOMERE_MOTIF, canonical_motif, recorded_motif,
    )
    if given is not None and not given:
        return ""
    unit = given if given is not None else recorded_motif(results_dir)
    if unit is None:
        return DEFAULT_TELOMERE_MOTIF
    try:
        return canonical_motif(unit)
    except ValueError as e:
        source = "--telomere-motif" if given is not None else "recorded telomere unit"
        raise SystemExit(f"[error] {source}: {e}")


def _identify_parser(sub) -> None:
    p = sub.add_parser(
        "identify",
        help="find contigs that switch reference chromosome, and call misjoins",
        description=(
            "Find junctions where a contig switches from one reference chromosome to "
            "another, or from one copy of a chromosome to another (a reference stretch "
            "that occurs twice along the contig), from its macro blocks, test each against the other assemblies in the "
            "results folder (sisters) and, optionally, against reads, and write one "
            "row per candidate break to <assembly>.misjoins.tsv."
        ),
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    p.add_argument("results_dir", type=Path, help="dnadis output folder (-o of the run)")
    p.add_argument("-a", "--assembly", action="append", default=None,
                   help="assembly to examine (repeatable; default: every assembly in the folder)")
    p.add_argument("--out-dir", type=Path, default=None,
                   help="write <assembly>.misjoins.tsv here (default: each assembly's folder)")
    p.add_argument("--work-dir", type=Path, default=None,
                   help="alignment cache (default: RESULTS_DIR/misjoin_work)")
    p.add_argument("--fasta", action="append", metavar="NAME=PATH",
                   help="input FASTA of an assembly (default: read from its class FASTAs)")
    p.add_argument("--fofn", type=Path, default=None,
                   help="the run's FOFN, for every assembly's input FASTA")
    add_sister_source_arguments(p)
    p.add_argument("--no-sisters", action="store_true", help="reference evidence only")
    p.add_argument("--bam", action="append", metavar="NAME=PATH",
                   help="reads aligned to an assembly's input contigs (indexed BAM/CRAM); "
                        "without it, the alignment the dnadis run kept (--keep-depth-bam) "
                        "in the assembly's results folder is used: the per-haplotype one "
                        "when the run made one (both haplotypes in one FASTA), else the "
                        "depth alignment")
    p.add_argument("--no-bam-discovery", action="store_true",
                   help="use reads only from --bam, not the alignments kept in the results folder")
    p.add_argument("--cram-reference", type=Path, default=None, help="reference FASTA for CRAM input")
    p.add_argument("-t", "--threads", type=int, default=8)
    p.add_argument("--jobs", type=int, default=1,
                   help="sister alignments run at once (threads are shared among them)")

    add_hic_input_arguments(p)
    add_identify_parameter_arguments(p)
    p.add_argument("-v", "--verbose", action="store_true")


HIC_INPUT_DESTS = ("hic", "hic_agp", "assembly_agp", "assembly_agp_baseline")


def add_hic_input_arguments(p) -> None:
    """``--hic``, ``--hic-agp``, ``--assembly-agp`` and
    ``--assembly-agp-baseline`` (NAME=PATH, repeatable), in ``misjoin
    identify`` and ``dnadis assess``."""
    g = p.add_argument_group(
        "Hi-C and AGP evidence",
        "A Hi-C BAM (bwa mem -5SP, duplicates marked, sorted or grouped by read name) "
        "tests every junction and every join of the assembly AGP; the assembly AGP "
        "gives the joins its scaffolder made (tested like scaffold gaps), and against "
        "a baseline AGP the curator's own joins (never broken) and breaks.")
    g.add_argument("--hic", action="append", default=[], metavar="NAME=BAM",
                   help="Hi-C read pairs of assembly NAME, aligned to its input sequences "
                        "or to the components of --hic-agp / --assembly-agp")
    g.add_argument("--hic-agp", action="append", default=[], metavar="NAME=AGP",
                   help="AGP from the sequences the Hi-C BAM is aligned to (e.g. contigs) "
                        "to NAME's input sequences, when --assembly-agp does not reach them")
    g.add_argument("--assembly-agp", action="append", default=[], metavar="NAME=AGP",
                   help="AGP of NAME's input sequences (e.g. scaffolds_final.agp of YaHS, "
                        "or the AGP of a curated assembly); its joins are tested and may "
                        "be broken like scaffold gaps")
    g.add_argument("--assembly-agp-baseline", action="append", default=[], metavar="NAME=AGP",
                   help="AGP of the scaffolds before curation; joins of --assembly-agp "
                        "not in it are curator joins (kept), and its joins not in "
                        "--assembly-agp curator breaks (reported)")


def hic_inputs_from_args(args, names) -> Dict[str, "mh.HicInputs"]:
    """Per assembly, the Hi-C BAM and AGPs given; exits on a name not among
    *names* or a file that does not exist."""
    from dnadis.misjoin import hic as mh

    out: Dict[str, mh.HicInputs] = {}
    for dest, field_ in zip(HIC_INPUT_DESTS, ("bam", "hic_agp", "agp", "baseline")):
        flag = "--" + dest.replace("_", "-")
        for name, path in _name_path_pairs(getattr(args, dest, None), flag[2:]).items():
            if name not in names:
                raise SystemExit(f"[error] {flag} {name}=...: no assembly {name} "
                                 f"(assemblies: {', '.join(sorted(names))})")
            if not path.exists():
                raise SystemExit(f"[error] {flag} {name}={path}: no such file")
            setattr(out.setdefault(name, mh.HicInputs()), field_, path)
    for name, h in out.items():
        if h.bam is None and h.agp is None:
            raise SystemExit(f"[error] {name}: --hic-agp / --assembly-agp-baseline need "
                             "--hic or --assembly-agp")
    return out


def sister_results_assemblies(folders, flag: str = "--sister-results"):
    """``(folder, assemblies)`` for each folder named by *flag*; exits when one
    holds no dnadis assembly outputs, since its sisters would be missing from
    every call without notice."""
    out = []
    for folder in folders:
        if not Path(folder).is_dir():
            raise SystemExit(f"[error] {flag} {folder}: no such folder")
        found = sis.discover_assemblies(folder)
        if not found:
            raise SystemExit(f"[error] {flag} {folder}: no dnadis assembly outputs there")
        out.append((folder, found))
    return out


def add_sister_source_arguments(p, prefix: str = "") -> None:
    """Options naming sister assemblies beyond the run's own (``prefix``: e.g.
    ``misjoin-`` in ``dnadis assess``)."""
    k = prefix.replace("-", "_")
    p.add_argument(f"--{prefix}sister-results", dest=f"{k}sister_results", type=Path,
                   action="append", default=[],
                   help="another dnadis output folder whose assemblies serve as sisters (repeatable)")
    p.add_argument(f"--{prefix}exclude-sister", dest=f"{k}exclude_sister", action="append",
                   default=[],
                   help="assembly not to use as a sister (repeatable), e.g. one built from "
                        "the same contigs")
    p.add_argument(f"--{prefix}derived", dest=f"{k}derived", action="append", default=[],
                   metavar="NAME=OF",
                   help="NAME was built from OF's contigs (e.g. scaffolds of them), or OF from "
                        "NAME's; neither is a sister of the other (repeatable)")
    p.add_argument(f"--{prefix}same-run-sisters", dest=f"{k}same_run_sisters",
                   action="store_true",
                   help="use the primary and haplotype contigs of one hifiasm run (FASTA paths, "
                        "or names where an assembly has no path, that differ only in the "
                        ".hap1/.hap2/.p_ctg suffix) as sisters of each other")


def add_identify_parameter_arguments(p, prefix: str = "", telomere_motif: bool = True) -> None:
    """The junction, sister, telomere, read and precaution parameters of
    ``identify()`` (``prefix``: e.g. ``misjoin-`` in ``dnadis assess``, which
    takes the telomere unit from the reference, ``telomere_motif=False``)."""

    def o(name: str) -> str:
        return f"--{prefix}{name}"

    def k(dest: str) -> str:
        return prefix.replace("-", "_") + dest

    def t(title: str) -> str:
        return f"misjoin calls: {title}" if prefix else title

    d = idf.IdentifyParams()
    s = d.sisters
    r = d.reads
    g = p.add_argument_group(t("junctions"))
    g.add_argument(o("min-block-bp"), dest=k("min_block_bp"), type=int, default=d.min_block_bp,
                   help="ignore macro blocks with less aligned sequence")
    g.add_argument(o("min-side-bp"), dest=k("min_side_bp"), type=int, default=d.min_side_bp,
                   help="aligned bp a reference chromosome needs on one side of a junction")
    g.add_argument(o("min-copy-repeat-bp"), dest=k("min_copy_repeat_bp"), type=int, default=d.min_copy_repeat_bp,
                   help="a contig switches from one copy of a chromosome to another where the "
                        "reference runs back by this much and both sides share this much "
                        "reference, over half the shared stretch or more (0: no copy switches)")
    g.add_argument(o("min-copy-side-bp"), dest=k("min_copy_side_bp"), type=int, default=d.min_copy_side_bp,
                   help="aligned bp each side of a copy switch needs")
    g = p.add_argument_group(t("sister evidence"))
    g.add_argument(o("flank"), dest=k("flank"), type=int, default=s.flank,
                   help="bp of each side aligned to the sisters")
    g.add_argument(o("min-identity"), dest=k("min_identity"), type=float, default=s.min_identity,
                   help="minimum gap-compressed identity of a sister hit")
    g.add_argument(o("same-genotype-identity"), dest=k("same_genotype_identity"), type=float, default=s.same_genotype_identity,
                   help="a carrier this identical is the same genotype and does not count")
    g.add_argument(o("close-identity-delta"), dest=k("close_identity_delta"), type=float, default=s.close_identity_delta,
                   help="sisters within this chain identity of the closest one bound the "
                        "switch; chains of the others count only up to it")
    g.add_argument(o("min-extend"), dest=k("min_extend"), type=int, default=s.min_extend,
                   help="sister sequence beyond the junction needed to contradict it")
    g.add_argument(o("min-contradict"), dest=k("min_contradict"), type=int, default=d.min_contradict,
                   help="contradicting sister units needed to call a misjoin")
    g.add_argument(o("repeat-min-copies"), dest=k("repeat_min_copies"), type=int, default=d.repeat_min_copies,
                   help="copies per sister that make the segment between the sides a repeat")
    g.add_argument(o("min-chrom-frac"), dest=k("min_chrom_frac"), type=float, default=s.min_chrom_frac,
                   help="fraction of each junction chromosome a sister unit's chromosome "
                        "contigs must hold (assigned length or macro-block reference span) "
                        "for the unit to count")
    g.add_argument(o("min-genotype-carriers"), dest=k("min_genotype_carriers"), type=int, default=d.min_genotype_carriers,
                   help="same-genotype carriers (with no same-genotype contradiction) that "
                        "make a join genotype_specific instead of a misjoin; a same-genotype "
                        "unit continuing past one flank only, whose other side stops short "
                        "of the other sisters' chains, does not contradict")
    g.add_argument(o("min-side-density"), dest=k("min_side_density"), type=float, default=d.min_side_density,
                   help="a junction whose two sides are both aligned over less than this "
                        "fraction of their extent is reviewed, not broken")
    g.add_argument(o("no-ref-span-gate"), dest=k("ref_span_gate"), action="store_false",
                   help="do not flag junction sides whose reference footprint is less than "
                        "half their contig span or aligned bp (repeat copies piled onto one "
                        "locus); by default they are flagged piled_side and not broken "
                        "without reads, except at a scaffold gap")
    g.add_argument(o("max-insert-bp"), dest=k("max_insert_bp"), type=int, default=d.max_insert_bp,
                   help="a shorter run between two runs of one chromosome is an insertion, "
                        "not a misjoin; between two copies of a chromosome it is dropped "
                        "and the copy switch spans it")
    g = p.add_argument_group(t("telomeres"))
    if telomere_motif:
        g.add_argument(o("telomere-motif"), dest=k("telomere_motif"), default=None,
                       help="telomere repeat unit, any rotation or strand ('' to skip the "
                            "telomere check) [the unit the dnadis run used, else "
                            f"{d.telomere_motif}]")
    g.add_argument(o("telomere-min-bp"), dest=k("telomere_min_bp"), type=int, default=d.telomere_min_bp,
                   help="bp of telomere repeat runs that mark a chromosome end at a break")
    g.add_argument(o("telomere-window"), dest=k("telomere_window"), type=int, default=d.telomere_window,
                   help="distance from the break interval searched for telomere arrays")
    g = p.add_argument_group(t("read evidence"))
    g.add_argument(o("min-mapq"), dest=k("min_mapq"), type=int, default=r.min_mapq)
    g.add_argument(o("min-clip"), dest=k("min_clip"), type=int, default=r.min_clip)
    g.add_argument(o("min-split"), dest=k("min_split"), type=int, default=r.min_split,
                   help="split reads that confirm a break")
    g.add_argument(o("min-split-share"), dest=k("min_split_share"), type=float, default=r.min_split_share,
                   help="share of the reads at a split-read cluster that must end there "
                        "(the rest run through its position)")
    g.add_argument(o("min-spanning"), dest=k("min_spanning"), type=int, default=r.min_spanning,
                   help="spanning reads that refute a break")
    g.add_argument(o("rejoin-max-gap"), dest=k("rejoin_max_gap"), type=int, default=r.rejoin_max_gap,
                   help="a clipped read that rejoins the contig collinearly within this many "
                        "bp (an insertion or deletion in the read) runs through; kept below "
                        "--min-side-bp")
    g.add_argument(o("read-partner-max-ref-dist"), dest=k("read_partner_max_ref_dist"), type=int, default=d.read_partner_max_ref_dist,
                   help="a junction without uniquely placed reads (sequence shared by two "
                        "contigs) is kept when its reads at any MAPQ run through it and another "
                        "contig's junction, the same join or its reciprocal product with "
                        "junction positions within this distance on the reference, is kept by "
                        "its own reads")
    g.add_argument(o("no-read-partners"), dest=k("read_partners"), action="store_false",
                   help="do not take read verdicts from the same join or its reciprocal "
                        "product on other contigs")
    g = p.add_argument_group(
        t("precaution"),
        "A break that rests on sister assemblies alone is medium confidence at most, "
        "with a flag saying what the reads showed; it becomes high only when no read "
        "crosses the join where crossing reads would be expected.")
    g.add_argument(o("break-scaffold-gaps"), dest=k("break_scaffold_gaps"), action="store_true",
                   help="call breaks at scaffold gaps (joins the scaffolder made) on sister "
                        "evidence alone, medium confidence at most since reads do not test "
                        "them (misjoin break applies them with --min-confidence medium); by "
                        "default such a gap is reviewed, and broken (high) only when Hi-C "
                        "contradicts it too and it is not a curator join (--assembly-agp-baseline)")
    g.add_argument(o("keep-scaffold-gaps"), dest=k("keep_scaffold_gaps"), action="store_true",
                   help="never break at a scaffold gap, even when sisters and Hi-C both "
                        "contradict it (those are reviewed, flag hic_contradicts)")
    g.add_argument(o("low-mapq-hold"), dest=k("low_mapq_hold"), type=int, default=d.low_mapq_hold,
                   help="reads at MAPQ >= 1 crossing a break that rests on sisters alone "
                        "that send it to review")
    g.add_argument(o("min-expected-reads"), dest=k("min_expected_reads"), type=float, default=d.min_expected_reads,
                   help="crossing reads a real join would have (mean over control windows "
                        "of the same shape in the contig's flanks) below which reads are "
                        "uninformative at a break")
    g.add_argument(o("absence-max-p"), dest=k("absence_max_p"), type=float, default=d.absence_max_p,
                   help="largest chance of no crossing read at a real join for which no "
                        "crossing read makes a sister-supported break high")
    g.add_argument(o("anchor-min-ratio"), dest=k("anchor_min_ratio"), type=float, default=d.anchor_min_ratio,
                   help="share of reads at MAPQ >= --min-mapq at a break's anchors, relative "
                        "to the control windows, below which reads are uninformative")
    g.add_argument(o("power-windows"), dest=k("power_windows"), type=int, default=d.power_windows,
                   help="control windows per break for the expected crossing reads")
    g.add_argument(o("power-reach"), dest=k("power_reach"), type=int, default=d.power_reach,
                   help="distance from the break within which control windows are placed")
    h = d.hic
    g = p.add_argument_group(t("Hi-C evidence"))
    g.add_argument(o("hic-min-mapq"), dest=k("hic_min_mapq"), type=int, default=h.index.min_mapq,
                   help="both mates at this MAPQ or higher make a uniquely placed pair "
                        "(pairs below are counted apart, so that sequence placed at low "
                        "MAPQ reads as uninformative)")
    g.add_argument(o("hic-min-expected"), dest=k("hic_min_expected"), type=float,
                   default=h.evidence.min_expected,
                   help="the 5th percentile of crossing pairs at control points a window "
                        "needs to test a join")
    g.add_argument(o("hic-support-ratio"), dest=k("hic_support_ratio"), type=float,
                   default=h.evidence.support_ratio,
                   help="crossing pairs, relative to the controls' median, that support a join")
    g.add_argument(o("hic-contradict-ratio"), dest=k("hic_contradict_ratio"), type=float,
                   default=h.evidence.contradict_ratio,
                   help="crossing pairs, relative to the controls' median (and below their "
                        "5th percentile), that contradict a join")
    g.add_argument(o("agp-snap-bp"), dest=k("agp_snap_bp"), type=int, default=h.agp_snap_bp,
                   help="an end of a curator edit this close to a baseline join is that join")
    g.add_argument(o("no-hic-candidates"), dest=k("hic_candidates"), action="store_false",
                   help="do not propose junctions where Hi-C cis contacts drop inside a contig "
                        "(junction_type hic_drop; by default proposed with --hic, tested by "
                        "sisters and reads, and broken only on read evidence)")
    g.add_argument(o("hic-candidate-min-side"), dest=k("hic_candidate_min_side"), type=int,
                   default=h.evidence.drop_min_side,
                   help="contig sequence a Hi-C contact drop needs on each side, up to the "
                        "contig end or a gap")


def _break_parser(sub) -> None:
    p = sub.add_parser(
        "break",
        help="split contigs at the breaks of an identify TSV",
        description=(
            "Split contigs of an input FASTA at the break positions of a misjoins TSV "
            "(rows with action 'break' and confidence 'high' unless --actions and "
            "--min-confidence say otherwise). Pieces are named <contig>_b1, _b2, ...; the "
            "AGP maps them to the input contigs. Either give FASTA TSV -o OUT, or "
            "--results RESULTS -a NAME for an assembly of a 'dnadis assess' results "
            "folder: its input FASTA comes from the run record, its misjoins TSV from its "
            "folder (or --tsv), and the output is <name>.broken.fasta.gz and "
            "<name>.broken.agp in its folder, which 'dnadis scaffold' uses."
        ),
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    p.add_argument("fasta", type=Path, nargs="?", help="input assembly FASTA (the one dnadis read)")
    p.add_argument("tsv", type=Path, nargs="?", help="<assembly>.misjoins.tsv, or a filtered copy")
    p.add_argument("-o", "--output", type=Path, default=None,
                   help="output FASTA (.gz: bgzip-compressed)")
    p.add_argument("--agp", type=Path, default=None,
                   help="output AGP (default: output name with .agp)")
    p.add_argument("--results", type=Path, default=None,
                   help="results folder of dnadis assess (with -a NAME, instead of FASTA TSV -o)")
    p.add_argument("--tsv", dest="results_tsv", type=Path, default=None,
                   help="with --results: break rows from this TSV (e.g. an edited copy) "
                        "instead of <name>.misjoins.tsv")
    p.add_argument("-a", "--assembly", default=None,
                   help="use only this assembly's rows (with --results: the assembly)")
    p.add_argument("--actions", default="break",
                   help="comma-separated actions to apply, or 'all' for every row")
    p.add_argument("--min-confidence", choices=["high", "medium", "low", "any"],
                   default=breaker.DEFAULT_MIN_CONFIDENCE,
                   help="apply rows of this confidence or higher: 'high' breaks are confirmed "
                        "by reads (split reads, or no read crossing where reads would); "
                        "'medium' adds breaks that rest on sister assemblies alone")
    p.add_argument("-t", "--threads", type=int, default=1, help="compression threads")
    p.add_argument("-v", "--verbose", action="store_true")

def derived_pairs(
    names: Set[str], fastas: Dict[str, Path], same_run_sisters: bool, items: List[str],
) -> Dict[str, Set[str]]:
    """Assemblies that are not sisters of each other: those of one hifiasm run
    (unless ``same_run_sisters``) and the ``NAME=OF`` pairs of ``--derived``."""
    derived: Dict[str, Set[str]] = {}
    if not same_run_sisters:
        paths = {name: (str(fastas[name]) if name in fastas else None) for name in names}
        for name, others in sorted(sis.same_run_groups(paths).items()):
            derived.setdefault(name, set()).update(others)
        for group in sorted({tuple(sorted(o | {n})) for n, o in derived.items()}):
            logger.info(f"One hifiasm run, not sisters of each other: {', '.join(group)}")
    for a, b in parse_derived(items):
        derived.setdefault(a, set()).add(b)
        derived.setdefault(b, set()).add(a)
    return derived


def parse_derived(items: List[str], flag: str = "--derived") -> List[Tuple[str, str]]:
    """``NAME=OF`` items as pairs; exits on an item without ``=``."""
    pairs = []
    for item in items:
        if "=" not in item:
            raise SystemExit(f"[error] {flag} expects NAME=OF, got {item}")
        pairs.append(tuple(item.split("=", 1)))
    return pairs


def identify_params_from_args(args, telomere_motif: str, prefix: str = "") -> idf.IdentifyParams:
    """``IdentifyParams`` from the options of ``add_identify_parameter_arguments()``
    (same ``prefix``); exits on settings ``check_params()`` refuses."""
    k = prefix.replace("-", "_")

    def a(dest: str):
        return getattr(args, k + dest)

    params = idf.IdentifyParams(
        min_block_bp=a("min_block_bp"), min_side_bp=a("min_side_bp"),
        min_copy_repeat_bp=a("min_copy_repeat_bp"), min_copy_side_bp=a("min_copy_side_bp"),
        min_contradict=a("min_contradict"), repeat_min_copies=a("repeat_min_copies"),
        telomere_motif=telomere_motif,
        telomere_min_bp=a("telomere_min_bp"),
        telomere_window=a("telomere_window"),
        min_genotype_carriers=a("min_genotype_carriers"), max_insert_bp=a("max_insert_bp"),
        min_side_density=a("min_side_density"), ref_span_gate=a("ref_span_gate"),
        read_partners=a("read_partners"),
        read_partner_max_ref_dist=a("read_partner_max_ref_dist"),
        hic_candidates=a("hic_candidates"),
        break_scaffold_gaps=a("break_scaffold_gaps"),
        keep_scaffold_gaps=a("keep_scaffold_gaps"), low_mapq_hold=a("low_mapq_hold"),
        min_expected_reads=a("min_expected_reads"), absence_max_p=a("absence_max_p"),
        anchor_min_ratio=a("anchor_min_ratio"), power_windows=a("power_windows"),
        power_reach=a("power_reach"),
    )
    params.sisters.min_chrom_frac = a("min_chrom_frac")
    params.sisters.flank = a("flank")
    params.sisters.min_identity = a("min_identity")
    params.sisters.same_genotype_identity = a("same_genotype_identity")
    params.sisters.close_identity_delta = a("close_identity_delta")
    params.sisters.min_extend = a("min_extend")
    params.reads.min_mapq = a("min_mapq")
    params.reads.min_clip = a("min_clip")
    params.reads.min_split = a("min_split")
    params.reads.min_spanning = a("min_spanning")
    params.reads.min_split_share = a("min_split_share")
    params.reads.rejoin_max_gap = a("rejoin_max_gap")
    params.hic.index.min_mapq = a("hic_min_mapq")
    params.hic.evidence.min_expected = a("hic_min_expected")
    params.hic.evidence.support_ratio = a("hic_support_ratio")
    params.hic.evidence.contradict_ratio = a("hic_contradict_ratio")
    params.hic.agp_snap_bp = a("agp_snap_bp")
    params.hic.evidence.drop_min_side = a("hic_candidate_min_side")
    try:
        idf.check_params(params)
    except ValueError as e:
        raise SystemExit(f"[error] misjoin parameters: {e}")
    return params


def run_identify(args) -> int:
    found = sis.discover_assemblies(args.results_dir)
    if not found:
        raise SystemExit(f"No dnadis assembly outputs under {args.results_dir}")
    if args.assembly:
        unknown = sorted(set(args.assembly) - set(found))
        if unknown:
            raise SystemExit(f"Not in {args.results_dir}: {', '.join(unknown)}")
        targets = {a: found[a] for a in sorted(args.assembly)}
    else:
        targets = dict(sorted(found.items()))
    sisters = dict(found)
    for extra, extra_found in sister_results_assemblies(args.sister_results):
        for name, a in extra_found.items():
            if name in sisters:
                logger.warning(f"Sister {name} from {extra} shadows one of the same name; skipped")
                continue
            sisters[name] = a
    for name in args.exclude_sister:
        sisters.pop(name, None)

    fastas = _fofn_paths(args.fofn)
    fastas.update(_name_path_pairs(args.fasta, "fasta"))
    derived = derived_pairs(set(found) | set(sisters), fastas, args.same_run_sisters,
                            args.derived)
    bams = _name_path_pairs(args.bam, "bam")
    if not args.no_bam_discovery:
        bams.update(idf.discover_read_alignments(targets, fastas, bams))
    inputs = idf.IdentifyInputs(
        targets=targets, sisters=sisters, fastas=fastas,
        bams=bams, cram_reference=args.cram_reference,
        derived=derived, hic=hic_inputs_from_args(args, set(targets)),
    )
    params = identify_params_from_args(
        args, _telomere_motif(args.telomere_motif, args.results_dir))

    work = args.work_dir or (args.results_dir / "misjoin_work")
    calls = idf.identify(inputs, work, params, threads=args.threads, jobs=args.jobs,
                         use_sisters=not args.no_sisters,
                         out_dirs={n: args.out_dir for n in targets} if args.out_dir else None)
    for name, jcs in calls.items():
        rows = [row for jc in jcs for row in idf.call_rows(jc)]
        out_dir = args.out_dir or targets[name].directory
        path = out_dir / f"{name}.misjoins.tsv"
        idf.write_tsv(rows, path)
        n_break = sum(1 for jc in jcs if jc.action == "break")
        n_review = sum(1 for jc in jcs if jc.action == "review")
        logger.done(f"{name}: {len(jcs)} junctions, {n_break} to break, {n_review} to review: {path}")
    return 0


def _results_break_paths(args):
    """Input FASTA, TSV and outputs of ``misjoin break --results RESULTS -a NAME``."""
    from dnadis.assess import broken_outputs
    from dnadis.utils.run_record import read_run_record, recorded_assemblies

    if args.fasta is not None or args.tsv is not None or args.output is not None or args.agp:
        raise SystemExit("[error] --results takes no FASTA TSV, -o or --agp: the input "
                         "FASTA comes from the run record and the outputs go to the "
                         "assembly's folder")
    if not args.assembly:
        raise SystemExit("[error] --results needs -a NAME")
    try:
        record = read_run_record(args.results)
    except ValueError as e:
        raise SystemExit(f"[error] {e}")
    try:
        fastas = {name: path for path, name, _ in recorded_assemblies(record)}
    except ValueError as e:
        raise SystemExit(f"[error] {e}")
    if args.assembly not in fastas:
        raise SystemExit(f"[error] {args.assembly} is not an assembly of {args.results} "
                         f"({', '.join(sorted(fastas))})")
    folder = args.results / args.assembly
    tsv = args.results_tsv or folder / f"{args.assembly}.misjoins.tsv"
    if not tsv.exists():
        raise SystemExit(f"[error] {tsv} not found (run dnadis assess without "
                         "--skip-misjoin, or give --tsv)")
    out, agp = broken_outputs(folder, args.assembly)
    return fastas[args.assembly], tsv, out, agp


def run_break(args) -> int:
    actions = None if args.actions == "all" else tuple(a for a in args.actions.split(",") if a)
    min_conf = None if args.min_confidence == "any" else args.min_confidence
    if args.results is not None:
        fasta, tsv, output, agp = _results_break_paths(args)
    else:
        if args.results_tsv is not None:
            raise SystemExit("[error] --tsv goes with --results; give the TSV as the "
                             "second argument")
        if args.fasta is None or args.tsv is None or args.output is None:
            raise SystemExit("[error] misjoin break needs FASTA TSV -o OUT, or "
                             "--results RESULTS -a NAME")
        fasta, tsv, output, agp = args.fasta, args.tsv, args.output, args.agp
        if agp is None:
            base = output.name
            for ext in (".gz", ".bgz"):
                if base.endswith(ext):
                    base = base[: -len(ext)]
            for ext in (".fasta", ".fa", ".fna"):
                if base.endswith(ext):
                    base = base[: -len(ext)]
            agp = output.with_name(base + ".agp")
    breaks = breaker.read_breaks(tsv, actions, args.assembly, min_conf)
    if args.results is not None and not breaks:
        # dnadis scaffold would otherwise read an earlier run's broken FASTA
        stale = [p for p in (output, agp) if p.exists()]
        for p in stale:
            p.unlink()
        logger.warning(f"No rows to apply in {tsv}; {output.name} not written"
                       + ("; removed the one of an earlier run, so dnadis scaffold uses "
                          "the input FASTA" if stale else ""))
        return 0
    breaker.break_fasta(fasta, breaks, output, agp, threads=args.threads)
    return 0


def main(argv: Optional[List[str]] = None) -> int:
    p = argparse.ArgumentParser(
        prog="dnadis misjoin",
        description="Find contigs that join two reference chromosomes, call misjoins "
                    "with sister-assembly and read evidence, and split them.",
    )
    sub = p.add_subparsers(dest="command", required=True)
    _identify_parser(sub)
    _break_parser(sub)
    args = p.parse_args(argv)
    setup_logging(verbose=args.verbose)
    if args.command == "identify":
        return run_identify(args)
    return run_break(args)
