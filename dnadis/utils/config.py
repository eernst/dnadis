#!/usr/bin/env python3
"""
TOML configuration file support for dnadis.

Provides functions for loading configuration from TOML files,
merging with command-line arguments, and generating config templates.

Configuration files allow users to:
- Store complex parameter sets for reproducible analyses
- Share analysis parameters across projects
- Override specific parameters via CLI while keeping base config

The CONFIG_SCHEMA defines the mapping between TOML sections/keys
and argparse argument names, ensuring proper validation and type conversion.

One file serves every command; each reads the keys it takes and skips the
others. ``--dump-config`` writes only the calling command's keys.

Usage:
    # Generate template
    ./dnadis.py assess --dump-config > config.toml

    # Use config file (CLI args override config values)
    ./dnadis.py assess --config config.toml -t 64
"""
from __future__ import annotations

import argparse
from pathlib import Path
from typing import Any, Collection, Dict, Optional, Sequence, Set

import tomllib

from dnadis.utils.logging_config import get_logger

logger = get_logger("config")


# Schema mapping TOML sections/keys to argparse argument names
# Format: {"section": {"toml_key": "argparse_dest"}}
CONFIG_SCHEMA: Dict[str, Dict[str, str]] = {
    "required": {
        "ref": "ref",
        "query": "query",
        "output_dir": "output_dir",
        "ref_gff3": "ref_gff3",
    },
    "common": {
        "threads": "threads",
        "skip_plot": "skip_plot",
        "uncompressed_fasta": "uncompressed_fasta",
        "no_self_contained_html": "no_self_contained_html",
        "chr_like_minlen": "chr_like_minlen",
        "add_subgenome_suffix": "add_subgenome_suffix",
        "ref_id_pattern": "ref_id_pattern",
        "assembly_name": "assembly_name",
        "reference_name": "reference_name",
        "comparison_name": "comparison_name",
        "assembly_sort_order": "assembly_sort_order",
        "circular_fasta": "circular_fasta",
        "circular_list": "circular_list",
    },
    "read_depth": {
        "reads": "reads",
        "reads_type": "reads_type",
        "skip_depth": "skip_depth",
        "depth_window_size": "depth_window_size",
        "depth_fast_chaining": "depth_fast_chaining",
        "depth_target_coverage": "depth_target_coverage",
        "depth_sampling": "depth_sampling",
        "keep_depth_bam": "keep_depth_bam",
        "haplotype_alignment": "haplotype_alignment",
        "haplotype_pattern": "haplotype_pattern",
    },
    "synteny": {
        "synteny_mode": "synteny_mode",
    },
    "pipeline_toggles": {
        "skip_organelles": "skip_organelles",
        "skip_rdna": "skip_rdna",
        "gc_satellite_mask": "gc_satellite_mask",
        "skip_cobionts": "skip_cobionts",
    },
    "external_tools": {
        "miniprot": "miniprot",
        "miniprot_args": "miniprot_args",
    },
    "reference_inputs": {
        "chrC_ref": "chrC_ref",
        "chrM_ref": "chrM_ref",
        "rdna_ref": "rdna_ref",
        "centrifuger_idx": "centrifuger_idx",
    },
    "thresholds_chromosome": {
        "assign_min_frac": "assign_min_frac",
        "assign_min_ratio": "assign_min_ratio",
        "chimera_primary_frac": "chimera_primary_frac",
        "chimera_secondary_frac": "chimera_secondary_frac",
        "low_ref_span_threshold": "low_ref_span_threshold",
    },
    "thresholds_synteny": {
        "assign_minlen": "assign_minlen",
        "assign_minlen_protein": "assign_minlen_protein",
        "assign_minmapq": "assign_minmapq",
        "assign_min_ident": "assign_min_ident",
        "assign_tp": "assign_tp",
    },
    "thresholds_chain": {
        "chain_q_gap": "chain_q_gap",
        "chain_r_gap": "chain_r_gap",
        "chain_diag_slop": "chain_diag_slop",
        "assign_chain_min_bp": "assign_chain_min_bp",
        "assign_chain_score": "assign_chain_score",
        "assign_chain_topk": "assign_chain_topk",
        "assign_ref_score": "assign_ref_score",
    },
    "thresholds_protein": {
        "miniprot_min_genes": "miniprot_min_genes",
        "miniprot_min_segments": "miniprot_min_segments",
        "min_span_frac": "min_span_frac",
        "min_synteny_span": "min_synteny_span",
    },
    "thresholds_organelle": {
        "organelle_min_ref_cov": "organelle_min_ref_cov",
        "organelle_min_cov": "organelle_min_cov",
        "organelle_set_min_ref_cov": "organelle_set_min_ref_cov",
        "chrC_min_len_ratio": "chrC_min_len_ratio",
        "chrC_max_len_ratio": "chrC_max_len_ratio",
        "chrC_max_end_gap": "chrC_max_end_gap",
        "organelle_layout": "organelle_layout",
        "chrM_min_len_ratio": "chrM_min_len_ratio",
        "chrM_max_len_ratio": "chrM_max_len_ratio",
        "organelle_same_genome_identity": "organelle_same_genome_identity",
        "chrM_master_circle": "chrM_master_circle",
        "chrM_circle_min_ratio": "chrM_circle_min_ratio",
        "chrM_circle_max_input_ratio": "chrM_circle_max_input_ratio",
        "organelle_graph_k": "organelle_graph_k",
        "organelle_repeat_max_div": "organelle_repeat_max_div",
    },
    "thresholds_rdna": {
        "rdna_min_cov": "rdna_min_cov",
        "skip_rdna_consensus": "skip_rdna_consensus",
        "rdna_ref_features": "rdna_ref_features",
        "rdna_unit_range": "rdna_unit_range",
    },
    "thresholds_chromosome_debris": {
        "chr_debris_min_cov": "chr_debris_min_cov",
        "chr_debris_min_identity": "chr_debris_min_identity",
        "fragment_debris_min_identity": "fragment_debris_min_identity",
        "haplotig_min_identity": "haplotig_min_identity",
        "haplotig_max_depth_sum": "haplotig_max_depth_sum",
    },
    "thresholds_cobiont": {
        "cobiont_min_score": "cobiont_min_score",
        "cobiont_min_coverage": "cobiont_min_coverage",
    },
    "thresholds_debris": {
        "debris_min_cov": "debris_min_cov",
        "debris_min_protein_hits": "debris_min_protein_hits",
    },
    "minimap2_tuning": {
        "preset": "preset",
        "kmer": "kmer",
        "window": "window",
    },
    "chromosome_scale_detection": {
        "chr_scale_ref_coverage": "chr_scale_ref_coverage",
        "skip_telomeres": "skip_telomeres",
        "telomere_motif": "telomere_motif",
        "telomere_caller": "telomere_caller",
        "telomere_max_offset": "telomere_max_offset",
        "telomere_window": "telomere_window",
        "telomere_min_repeats": "telomere_min_repeats",
        "telomere_min_bp": "telomere_min_bp",
        "subgenome_k": "subgenome_k",
        "contig_sets": "contig_sets",
        "rearrangement_threshold": "rearrangement_threshold",
        "rearrangement_density_frac": "rearrangement_density_frac",
    },
    "scaffolding": {
        "scaffold": "scaffold",
        "scaffold_gap_size": "scaffold_gap_size",
        "scaffold_rdna_contigs": "scaffold_rdna_contigs",
    },
    "compleasm": {
        "compleasm_lineage": "compleasm_lineage",
        "compleasm_library": "compleasm_library",
        "compleasm_path": "compleasm_path",
        "skip_compleasm": "skip_compleasm",
    },
    "phylogeny": {
        "skip_phylogeny": "skip_phylogeny",
        "phylo_min_busco_completeness": "phylo_min_busco_completeness",
        "phylo_outgroup": "phylo_outgroup",
        "phylo_outgroup_only": "phylo_outgroup_only",
        "phylo_skip_reference": "phylo_skip_reference",
        "phylo_outgroup_min_ref_assignment": "phylo_outgroup_min_ref_assignment",
        "phylo_max_mem_gb": "phylo_max_mem_gb",
        "phylo_bootstrap_reps": "phylo_bootstrap_reps",
        "phylo_alrt_reps": "phylo_alrt_reps",
        "phylo_models": "phylo_models",
        "phylo_model": "phylo_model",
        "phylo_fast": "phylo_fast",
        "phylo_msa_chunk_size": "phylo_msa_chunk_size",
        "phylo_msa_inner_threads": "phylo_msa_inner_threads",
        "phylo_iqtree_threads": "phylo_iqtree_threads",
        "phylo_iqtree_time_minutes": "phylo_iqtree_time_minutes",
    },
    "multi_assembly": {
        "fofn": "fofn",
        "assembly_dir": "assembly_dir",
        "skip_fusion_misjoin_check": "skip_fusion_misjoin_check",
    },
    "sister_anchoring": {
        "sister_anchoring": "sister_anchoring",
        "sister_min_len": "sister_min_len",
        "sister_max_ref_frac": "sister_max_ref_frac",
        "sister_min_identity": "sister_min_identity",
        "sister_min_aln": "sister_min_aln",
        "sister_min_cov": "sister_min_cov",
        "sister_min_agree": "sister_min_agree",
        "sister_min_votes": "sister_min_votes",
        "sister_min_ref_bp": "sister_min_ref_bp",
    },
    "misjoin": {
        "skip_misjoin": "skip_misjoin",
        "break": "break_misjoins",
        "break_min_confidence": "break_min_confidence",
        "min_block_bp": "misjoin_min_block_bp",
        "min_side_bp": "misjoin_min_side_bp",
        "min_copy_repeat_bp": "misjoin_min_copy_repeat_bp",
        "min_copy_side_bp": "misjoin_min_copy_side_bp",
        "flank": "misjoin_flank",
        "min_identity": "misjoin_min_identity",
        "same_genotype_identity": "misjoin_same_genotype_identity",
        "close_identity_delta": "misjoin_close_identity_delta",
        "min_extend": "misjoin_min_extend",
        "min_contradict": "misjoin_min_contradict",
        "repeat_min_copies": "misjoin_repeat_min_copies",
        "min_chrom_frac": "misjoin_min_chrom_frac",
        "min_genotype_carriers": "misjoin_min_genotype_carriers",
        "min_side_density": "misjoin_min_side_density",
        "ref_span_gate": "misjoin_ref_span_gate",
        "max_insert_bp": "misjoin_max_insert_bp",
        "telomere_min_bp": "misjoin_telomere_min_bp",
        "telomere_window": "misjoin_telomere_window",
        "min_mapq": "misjoin_min_mapq",
        "min_clip": "misjoin_min_clip",
        "min_split": "misjoin_min_split",
        "min_split_share": "misjoin_min_split_share",
        "min_mixed_share": "misjoin_min_mixed_share",
        "min_spanning": "misjoin_min_spanning",
        "rejoin_max_gap": "misjoin_rejoin_max_gap",
        "break_scaffold_gaps": "misjoin_break_scaffold_gaps",
        "keep_scaffold_gaps": "misjoin_keep_scaffold_gaps",
        "low_mapq_hold": "misjoin_low_mapq_hold",
        "min_expected_reads": "misjoin_min_expected_reads",
        "absence_max_p": "misjoin_absence_max_p",
        "anchor_min_ratio": "misjoin_anchor_min_ratio",
        "power_windows": "misjoin_power_windows",
        "power_reach": "misjoin_power_reach",
        "sister_results": "misjoin_sister_results",
        "exclude_sister": "misjoin_exclude_sister",
        "derived": "misjoin_derived",
        "same_run_sisters": "misjoin_same_run_sisters",
        "hic": "hic",
        "hic_agp": "hic_agp",
        "assembly_agp": "assembly_agp",
        "assembly_agp_baseline": "assembly_agp_baseline",
        "hic_min_mapq": "misjoin_hic_min_mapq",
        "hic_min_expected": "misjoin_hic_min_expected",
        "hic_support_ratio": "misjoin_hic_support_ratio",
        "hic_contradict_ratio": "misjoin_hic_contradict_ratio",
        "agp_snap_bp": "misjoin_agp_snap_bp",
        "hic_candidates": "misjoin_hic_candidates",
        "hic_candidate_min_side": "misjoin_hic_candidate_min_side",
    },
    "distributed": {
        "cluster": "cluster",
        "max_threads_dist": "max_threads_dist",
        "max_mem_dist": "max_mem_dist",
        "max_time_dist": "max_time_dist",
        "partition": "partition",
        "qos": "qos",
        "keep_executor_cache": "keep_executor_cache",
    },
}


# Keys of older config files that load_config() handles itself.
_RETIRED_KEYS: Dict[str, Set[str]] = {
    "thresholds_organelle": {"chrC_len_tolerance", "chrM_len_tolerance"},
}


def load_config(path: Path) -> Dict[str, Any]:
    """Load configuration from a TOML file.

    Args:
        path: Path to the TOML configuration file

    Returns:
        Flat dictionary of configuration values with argparse dest names as keys

    Raises:
        ValueError: If the configuration file is invalid
    """
    path = Path(path)
    if not path.exists():
        raise ValueError(f"Configuration file not found: {path}")

    with open(path, "rb") as f:
        raw_config = tomllib.load(f)

    # Section and key names used by older config files.
    legacy = raw_config.pop("full_length_detection", None)
    if legacy is not None:
        if "full_length_ref_coverage" in legacy:
            legacy["chr_scale_ref_coverage"] = legacy.pop("full_length_ref_coverage")
        raw_config["chromosome_scale_detection"] = {
            **legacy, **raw_config.get("chromosome_scale_detection", {}),
        }

    # Symmetric length windows were replaced by min/max length ratios.
    for old_key in ("chrC_len_tolerance", "chrM_len_tolerance"):
        if old_key in raw_config.get("thresholds_organelle", {}):
            logger.warning(
                f"Config key thresholds_organelle.{old_key} is no longer used; "
                f"set {old_key[:4]}_min_len_ratio / {old_key[:4]}_max_len_ratio instead"
            )

    # Sections and keys dnadis does not read (a misspelled key would otherwise
    # pass silently).
    for section, data in raw_config.items():
        if section not in CONFIG_SCHEMA:
            logger.warning(f"Config section [{section}] in {path} is not a dnadis section; ignored")
            continue
        if not isinstance(data, dict):
            continue
        for key in data:
            if key not in CONFIG_SCHEMA[section] and key not in _RETIRED_KEYS.get(section, ()):
                logger.warning(f"Config key {section}.{key} in {path} is not a dnadis option; "
                               "ignored")

    # Flatten TOML structure to argparse dest names
    flat_config: Dict[str, Any] = {}

    for section, keys in CONFIG_SCHEMA.items():
        if section not in raw_config:
            continue
        section_data = raw_config[section]
        for toml_key, argparse_dest in keys.items():
            if toml_key in section_data:
                value = section_data[toml_key]
                # Convert paths to Path objects for path-like arguments
                if argparse_dest in ("ref", "query", "ref_gff3", "reads", "chrC_ref", "chrM_ref", "rdna_ref", "fofn", "assembly_dir"):
                    if value is not None:
                        value = Path(value)
                flat_config[argparse_dest] = value

    return flat_config


def command_line_dests(parser: argparse.ArgumentParser, argv: Sequence[str]) -> Set[str]:
    """Return the dest names of the options given in ``argv``.

    ``argv`` is parsed a second time with every default suppressed, so only
    options present on the command line appear in the namespace.
    """
    saved = [(a, a.default, a.required) for a in parser._actions]
    try:
        for action, _, _ in saved:
            action.default = argparse.SUPPRESS
            action.required = False
        given, _ = parser.parse_known_args(list(argv))
    finally:
        for action, default, required in saved:
            action.default = default
            action.required = required
    return set(vars(given))


def merge_config_with_args(
    config: Dict[str, Any],
    args: argparse.Namespace,
    given: Collection[str] = (),
    list_dests: Collection[str] = (),
) -> None:
    """Merge configuration from a TOML file into parsed arguments.

    Precedence is command line > config file > argparse default: every config
    key is applied unless its option is in ``given`` (see
    ``command_line_dests()``).

    Args:
        config: Configuration dictionary from load_config()
        args: Parsed command-line arguments (modified in place)
        given: Dest names of options set on the command line
        list_dests: Dest names of list-valued (append/nargs) options; a scalar
            config value for one of these is wrapped in a list
    """
    for key, value in config.items():
        if not hasattr(args, key) or key in given:
            continue
        current_value = getattr(args, key)
        if isinstance(value, list):
            value = list(value)
        elif value is not None and (key in list_dests or isinstance(current_value, list)):
            value = [value]
        setattr(args, key, value)


def check_config_choices(
    parser: argparse.ArgumentParser,
    args: argparse.Namespace,
    config: Dict[str, Any],
    given: Collection[str] = (),
) -> None:
    """Check config-file values of options with ``choices``.

    argparse checks choices only for command-line values, so a value from the
    config file is checked here.

    Raises:
        ValueError: naming each option whose config value is not a choice
    """
    errors = []
    for action in parser._actions:
        if not action.choices or action.dest not in config or action.dest in given:
            continue
        value = getattr(args, action.dest, None)
        values = value if isinstance(value, list) else [value]
        bad = [v for v in values if v is not None and v not in action.choices]
        if bad:
            choices = ", ".join(str(c) for c in action.choices)
            errors.append(f"{action.dest} = {bad[0]!r} is not one of: {choices}")
    if errors:
        raise ValueError("; ".join(errors))


def dump_config_template(args: argparse.Namespace) -> str:
    """Generate a TOML configuration template based on current argument values.

    Args:
        args: Parsed command-line arguments

    Returns:
        TOML-formatted configuration template string
    """
    lines = [
        "# dnadis configuration file",
        "# Generated template - customize values as needed",
        "",
    ]

    def format_value(val: Any) -> str:
        """Format a Python value for TOML output."""
        if val is None:
            return '""  # Not set'
        if isinstance(val, bool):
            return "true" if val else "false"
        if isinstance(val, str):
            return f'"{val}"'
        if isinstance(val, Path):
            return f'"{val}"'
        if isinstance(val, (int, float)):
            return str(val)
        if isinstance(val, list):
            formatted = ", ".join(f'"{v}"' for v in val)
            return f"[{formatted}]"
        return f'"{val}"'

    for section, keys in CONFIG_SCHEMA.items():
        present = [(k, d) for k, d in keys.items() if hasattr(args, d)]
        if not present:     # a section the command does not read
            continue
        section_title = section.replace("_", " ").title()
        lines.append(f"# {section_title}")
        lines.append(f"[{section}]")

        for toml_key, argparse_dest in present:
            formatted = format_value(getattr(args, argparse_dest))
            # Use underscores in TOML keys to match schema
            lines.append(f"{toml_key} = {formatted}")

        lines.append("")

    return "\n".join(lines)
