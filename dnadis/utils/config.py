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

Usage:
    # Generate template
    ./dnadis.py --dump-config > config.toml

    # Use config file (CLI args override config values)
    ./dnadis.py --config config.toml -t 64
"""
from __future__ import annotations

import argparse
from pathlib import Path
from typing import Any, Dict, Optional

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
        "depth_target_coverage": "depth_target_coverage",
        "keep_depth_bam": "keep_depth_bam",
    },
    "synteny": {
        "synteny_mode": "synteny_mode",
    },
    "pipeline_toggles": {
        "skip_organelles": "skip_organelles",
        "skip_rdna": "skip_rdna",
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
        "chrM_min_len_ratio": "chrM_min_len_ratio",
        "chrM_max_len_ratio": "chrM_max_len_ratio",
        "organelle_same_genome_identity": "organelle_same_genome_identity",
    },
    "thresholds_rdna": {
        "rdna_min_cov": "rdna_min_cov",
        "skip_rdna_consensus": "skip_rdna_consensus",
        "rdna_ref_features": "rdna_ref_features",
    },
    "thresholds_chromosome_debris": {
        "chr_debris_min_cov": "chr_debris_min_cov",
        "chr_debris_min_identity": "chr_debris_min_identity",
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
        "telomere_window": "telomere_window",
        "telomere_min_repeats": "telomere_min_repeats",
        "telomere_min_bp": "telomere_min_bp",
        "subgenome_k": "subgenome_k",
    },
    "rearrangements": {
        "rearrangement_threshold": "rearrangement_threshold",
        "rearrangement_density_frac": "rearrangement_density_frac",
    },
    "fusion_evidence": {
        "skip_fusion_evidence": "skip_fusion_evidence",
        "fusion_min_frac": "fusion_min_frac",
        "fusion_junction_flank": "fusion_junction_flank",
        "fusion_depth_drop_ratio": "fusion_depth_drop_ratio",
        "fusion_depth_spike_ratio": "fusion_depth_spike_ratio",
        "fusion_min_evidence_depth": "fusion_min_evidence_depth",
        "fusion_max_junction_gap": "fusion_max_junction_gap",
        "fusion_split_reads": "fusion_split_reads",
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
        "phylo_msa_chunk_size": "phylo_msa_chunk_size",
        "phylo_msa_inner_threads": "phylo_msa_inner_threads",
        "phylo_iqtree_threads": "phylo_iqtree_threads",
        "phylo_iqtree_time_minutes": "phylo_iqtree_time_minutes",
    },
    "multi_assembly": {
        "fofn": "fofn",
        "assembly_dir": "assembly_dir",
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


def merge_config_with_args(config: Dict[str, Any], args: argparse.Namespace) -> None:
    """Merge configuration from TOML file with command-line arguments.

    Command-line arguments take precedence over config file values.
    Only sets config values if the argparse argument has its default value.

    Args:
        config: Configuration dictionary from load_config()
        args: Parsed command-line arguments (modified in place)
    """
    # Get default values by creating a new parser and getting defaults
    # This is a simplified approach - we check if the current value differs from None
    # or common defaults
    for key, value in config.items():
        if not hasattr(args, key):
            continue

        current_value = getattr(args, key)

        # Skip if CLI explicitly set a value (non-None for optional args)
        # This is a heuristic - works for most cases.  An empty list is the
        # default for append-action args (e.g. phylo_outgroup_only) and is
        # treated as "unset" so a config-file value still applies.
        if current_value not in (None, []) and key not in (
            "threads", "skip_plot",
            "max_threads_dist", "max_mem_dist", "max_time_dist",
            "partition", "qos",
        ):
            continue

        # For list-valued config (e.g. append-action args), accept a scalar or
        # a list from the TOML file.
        if isinstance(value, list) or (isinstance(current_value, list) and value is not None):
            setattr(args, key, list(value) if isinstance(value, list) else [value])
        # For boolean flags that default to False, only override if not set via CLI
        elif isinstance(value, bool) and current_value is False:
            setattr(args, key, value)
        # For numeric defaults, be more careful
        elif key == "threads" and current_value == 8:  # Default threads
            setattr(args, key, value)
        elif current_value is None:
            setattr(args, key, value)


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
        section_title = section.replace("_", " ").title()
        lines.append(f"# {section_title}")
        lines.append(f"[{section}]")

        for toml_key, argparse_dest in keys.items():
            if hasattr(args, argparse_dest):
                value = getattr(args, argparse_dest)
                formatted = format_value(value)
                # Use underscores in TOML keys to match schema
                lines.append(f"{toml_key} = {formatted}")

        lines.append("")

    return "\n".join(lines)
