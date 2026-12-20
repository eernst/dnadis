"""Cross-assembly species-tree pipeline (top-level orchestrator).

Runs after all per-assembly pipelines have completed.  Submits IQ-TREE
through the executor passed in so SLURM submission still works when
``--cluster`` is set; the reference compleasm run is started by ``main()``
(``detection.compleasm.submit_reference_compleasm``) and shared with the
reports.
"""
from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
from functools import partial
from pathlib import Path
from typing import List, Optional, Tuple

from dnadis.models import (
    AssemblyResult,
    CompleasmResult,
    OutgroupAssembly,
    PhylogenyResult,
    ReferenceContext,
)
from dnadis.detection.compleasm import MAX_SELECT_WORKERS
from dnadis.phylogeny.busco_extraction import (
    LeafBuscos,
    LeafSelector,
    build_assembly_leaves,
    build_outgroup_leaves,
    build_outgroup_only_leaves,
    build_reference_leaves,
    filter_leaves_by_completeness,
    label_collisions,
    shared_single_copy_genes,
)
from dnadis.phylogeny.supermatrix import (
    align_and_trim_genes,
    concatenate_supermatrix,
    write_per_gene_fastas,
)
from dnadis.phylogeny.tree import build_tree, resolve_outgroup
from dnadis.utils.logging_config import get_logger

logger = get_logger("phylogeny")

# A tree needs at least four taxa to be biologically interesting and at least
# a handful of genes to give bootstrap values any meaning.
_MIN_LEAVES = 3
_MIN_GENES = 4


def iqtree_settings(args) -> Tuple[Optional[str], bool, int]:
    """IQ-TREE model, fast-search flag and ultrafast bootstrap replicates.

    ``--phylo-fast`` sets the replicates to 0: IQ-TREE does not combine
    ultrafast bootstrap with ``--fast``. The settings are logged; they describe
    the tree whether IQ-TREE runs or a tree built with them is reused.
    """
    model = getattr(args, "phylo_model", None) or None
    fast = bool(getattr(args, "phylo_fast", False))
    bootstrap = 0 if fast else args.phylo_bootstrap_reps
    settings = []
    if model:
        settings.append(f"model fixed to {model} (--phylo-model, no ModelFinder)")
    if fast:
        supports = "SH-aLRT only" if args.phylo_alrt_reps > 0 else "none"
        settings.append(f"fast search (--phylo-fast, no ultrafast bootstrap; supports: {supports})")
    if settings:
        logger.info("Species tree settings: " + "; ".join(settings))
    return model, fast, bootstrap


def run_phylogeny(
    args,
    ref_ctx: ReferenceContext,
    results: List[AssemblyResult],
    output_dir: Path,
    executor,
    cluster_config,
    reference_name: str,
    ref_compleasm_future=None,
    outgroup_results: Optional[List[OutgroupAssembly]] = None,
) -> Optional[PhylogenyResult]:
    """Build a species tree from per-leaf single-copy BUSCOs.

    ``ref_compleasm_future`` is the
    :class:`~dnadis.detection.compleasm.ReferenceCompleasm` (or a future
    whose ``.result()`` is a :class:`CompleasmResult`) that ``main()``
    starts at the top of the executor scope; ``None`` leaves the reference
    out of the tree (``--phylo-skip-reference``).

    Returns ``None`` when the tree cannot be built (insufficient compleasm
    data, missing tools, too few taxa or shared genes).
    """
    logger.phase("=== Cross-assembly phylogenetics ===")

    phylo_dir = output_dir / "phylogeny"
    phylo_dir.mkdir(parents=True, exist_ok=True)

    if not args.compleasm_lineage:
        logger.info("Phylogeny skipped: no --compleasm-lineage configured")
        return None

    outgroup_arg = (args.phylo_outgroup or "none").strip()
    # Special outgroup handling only applies when the user names a specific
    # query assembly.  "none"/"reference"/"auto" follow the standard path.
    outgroup_asm_name: Optional[str] = None
    if outgroup_arg.lower() not in {"none", "reference", "auto", ""}:
        for r in results:
            if r.assembly_name == outgroup_arg:
                outgroup_asm_name = r.assembly_name
                break
        if outgroup_asm_name is None:
            logger.warning(
                f"--phylo-outgroup={outgroup_arg!r} does not name any query assembly; "
                f"outgroup will be resolved against built leaves after the tree is built."
            )

    # Each leaf's hits are chosen from its own contigs' alignments, in parallel
    # across assemblies (a few minutes each: compleasm analyze reads the
    # leaf's share of the miniprot alignments; with --cluster, one job per
    # assembly).
    select = LeafSelector(phylo_dir / "busco_leaves", executor, cluster_config)
    builds = []   # (kind, name, callable)
    for r in results:
        compleasm_for_phylo = r.compleasm_full or r.compleasm_chrs
        if compleasm_for_phylo is None or compleasm_for_phylo.full_table_path is None:
            logger.info(
                f"Assembly {r.assembly_name!r} has no compleasm full_table — "
                f"excluding from phylogeny"
            )
            continue
        if r.assembly_name == outgroup_asm_name:
            builds.append(("outgroup", r.assembly_name, partial(
                build_outgroup_leaves,
                assembly_name=r.assembly_name,
                classifications=r.classifications,
                compleasm_result=compleasm_for_phylo,
                ref_lengths_norm=ref_ctx.ref_lengths_norm,
                min_ref_assignment=args.phylo_outgroup_min_ref_assignment,
                select=select,
            )))
        else:
            builds.append(("assembly", r.assembly_name, partial(
                build_assembly_leaves, r.assembly_name, r.classifications,
                compleasm_for_phylo, select=select)))

    # Phylogeny-only outgroups (--phylo-outgroup-only): these ran a minimal
    # compleasm-only pipeline and are absent from `results`, so they never
    # reach the comparison/pairwise/report code paths.  They contribute leaves
    # here (with subgenomes split from their own contig names) and root the
    # tree below.
    for og in (outgroup_results or []):
        if og.compleasm is None or og.compleasm.full_table_path is None:
            logger.warning(
                f"Outgroup {og.assembly_name!r} has no compleasm full_table — "
                f"excluding from phylogeny"
            )
            continue
        builds.append(("outgroup_only", og.assembly_name, partial(
            build_outgroup_only_leaves, og.assembly_name, og.compleasm, select=select)))

    use_jobs = bool(cluster_config and cluster_config.enabled)
    # locally each selection runs one process per leaf
    n_workers = len(builds) if use_jobs else max(1, min(args.threads, MAX_SELECT_WORKERS) // 2)
    with ThreadPoolExecutor(max_workers=max(1, min(len(builds), n_workers))) as pool:
        built = list(pool.map(lambda b: b[2](), builds))

    leaves: List[LeafBuscos] = []
    outgroup_only_names: set = set()
    for (kind, name, _), out in zip(builds, built):
        if kind == "assembly":
            leaves.extend(out)
        elif kind == "outgroup":
            og_leaves, og_status = out
            if og_status == "haploid_pooled":
                logger.info(
                    f"Outgroup {name!r}: detected c=1; pooled all "
                    f"single-copy BUSCOs into one leaf regardless of chromosome assignment"
                )
            elif og_status == "polyploid_filtered":
                kept_sgs = sorted({lb.leaf.ref_subgenome for lb in og_leaves if lb.leaf.ref_subgenome})
                logger.info(
                    f"Outgroup {name!r}: c>=2; retained subgenome(s) "
                    f"{kept_sgs} with ref-chromosome-assignment quality >= "
                    f"{args.phylo_outgroup_min_ref_assignment:.0%}; other subgenomes dropped"
                )
            elif og_status == "polyploid_unusable":
                logger.warning(
                    f"Outgroup {name!r}: c>=2 but no reference subgenome reached "
                    f"the assignment-quality threshold ({args.phylo_outgroup_min_ref_assignment:.0%}). "
                    f"This usually means the outgroup is too divergent for subgenome "
                    f"separation against this reference.  Excluding it from the tree; "
                    f"phylogeny will proceed unrooted unless --phylo-outgroup matches another taxon."
                )
            leaves.extend(og_leaves)
        else:
            if not out:
                continue
            outgroup_only_names.add(name)
            labels = [lb.leaf.label for lb in out]
            logger.info(
                f"Phylogeny-only outgroup {name!r}: "
                f"{len(out)} leaf(s) {labels} (subgenomes from contig names)"
            )
            leaves.extend(out)

    ref_labels: List[str] = []
    if ref_compleasm_future is not None:
        try:
            ref_compleasm: Optional[CompleasmResult] = ref_compleasm_future.result()
        except Exception as e:
            logger.warning(f"Reference compleasm failed: {e}")
            ref_compleasm = None
        if ref_compleasm is not None:
            ref_leaves = build_reference_leaves(reference_name, ref_compleasm, select=select)
            if len(ref_leaves) > 1:
                logger.info(
                    f"Reference is polyploid: split into {len(ref_leaves)} per-subgenome "
                    f"leaves ({[lb.leaf.label for lb in ref_leaves]})"
                )
            leaves.extend(ref_leaves)
            ref_labels = [lb.leaf.label for lb in ref_leaves]

    if not leaves:
        logger.warning("Phylogeny: no usable leaves; skipping")
        return None

    clashes = label_collisions(leaves)
    if clashes:
        for label, names in clashes.items():
            logger.warning(
                f"Phylogeny: {', '.join(repr(n) for n in names)} share the tree label "
                f"{label!r} (tree labels keep only letters, digits, '.', '_' and '-')"
            )
        logger.warning("Phylogeny: rename the clashing assemblies; skipping tree")
        return None

    kept, dropped = filter_leaves_by_completeness(leaves, args.phylo_min_busco_completeness)
    for lb, pct in dropped:
        logger.warning(
            f"Phylogeny: dropping leaf {lb.leaf.label!r} (single-copy BUSCO {pct:.1f}% "
            f"below threshold {args.phylo_min_busco_completeness}%)"
        )

    if len(kept) < _MIN_LEAVES:
        logger.warning(
            f"Phylogeny: only {len(kept)} leaves pass the completeness filter "
            f"(need ≥ {_MIN_LEAVES}); skipping tree"
        )
        return None

    shared = shared_single_copy_genes(kept)
    if len(shared) < _MIN_GENES:
        logger.warning(
            f"Phylogeny: only {len(shared)} BUSCOs are single-copy across all "
            f"{len(kept)} leaves (need ≥ {_MIN_GENES}); skipping tree"
        )
        return None
    logger.info(
        f"Phylogeny: {len(kept)} leaves, {len(shared)} shared single-copy BUSCOs"
    )

    per_gene_dir = phylo_dir / "per_gene"
    gene_fastas, leaf_labels = write_per_gene_fastas(kept, shared, per_gene_dir)
    if not gene_fastas:
        logger.warning("Phylogeny: no per-gene FASTAs written; skipping")
        return None

    msa_dir = phylo_dir / "msa"
    use_cluster = cluster_config.enabled if cluster_config else False
    trimmed = align_and_trim_genes(
        gene_fastas, msa_dir,
        threads=args.threads,
        executor=executor,
        use_cluster=use_cluster,
        cluster_config=cluster_config,
        chunk_size=args.phylo_msa_chunk_size,
        inner_threads=args.phylo_msa_inner_threads,
    )
    if not trimmed:
        logger.warning("Phylogeny: no per-gene MSAs produced; skipping")
        return None

    supermatrix_fasta = phylo_dir / "supermatrix.faa"
    sm = concatenate_supermatrix(trimmed, leaf_labels, supermatrix_fasta)
    if sm.n_genes_used == 0 or sm.n_columns == 0:
        logger.warning("Phylogeny: empty supermatrix; skipping")
        return None
    logger.info(
        f"Phylogeny supermatrix: {sm.n_genes_used} genes, {sm.n_columns} columns, "
        f"{len(sm.leaf_order)} taxa"
    )

    if outgroup_only_names:
        # Root on the designated phylogeny-only outgroup(s).  An outgroup-only
        # assembly may contribute several subgenome leaves; pass them all as a
        # comma-joined clade (IQ-TREE's -o accepts this), restricted to leaves
        # that survived into the supermatrix.  This supersedes --phylo-outgroup.
        og_leaf_labels = {
            lb.leaf.label for lb in kept if lb.leaf.assembly in outgroup_only_names
        }
        og_labels = [lbl for lbl in sm.leaf_order if lbl in og_leaf_labels]
        if og_labels:
            outgroup_label = ",".join(og_labels)
            logger.info(
                f"Rooting on phylogeny-only outgroup clade: {og_labels}"
            )
        else:
            logger.warning(
                "Phylogeny-only outgroup(s) did not survive into the supermatrix "
                "(dropped by the completeness/shared-gene filters); leaving tree unrooted"
            )
            outgroup_label = None
    else:
        outgroup_label = resolve_outgroup(
            args.phylo_outgroup,
            sm.leaf_order,
            ref_labels,
            supermatrix_fasta,
            leaf_assemblies={lb.leaf.label: lb.leaf.assembly for lb in kept},
        )

    iqtree_prefix = phylo_dir / "species_tree"
    iqtree_err = phylo_dir / "iqtree.err"

    iqtree_threads = args.phylo_iqtree_threads
    iqtree_model, iqtree_fast, bootstrap_reps = iqtree_settings(args)
    if use_cluster and cluster_config is not None:
        from dnadis.utils.distributed import ResourceSpec, clamp_resources
        iqtree_spec = clamp_resources(
            ResourceSpec(
                cores=iqtree_threads,
                memory_gb=float(args.phylo_max_mem_gb),
                time_minutes=args.phylo_iqtree_time_minutes,
                job_name="dnadis_iqtree",
            ),
            cluster_config,
        )
        iqtree_threads = iqtree_spec.cores  # may have been clamped down
        logger.info(
            f"Submitting IQ-TREE to SLURM: cores={iqtree_spec.cores}, "
            f"mem={iqtree_spec.memory_gb:g}G, time={iqtree_spec.time_minutes}min"
        )
        treefile = executor.submit(
            build_tree,
            supermatrix_fasta=supermatrix_fasta,
            out_prefix=iqtree_prefix,
            threads=iqtree_threads,
            max_mem_gb=args.phylo_max_mem_gb,
            bootstrap=bootstrap_reps,
            alrt=args.phylo_alrt_reps,
            models=args.phylo_models,
            outgroup_label=outgroup_label,
            err_path=iqtree_err,
            model=iqtree_model,
            fast=iqtree_fast,
            resource_spec=iqtree_spec,
        ).result()
    else:
        treefile = build_tree(
            supermatrix_fasta=supermatrix_fasta,
            out_prefix=iqtree_prefix,
            threads=iqtree_threads,
            max_mem_gb=args.phylo_max_mem_gb,
            bootstrap=bootstrap_reps,
            alrt=args.phylo_alrt_reps,
            models=args.phylo_models,
            outgroup_label=outgroup_label,
            err_path=iqtree_err,
            model=iqtree_model,
            fast=iqtree_fast,
        )
    if treefile is None:
        logger.warning("Phylogeny: IQ-TREE failed; no tree produced")
        return None

    # Sidecar so refresh_reports.py (and any downstream consumer) can recover
    # the outgroup label without re-deriving it from the run.
    outgroup_sidecar = phylo_dir / "species_tree.outgroup.txt"
    outgroup_sidecar.write_text(f"{outgroup_label or ''}\n")

    logger.done(f"Species tree: {treefile}")
    return PhylogenyResult(
        supermatrix_fasta=supermatrix_fasta,
        treefile=treefile,
        leaf_order=sm.leaf_order,
        n_genes_used=sm.n_genes_used,
        n_columns=sm.n_columns,
        outgroup=outgroup_label,
        iqtree_prefix=iqtree_prefix,
        dropped_leaves=[(lb.leaf.label, pct) for lb, pct in dropped],
    )
