"""Command-line entrypoint for the multiVI, scVI, and scANVI analysis pipeline."""

from __future__ import annotations

import argparse
import itertools
import logging
import math
import sys
from dataclasses import dataclass, field
from pathlib import Path
from typing import Optional, Sequence, Union
import string

import numpy as np
import pandas as pd
import scvi
from anndata import AnnData
from mudata import MuData
import matplotlib

import debugging
from clustering_viz import ClusteringResult, export_cluster_outputs, perform_clustering_and_visualization
from de_utils import slugify
from fast_run import FastRunError, apply_fast_run
from load_h5 import inspect_h5_files
from load_mapmy_csv import (
    CellTypeCategories,
    MapMyAnnotations,
    load_mapmy_annotations,
    load_mapmy_cell_type_categories,
)
from load_model import load_multivi, load_scanvi, load_scvi
from load_saved_obj import load_data_object
from scvi_wrapper import SCVITrainingResult, train_scvi
from multivi_wrapper import MultiVITrainingResult, train_multivi
from prep_filter_data import prepare_gex_only, prepare_mudata
from latent_de_clust_rest import LatentDEResult, differential_expression_cluster_rest
from latent_de_per_clust import LatentPerClusterResult, differential_expression_per_cluster
from latent_de_scran_like import ScranLikeDEResult, differential_expression_scran_like
from run_inference import InferenceResult, run_inference
from save_prefiltered_modalities import save_prefiltered_modalities
from save_data_object import save_data_object
from scanvi_wrapper import ScanVIResult, fine_tune_scanvi
from design_matrix import (
    DesignMatrixParseError,
    apply_assignments_to_data,
    build_design_matrix,
    parse_design_covariates,
    save_design_matrix,
)
from utils import (
    LogManager,
    OutputPaths,
    compose_prefix,
    save_cli_invocation,
    set_random_seeds,
    str2bool,
)
from var_feats_atac import select_variable_atac_features


@dataclass
class PipelineState:
    outputs: OutputPaths
    scvi_result: Optional[SCVITrainingResult] = None
    multivi_result: Optional[MultiVITrainingResult] = None
    scanvi_result: Optional[ScanVIResult] = None
    inference_results: dict[str, InferenceResult] = field(default_factory=dict)
    clustering_results: dict[str, ClusteringResult] = field(default_factory=dict)
    latent_de_results: dict[str, list[LatentDEResult]] = field(default_factory=dict)
    latent_per_cluster_results: dict[str, list[LatentPerClusterResult]] = field(default_factory=dict)
    scran_like_results: dict[str, ScranLikeDEResult] = field(default_factory=dict)
    mdata: Optional[MuData] = None
    rna: Optional[AnnData] = None
    atac: Optional[AnnData] = None


def _propagate_cluster_labels(
    clustered_adata: AnnData,
    cluster_key: str,
    models: Sequence[Optional[scvi.model.base.BaseModelClass]],
    logger: logging.Logger,
) -> None:
    labels = clustered_adata.obs.get(cluster_key)
    if labels is None:
        logger.warning("Cluster key '%s' missing from clustered AnnData; skipping propagation.", cluster_key)
        return
    if pd.api.types.is_categorical_dtype(labels.dtype):
        category_order = [str(cat) for cat in labels.cat.categories]
    else:
        category_order = sorted(map(str, labels.astype(str).unique()))

    for model in models:
        if model is None or getattr(model, "adata", None) is None:
            continue

        model_adata = model.adata
        try:
            aligned = labels.reindex(model_adata.obs_names)
        except Exception as exc:
            logger.warning(
                "Failed to align cluster labels onto model %s observations (%s); skipping.",
                type(model).__name__,
                exc,
            )
            continue

        if aligned.isna().any():
            missing = int(aligned.isna().sum())
            logger.warning(
                "Cluster propagation to %s encountered %d missing labels; affected observations will be dropped from DE.",
                type(model).__name__,
                missing,
            )
        aligned_str = aligned.astype("string")
        if pd.api.types.is_categorical_dtype(labels.dtype):
            aligned_series = pd.Series(
                pd.Categorical(aligned_str, categories=category_order, ordered=True),
                index=aligned.index,
                name=cluster_key,
            )
        else:
            aligned_series = aligned_str
        model_adata.obs[cluster_key] = aligned_series
        logger.info(
            "Propagated cluster labels to %s (obs=%d).",
            type(model).__name__,
            model_adata.n_obs,
        )


def _parse_combine_clusters(raw: str) -> list[list[str]]:
    groups: list[list[str]] = []
    seen: set[str] = set()
    chunks = [chunk.strip() for chunk in raw.split(";") if chunk.strip()]
    if not chunks:
        raise ValueError("--combine_clusters did not contain any cluster groups.")
    for chunk in chunks:
        members = [member.strip() for member in chunk.split(",") if member.strip()]
        if not members:
            continue
        for member in members:
            if member in seen:
                raise ValueError(
                    f"Cluster '{member}' appears more than once in --combine_clusters specification."
                )
            seen.add(member)
        groups.append(members)
    if not groups:
        raise ValueError("--combine_clusters did not contain any cluster groups.")
    return groups


def _generate_placeholders(count: int) -> list[str]:
    if count <= 0:
        return []
    alphabet = list(string.ascii_lowercase)
    placeholders: list[str] = []
    length = 1
    while len(placeholders) < count:
        for combo in itertools.product(alphabet, repeat=length):
            placeholders.append("".join(combo))
            if len(placeholders) == count:
                break
        length += 1
    return placeholders


def _apply_cluster_combinations(
    adata: AnnData,
    cluster_key: str,
    combinations: Sequence[Sequence[str]],
    logger: logging.Logger,
) -> dict[str, list[str]]:
    if cluster_key not in adata.obs:
        raise ValueError(f"Cluster key '{cluster_key}' not found in AnnData observations.")
    labels = adata.obs[cluster_key].astype(str)
    existing = set(labels.unique())
    requested = [member for group in combinations for member in group]
    missing = sorted(set(requested) - existing)
    if missing:
        raise ValueError(
            "Cannot combine clusters; the following labels were not present in the data: "
            + ", ".join(missing)
        )
    placeholders = _generate_placeholders(len(combinations))
    mapping: dict[str, str] = {}
    placeholder_map: dict[str, list[str]] = {}
    for placeholder, group in zip(placeholders, combinations):
        placeholder_map[placeholder] = list(group)
        logger.info(
            "Combining clusters %s into placeholder '%s'.",
            ", ".join(group),
            placeholder,
        )
        for member in group:
            mapping[member] = placeholder
    combined = labels.map(mapping).fillna(labels)
    adata.obs[cluster_key] = pd.Series(combined, index=labels.index, name=cluster_key)
    adata.uns[f"{cluster_key}_combined_groups"] = placeholder_map
    return placeholder_map


def _execute_inference_branch(
    label: str,
    model: scvi.model.base.BaseModelClass,
    args: argparse.Namespace,
    outputs: OutputPaths,
    log_manager: LogManager,
    state: PipelineState,
    sample_strings: Sequence[str],
    branch_prefix: Optional[str],
    reuse_inference: Optional[InferenceResult] = None,
    combine_groups: Optional[list[list[str]]] = None,
) -> None:
    branch_prefix = branch_prefix or compose_prefix(args.prefix, label)
    inference_logger = log_manager.get_logger(f"inference_{label}")
    if reuse_inference is None:
        inference_logger.info("Running inference for %s model.", label)
        inference_result = run_inference(
            model=model,
            outputs=outputs,
            logger=inference_logger,
            prefix=branch_prefix,
            use_gpu=args.use_gpu,
        )
        inference_logger.info(
            "Inference complete; latent key '%s'.", inference_result.latent_key
        )
        inference_result.adata.uns["latent_key"] = inference_result.latent_key
        save_data_object(
            inference_result.adata,
            outputs,
            "post_inference",
            branch_prefix,
            inference_logger,
        )
    else:
        inference_result = reuse_inference
        inference_logger.info(
            "Using precomputed inference for %s model with latent key '%s'.",
            label,
            inference_result.latent_key,
        )
        inference_result.adata.uns["latent_key"] = inference_result.latent_key

    state.inference_results[label] = inference_result

    clustering_logger = log_manager.get_logger(f"cluster_{label}")
    clustering_logger.info("Running clustering for %s model.", label)
    chosen_metric = args.neighbors_metric or args.knn_distance
    reuse_combination_only = bool(combine_groups) and reuse_inference is not None and args.reenter_clust
    reuse_existing_clustering = (
        args.reenter_clust and reuse_inference is not None and not combine_groups
    )
    if reuse_combination_only:
        clustering_logger.info(
            "Reusing existing clustering outputs from reentry AnnData; base artifacts will not be regenerated."
        )
        base_clustered_adata = reuse_inference.adata.copy()
        if "leiden" not in base_clustered_adata.obs:
            raise ValueError(
                "Reentry AnnData missing 'leiden' observations; cannot combine clusters without prior clustering outputs."
            )
        clustering_result = ClusteringResult(
            adata=base_clustered_adata,
            cluster_csv=outputs.cluster_data
            / f"{compose_prefix(branch_prefix, 'cluster_embeddings')}.csv",
            neighbor_csv=outputs.cluster_data
            / f"{compose_prefix(branch_prefix, 'neighbor_graph')}.csv",
            umap_pdf=outputs.cluster_viz
            / f"{compose_prefix(branch_prefix, 'umap_clusters')}.pdf",
            tsne_pdf=outputs.cluster_viz
            / f"{compose_prefix(branch_prefix, 'tsne_clusters')}.pdf",
            cluster_map_csv=outputs.cluster_data
            / f"{compose_prefix(branch_prefix, 'cluster_reindex')}.csv",
            color_csv=outputs.cluster_data
            / f"{compose_prefix(branch_prefix, 'cluster_hex_colors')}.csv",
        )
    elif reuse_existing_clustering:
        clustering_logger.info(
            "Detected --reenter_clust without requested recombination; reusing stored clustering and embeddings."
        )
        base_clustered_adata = reuse_inference.adata.copy()
        if "leiden" not in base_clustered_adata.obs:
            raise ValueError("Reentry AnnData missing 'leiden' observations required for DE.")
        export_neighbor_graph = "connectivities" in getattr(base_clustered_adata, "obsp", {})
        clustering_result = export_cluster_outputs(
            adata=base_clustered_adata,
            outputs=outputs,
            logger=clustering_logger,
            prefix=branch_prefix,
            leiden_key="leiden",
            suffix=None,
            embedding_point_size=args.embedding_point_size,
            embedding_alpha=args.embedding_alpha,
            embedding_labels=args.embedding_labels,
            plot_font=args.plot_font,
            export_neighbor_graph=export_neighbor_graph,
            umap_n_components=args.umap_n_components,
        )
        base_clustered_adata = clustering_result.adata
    else:
        base_clustering_result = perform_clustering_and_visualization(
            adata=inference_result.adata,
            outputs=outputs,
            logger=clustering_logger,
            latent_key=inference_result.latent_key,
            neighbors_k=args.neighbors_k,
            neighbors_metric=chosen_metric,
            umap_min_dist=args.umap_min_dist,
            umap_spread=args.umap_spread,
            umap_n_components=args.umap_n_components,
            umap_random_state=args.umap_rand,
            tsne_perplexity=args.tsne_perplexity,
            cluster_metrics=args.cluster_metrics,
            prefix=branch_prefix,
            leiden_resolution=args.leiden_resolution,
            leiden_iterations=args.leiden_iterations,
            leiden_seed=args.seed,
            embedding_point_size=args.embedding_point_size,
            embedding_alpha=args.embedding_alpha,
            embedding_labels=args.embedding_labels,
            plot_font=args.plot_font,
        )
        clustering_result = base_clustering_result
        base_clustered_adata = base_clustering_result.adata
    cluster_suffix: Optional[str] = None
    combined_result: Optional[ClusteringResult] = None
    if combine_groups:
        clustering_logger.info("Applying requested cluster combinations.")
        combined_adata = base_clustered_adata.copy()
        combination_map = _apply_cluster_combinations(
            combined_adata,
            cluster_key="leiden",
            combinations=combine_groups,
            logger=clustering_logger,
        )
        summary = "; ".join(
            f"{placeholder}: [{', '.join(members)}]" for placeholder, members in combination_map.items()
        )
        clustering_logger.info("Cluster combination summary: %s", summary)
        combined_result = export_cluster_outputs(
            adata=combined_adata,
            outputs=outputs,
            logger=clustering_logger,
            prefix=branch_prefix,
            leiden_key="leiden",
            suffix="comb_clust",
            embedding_point_size=args.embedding_point_size,
            embedding_alpha=args.embedding_alpha,
            embedding_labels=args.embedding_labels,
            plot_font=args.plot_font,
            export_neighbor_graph=False,
            umap_n_components=args.umap_n_components,
        )
        mapping = combined_result.adata.uns.get("leiden_mapping", {})
        if mapping:
            ordered = ", ".join(f"{mapping[orig]}:{orig}" for orig in sorted(mapping, key=mapping.get))
            clustering_logger.info(
                "Combined cluster renumbering: %s",
                ordered,
            )
        placeholder_assignments: dict[str, str] = {}
        all_labels = [str(label) for label in base_clustered_adata.obs["leiden"].astype(str).unique()]
        for label_name in all_labels:
            placeholder_assignments[label_name] = label_name
        for placeholder, members in combination_map.items():
            for member in members:
                placeholder_assignments[str(member)] = placeholder
        combined_label_map = {
            str(orig_label): str(new_label) for orig_label, new_label in mapping.items()
        }
        def _label_sort_key(value: str) -> tuple[int, str]:
            try:
                return (0, int(value))
            except ValueError:
                return (1, value)

        rows = []
        for original_label in sorted(all_labels, key=_label_sort_key):
            placeholder_label = placeholder_assignments.get(original_label, original_label)
            combined_label = combined_label_map.get(placeholder_label, placeholder_label)
            rows.append(
                {
                    "original": original_label,
                    "placeholder": placeholder_label,
                    "combined": combined_label,
                }
            )
        combine_map_df = pd.DataFrame(rows)
        combine_map_name = compose_prefix(
            compose_prefix(branch_prefix, "cluster_combine_map"),
            "comb_clust",
        )
        combine_map_path = outputs.cluster_data / f"{combine_map_name}.csv"
        combine_map_df.to_csv(combine_map_path, index=False)
        clustering_logger.info("Saved cluster combination mapping to %s", combine_map_path)
        clustering_result = combined_result
        cluster_suffix = "comb_clust"
    clustered_adata = clustering_result.adata

    clustered_adata.uns["latent_key"] = inference_result.latent_key
    clustered_adata.uns["cluster_key"] = "leiden"

    if cluster_suffix:
        save_data_object(
            clustered_adata,
            outputs,
            "post_clustering",
            compose_prefix(branch_prefix, cluster_suffix),
            clustering_logger,
        )
        clustering_logger.info(
            "Updating base post-clustering object with combined cluster assignments to reflect latest schema."
        )
        save_data_object(
            clustered_adata,
            outputs,
            "post_clustering",
            branch_prefix,
            clustering_logger,
        )
    else:
        save_data_object(
            clustered_adata,
            outputs,
            "post_clustering",
            branch_prefix,
            clustering_logger,
        )
    state.clustering_results[label] = clustering_result

    _propagate_cluster_labels(
        clustered_adata,
        cluster_key="leiden",
        models=[model],
        logger=clustering_logger,
    )

    if args.de_disable:
        clustering_logger.info("Differential expression disabled; skipping DE for %s branch.", label)
        state.latent_de_results[label] = []
        state.latent_per_cluster_results[label] = []
        state.scran_like_results[label] = ScranLikeDEResult(comparisons=[], summaries=[])
        return

    de_logger = log_manager.get_logger(f"de_latent_{label}")
    state.latent_de_results[label] = []

    if args.de_clust_rest:
        state.latent_de_results[label] = differential_expression_cluster_rest(
            model=model,
            cluster_key="leiden",
            outputs=outputs,
            logger=de_logger,
            mode=args.de_latent_mode,
            batch_correction=args.de_batch_corr_clust_rest,
            delta=args.de_delta,
            prefix=branch_prefix,
            suffix=cluster_suffix,
        )
    else:
        de_logger.info("Skipping cluster-vs-rest differential expression (--de_clust_rest False).")

    state.latent_per_cluster_results[label] = []

    if args.de_per_cluster:
        per_logger = log_manager.get_logger(f"de_per_cluster_{label}")
        state.latent_per_cluster_results[label] = differential_expression_per_cluster(
            model=model,
            cluster_key="leiden",
            sample_strings=sample_strings,
            outputs=outputs,
            logger=per_logger,
            mode=args.de_latent_mode,
            batch_correction=args.de_batch_corr_per_clust,
            delta=args.de_delta,
            prefix=branch_prefix,
            suffix=cluster_suffix,
        )

    if args.de_scran_like:
        scran_logger = log_manager.get_logger(f"de_scran_like_{label}")
        state.scran_like_results[label] = differential_expression_scran_like(
            model=model,
            cluster_key="leiden",
            outputs=outputs,
            logger=scran_logger,
            mode=args.de_latent_mode,
            batch_correction=args.de_batch_corr_scran_like,
            delta=args.de_delta,
            prefix=branch_prefix,
            suffix=cluster_suffix,
            workers=args.de_scran_workers,
        )
    else:
        state.scran_like_results[label] = ScranLikeDEResult(comparisons=[], summaries=[])


def _parse_atac_feats(value: Optional[str]) -> Optional[float]:
    if value is None:
        return None
    lower = value.lower()
    if lower in {"none", "null"}:
        return None
    if lower in {"inf", "infinity"}:
        return math.inf
    return float(value)


def _parse_umap_components(raw: str) -> Union[int, str]:
    value = raw.strip()
    if not value:
        raise argparse.ArgumentTypeError("--umap_n_components requires a positive integer or 'both'.")
    lower = value.lower()
    if lower == "both":
        return "both"
    try:
        numeric = int(value)
    except ValueError as exc:
        raise argparse.ArgumentTypeError("--umap_n_components must be a positive integer or 'both'.") from exc
    if numeric <= 0:
        raise argparse.ArgumentTypeError("--umap_n_components must be greater than 0.")
    return numeric


def _validate_samples(args: argparse.Namespace) -> Sequence[str]:
    if getattr(args, "de_disable", False):
        return []
    if args.de_per_cluster:
        if args.sample_strings is None or len(args.sample_strings) == 0:
            raise ValueError("Must specify --sample_strings when --de_per_cluster is enabled.")
        if args.sample_num is not None and len(args.sample_strings) != args.sample_num:
            raise ValueError("--sample_num and --sample_strings mismatch.")
    return args.sample_strings or []


def build_argument_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Run the multiVI + scANVI pipeline.")
    parser.add_argument("--save_cli", type=str2bool, default=True)
    parser.add_argument("--h5_atac_dir", type=Path, default=Path("input/atac"))
    parser.add_argument("--atac_feats", type=str, default=None)
    parser.add_argument("--atac_peak_bin", type=int, default=200)
    parser.add_argument("--h5_gex_dir", type=Path, default=Path("input/gex"))
    parser.add_argument("--h5_mapmy_dir", type=Path, default=Path("input/mapmycells"))
    parser.add_argument("--default_h5_load", type=str2bool, default=False)
    parser.add_argument("--scvi_epochs", type=int, default=200)
    parser.add_argument("--scvi_plots", type=str2bool, default=True)
    parser.add_argument("--scvi_model", type=str2bool, default=True)
    parser.add_argument("--multi_epochs", type=int, default=200)
    parser.add_argument("--multi_plots", type=str2bool, default=True)
    parser.add_argument("--multi_model", type=str2bool, default=True)
    parser.add_argument("--shared_hidden_n", type=int, default=128)
    parser.add_argument("--shared_hidden_layers", type=int, default=2)
    parser.add_argument("--shared_latent_n", type=int, default=30)
    parser.add_argument("--shared_dropout_rate", type=float, default=0.1)
    parser.add_argument("--shared_validation_size", type=float, default=0.1)
    parser.add_argument("--shared_batch_size", type=int, default=128)
    parser.add_argument("--scvi_learning_rate", type=float, default=1e-3)
    parser.add_argument("--multivi_learning_rate", type=float, default=1e-3)
    parser.add_argument("--anvi_learning_rate", type=float, default=1e-3)
    parser.add_argument("--scvi_kl_weight", type=float, default=None)
    parser.add_argument("--multi_kl_weight", type=float, default=None)
    parser.add_argument("--scvi_n_epochs_kl_warmup", type=int, default=None)
    parser.add_argument("--multi_n_epochs_kl_warmup", type=int, default=None)
    parser.add_argument("--scvi_weight_decay", type=float, default=None)
    parser.add_argument("--multi_weight_decay", type=float, default=None)
    parser.add_argument("--scvi_early_stopping_monitor", type=str, default=None)
    parser.add_argument("--multi_early_stopping_monitor", type=str, default=None)
    parser.add_argument("--scvi_early_stopping_patience", type=int, default=None)
    parser.add_argument("--multi_early_stopping_patience", type=int, default=None)
    parser.add_argument("--scvi_early_stopping_min_delta", type=float, default=None)
    parser.add_argument("--multi_early_stopping_min_delta", type=float, default=None)
    parser.add_argument("--scvi_early_stopping_warmup_epochs", type=int, default=None)
    parser.add_argument("--multi_early_stopping_warmup_epochs", type=int, default=None)
    parser.add_argument("--scvi_early_stopping_mode", type=str, default=None)
    parser.add_argument("--multi_early_stopping_mode", type=str, default=None)
    parser.add_argument("--scvi_reduce_lr_on_plateau", type=str2bool, default=None)
    parser.add_argument("--multi_reduce_lr_on_plateau", type=str2bool, default=None)
    parser.add_argument("--output_dir", type=Path, default=Path("output"))
    parser.add_argument("--mapmy_annotation", type=str, default="supertype_name")
    parser.add_argument("--mapmy_barcode", type=str, default="cell_id")
    parser.add_argument("--mapmy_prob", type=str, default=None)
    parser.add_argument("--mapmy_prob_threshold", type=float, default=0.95)
    parser.add_argument("--mapmy_count_threshold", type=int, default=50)
    parser.add_argument("--use_cell_type_covar", type=str2bool, default=False)
    parser.add_argument("--cell_type_covar_unmod", type=str2bool, default=False)
    parser.add_argument("--anvi_epoch", type=int, default=50)
    parser.add_argument("--anvi_plots", type=str2bool, default=True)
    parser.add_argument("--anvi_model", type=str2bool, default=True)
    parser.add_argument("--anvi_kl_weight", type=float, default=None)
    parser.add_argument("--anvi_n_epochs_kl_warmup", type=int, default=None)
    parser.add_argument("--anvi_weight_decay", type=float, default=None)
    parser.add_argument("--anvi_early_stopping_monitor", type=str, default=None)
    parser.add_argument("--anvi_early_stopping_patience", type=int, default=None)
    parser.add_argument("--anvi_early_stopping_min_delta", type=float, default=None)
    parser.add_argument("--anvi_early_stopping_warmup_epochs", type=int, default=None)
    parser.add_argument("--anvi_early_stopping_mode", type=str, default=None)
    parser.add_argument("--neighbors_k", type=int, default=30)
    parser.add_argument("--knn_distance", type=str, choices=("cosine", "euclidean"), default="cosine")
    parser.add_argument("--neighbors_metric", type=str, default=None, help=argparse.SUPPRESS)
    parser.add_argument("--leiden_resolution", type=float, default=0.8)
    parser.add_argument("--leiden_iterations", type=int, default=4)
    parser.add_argument("--umap_min_dist", type=float, default=0.3)
    parser.add_argument("--umap_spread", type=float, default=1.0)
    parser.add_argument("--umap_n_components", type=_parse_umap_components, default=2)
    parser.add_argument("--umap_rand", type=int, default=4242)
    parser.add_argument("--tsne_perplexity", type=float, default=30.0)
    parser.add_argument("--cluster_metrics", type=str2bool, default=True)
    parser.add_argument("--embedding_point_size", type=float, default=18.0)
    parser.add_argument("--embedding_alpha", type=float, default=1.0)
    parser.add_argument("--embedding_labels", type=str2bool, default=True)
    parser.add_argument("--plot_font", type=str, default="Helvetica")
    parser.add_argument("--concat_log", type=str2bool, default=True)
    parser.add_argument("--de_disable", type=str2bool, default=False)
    parser.add_argument("--de_clust_rest", type=str2bool, default=True)
    parser.add_argument(
        "--de_latent_mode",
        choices=["change", "vanilla", "bayes"],
        default="change",
        help="Differential expression mode for scvi latent DE (vanilla, change, or bayes).",
    )
    parser.add_argument(
        "--de_batch_corr_clust_rest",
        type=str2bool,
        default=False,
        help="Enable scvi latent DE batch correction for cluster-vs-rest comparisons.",
    )
    parser.add_argument(
        "--de_batch_corr_per_clust",
        type=str2bool,
        default=False,
        help="Enable scvi latent DE batch correction for per-cluster sample comparisons.",
    )
    parser.add_argument(
        "--de_batch_corr_scran_like",
        type=str2bool,
        default=False,
        help="Enable scvi latent DE batch correction for scran-like cluster pair comparisons.",
    )
    parser.add_argument(
        "--de_delta",
        type=float,
        default=0.25,
        help="Minimal biologically meaningful effect size for scvi latent DE (must be non-negative).",
    )
    parser.add_argument("--sample_num", type=int, default=None)
    parser.add_argument("--sample_strings", nargs="*", default=None)
    parser.add_argument("--de_per_cluster", type=str2bool, default=True)
    parser.add_argument("--de_scran_like", type=str2bool, default=False)
    parser.add_argument("--de_scran_workers", type=int, default=1)
    parser.add_argument("--design_covars", type=str, default=None)
    parser.add_argument("--batch_key_def", type=str, default=None)
    parser.add_argument("--reenter_scvi", "--reenter-scvi", dest="reenter_scvi", type=Path, default=None)
    parser.add_argument("--reenter_multi", "--reenter-multi", dest="reenter_multi", type=Path, default=None)
    parser.add_argument("--reenter_anvi", "--reenter-anvi", dest="reenter_anvi", type=Path, default=None)
    parser.add_argument("--reenter_infer", "--reenter-infer", dest="reenter_infer", type=Path, default=None)
    parser.add_argument("--reenter_clust", "--reenter-clust", dest="reenter_clust", type=Path, default=None)
    parser.add_argument("--combine_clusters", type=str, default=None)
    parser.add_argument(
        "--select_model",
        type=str,
        choices=("scvi", "scanvi", "multivi", "scvi_scanvi"),
        default="scvi",
    )
    parser.add_argument(
        "--choose_inference",
        type=str,
        choices=("scvi", "scanvi", "multivi", "scvi_scanvi"),
        default="scvi",
    )
    parser.add_argument("--seed", type=int, default=4242)
    parser.add_argument("--use_gpu", type=str2bool, default=None)
    parser.add_argument("--debugging", type=str2bool, default=False)
    parser.add_argument("--prefix", type=str, default=None)
    parser.add_argument("--fast_run", type=str2bool, default=False)

    return parser


def _ensure_model_availability(args: argparse.Namespace) -> None:
    if args.combine_clusters and not args.reenter_clust:
        raise ValueError("--combine_clusters requires --reenter_clust with a post-clustering AnnData path.")

    if args.reenter_clust and not (args.reenter_anvi or args.reenter_multi or args.reenter_scvi):
        raise ValueError(
            "--reenter_clust requires --reenter_anvi, --reenter_multi, or --reenter_scvi to supply a model."
        )
    if args.reenter_infer and not (args.reenter_anvi or args.reenter_multi or args.reenter_scvi):
        raise ValueError(
            "--reenter_infer requires --reenter_anvi, --reenter_multi, or --reenter_scvi to supply a model."
        )
    if (args.reenter_clust or args.reenter_infer) and args.choose_inference == "scvi_scanvi":
        raise ValueError(
            "Reentry modes support a single inference branch; choose 'scvi', 'scanvi', or 'multivi'."
        )

    will_train_scvi = args.select_model in {"scvi", "scvi_scanvi"}
    will_train_scanvi = args.select_model in {"scanvi", "scvi_scanvi"}
    will_train_multivi = args.select_model == "multivi"

    has_reenter_scvi = args.reenter_scvi is not None
    has_reenter_scanvi = args.reenter_anvi is not None
    has_reenter_multivi = args.reenter_multi is not None

    needs_scvi = args.choose_inference in {"scvi", "scvi_scanvi"}
    needs_scanvi = args.choose_inference in {"scanvi", "scvi_scanvi"}
    needs_multivi = args.choose_inference == "multivi"

    if needs_scvi and not (will_train_scvi or has_reenter_scvi):
        raise ValueError(
            "Inference mode 'scvi' requested but neither training nor reentry will provide an scVI model."
        )
    if needs_scanvi and not (will_train_scanvi or has_reenter_scanvi):
        raise ValueError(
            "Inference mode 'scanvi' requested but neither training nor reentry will provide an scANVI model."
        )
    if needs_multivi and not (will_train_multivi or has_reenter_multivi):
        raise ValueError(
            "Inference mode 'multivi' requested but neither training nor reentry will provide a multiVI model."
        )


def main(argv: Optional[Sequence[str]] = None) -> None:
    parser = build_argument_parser()
    args = parser.parse_args(argv)
    provided_args = list(argv) if argv is not None else sys.argv[1:]
    choose_specified = any(arg.startswith("--choose_inference") for arg in provided_args)
    if not choose_specified:
        default_inference = {
            "scvi": "scvi",
            "scanvi": "scanvi",
            "multivi": "multivi",
            "scvi_scanvi": "scvi_scanvi",
        }
        args.choose_inference = default_inference.get(args.select_model, args.choose_inference)
    args.atac_feats = _parse_atac_feats(args.atac_feats)
    sample_strings = _validate_samples(args)
    _ensure_model_availability(args)
    if args.de_scran_like and args.de_scran_workers <= 0:
        parser.error("--de_scran_workers must be a positive integer when --de_scran_like is enabled.")
    try:
        combine_groups = _parse_combine_clusters(args.combine_clusters) if args.combine_clusters else None
    except ValueError as exc:
        parser.error(str(exc))
    try:
        design_spec = parse_design_covariates(args.design_covars)
    except DesignMatrixParseError as exc:
        parser.error(str(exc))
    design_covariate_keys: Optional[list[str]] = None
    if args.embedding_point_size <= 0:
        parser.error("--embedding_point_size must be greater than 0.")
    if not 0.0 <= args.embedding_alpha <= 1.0:
        parser.error("--embedding_alpha must be between 0 and 1.")
    if args.shared_validation_size is not None and args.shared_validation_size >= 1.0:
        parser.error("--shared_validation_size must be less than 1.0.")
    if args.shared_validation_size is None or args.shared_validation_size <= 0.0:
        shared_validation_size: Optional[float] = None
    else:
        shared_validation_size = args.shared_validation_size

    matplotlib.rcParams["font.family"] = args.plot_font
    sans_family = matplotlib.rcParams.get("font.sans-serif", [])
    if isinstance(sans_family, str):
        sans_family = [sans_family]
    if args.plot_font not in sans_family:
        matplotlib.rcParams["font.sans-serif"] = [args.plot_font, *sans_family]

    outputs = OutputPaths(args.output_dir.resolve())
    log_manager = LogManager(outputs, concat=args.concat_log)
    pipeline_logger = log_manager.get_logger("pipeline")

    base_dir = Path(__file__).resolve().parent

    if args.save_cli:
        save_cli_invocation(outputs, sys.argv if argv is None else list(argv))

    set_random_seeds(args.seed)

    state = PipelineState(outputs=outputs)
    scvi_model = None
    multivi_model = None
    scanvi_model = None
    cell_type_categories: Optional[CellTypeCategories] = None

    select_model = args.select_model
    use_scvi_pipeline = select_model in {"scvi", "scvi_scanvi"}
    use_scanvi_pipeline = select_model in {"scanvi", "scvi_scanvi"}
    use_multivi_pipeline = select_model == "multivi"
    should_train_scvi = args.reenter_scvi is None and use_scvi_pipeline
    should_train_multivi = args.reenter_multi is None and use_multivi_pipeline
    should_train_scanvi = args.reenter_anvi is None and use_scanvi_pipeline
    require_scvi_for_scanvi = select_model == "scvi_scanvi"

    pipeline_prefix = compose_prefix(args.prefix, args.select_model)

    def stage_prefix_for(stage: str) -> Optional[str]:
        stage_key = stage
        if args.select_model == "scvi_scanvi" and stage in {"scvi", "scanvi"}:
            stage_key = f"{args.select_model}_{stage}"
        return compose_prefix(args.prefix, stage_key)

    batch_key: Optional[str] = args.batch_key_def

    def ensure_design_covariates_applied() -> None:
        nonlocal design_covariate_keys, batch_key, cell_type_categories
        need_covariates = bool(design_spec) or args.use_cell_type_covar
        if not need_covariates or design_covariate_keys is not None:
            return
        if state.rna is None:
            return
        design_logger = log_manager.get_logger("design")
        if design_spec:
            assignments, _ = build_design_matrix(
                barcodes=state.rna.obs_names.tolist(),
                covariates=design_spec,
                logger=design_logger,
            )
        else:
            index = pd.Index(state.rna.obs_names.tolist(), name="barcode")
            assignments = pd.DataFrame(index=index)
        assignments = assignments.copy()

        if args.use_cell_type_covar:
            if cell_type_categories is None:
                cell_type_categories = load_mapmy_cell_type_categories(
                    directory=args.h5_mapmy_dir,
                    barcode_column=args.mapmy_barcode,
                    logger=design_logger,
                    map_categories=not args.cell_type_covar_unmod,
                )
            cat_df = cell_type_categories.dataframe
            lookup = cat_df.set_index(cell_type_categories.barcode_column)[cell_type_categories.category_column]
            aligned = lookup.reindex(assignments.index)
            missing = int(aligned.isna().sum())
            if args.cell_type_covar_unmod:
                counts = aligned.dropna().value_counts().sort_values(ascending=False)
                categories = counts.index.tolist()
                assignments["Category"] = pd.Categorical(aligned, categories=categories, ordered=True)
                if missing > 0:
                    design_logger.info(
                        "Cell type covariate missing for %d barcodes; left unassigned.",
                        missing,
                    )
            else:
                filled = aligned.fillna("other")
                counts = filled.value_counts().sort_values(ascending=False)
                categories = counts.index.tolist()
                assignments["Category"] = pd.Categorical(filled, categories=categories, ordered=True)
                if missing > 0:
                    design_logger.info(
                        "Cell type covariate missing for %d barcodes; assigned to 'other'.",
                        missing,
                    )
            design_logger.info(
                "Added MapMyCells Category covariate (%d categories).",
                len(categories),
            )

        if assignments.shape[1] == 0:
            design_logger.info("No design covariates to apply.")
            return

        design_matrix = pd.get_dummies(assignments.astype(str), prefix_sep="_", dtype=np.int8)
        design_covariate_keys = apply_assignments_to_data(
            assignments=assignments,
            rna=state.rna,
            atac=state.atac,
            mdata=state.mdata,
        )
        matrix_path = save_design_matrix(design_matrix, outputs, args.prefix)
        design_logger.info(
            "Applied design covariates %s; saved design matrix to %s.",
            ", ".join(design_covariate_keys),
            matrix_path,
        )
        state.rna.uns["design_covariates"] = design_covariate_keys
        if state.atac is not None:
            state.atac.uns["design_covariates"] = design_covariate_keys
        if state.mdata is not None:
            state.mdata.uns["design_covariates"] = design_covariate_keys
        if batch_key and batch_key not in design_covariate_keys:
            design_logger.error(
                "Requested batch covariate '%s' not among parsed design covariates %s.",
                batch_key,
                ", ".join(design_covariate_keys),
            )
            raise ValueError(f"--batch_key_def '{batch_key}' not found in design covariates.")
        if batch_key:
            design_covariate_keys = [key for key in design_covariate_keys if key != batch_key]

    try:
        reentry_label = args.choose_inference
        if args.reenter_clust:
            pipeline_logger.info("Reentering pipeline at clustering/DE stage using %s.", args.reenter_clust)
            downstream_adata = load_data_object(args.reenter_clust)
            if not isinstance(downstream_adata, AnnData):
                raise TypeError("Reentry DE object must be an AnnData file.")
            latent_key = downstream_adata.uns.get("latent_key")
            if latent_key is None:
                raise ValueError("Reentry data object missing 'latent_key' in .uns.")
            label = reentry_label
            state.inference_results[label] = InferenceResult(
                adata=downstream_adata,
                latent_key=latent_key,
                latent_csv=outputs.cluster_data / f"{slugify(latent_key)}.csv",
                predictions_csv=None,
            )
        if args.reenter_infer:
            pipeline_logger.info("Reentering pipeline at inference stage using %s.", args.reenter_infer)
            inference_adata = load_data_object(args.reenter_infer)
            if not isinstance(inference_adata, AnnData):
                raise TypeError("Reentry inference object must be an AnnData file.")
            latent_key = inference_adata.uns.get("latent_key")
            if latent_key is None:
                raise ValueError("Reentry inference object missing 'latent_key' in .uns.")
            label = reentry_label
            state.inference_results[label] = InferenceResult(
                adata=inference_adata,
                latent_key=latent_key,
                latent_csv=outputs.cluster_data / f"{slugify(latent_key)}.csv",
                predictions_csv=None,
            )
        if args.reenter_multi:
            pipeline_logger.info("Loading multiVI model from %s.", args.reenter_multi)
            multivi_model = load_multivi(args.reenter_multi, mdata=None, use_gpu=args.use_gpu)
            state.multivi_result = MultiVITrainingResult(
                model=multivi_model,
                history=multivi_model.get_epoch_metrics(),
                history_path=args.reenter_multi / "history.csv",
                figure_path=None,
                model_dir=args.reenter_multi,
            )
            mdata = multivi_model.adata if isinstance(multivi_model.adata, MuData) else None
            state.mdata = mdata
            if mdata is not None and "rna" in mdata.mod:
                state.rna = mdata.mod["rna"]
            if mdata is not None and "atac" in mdata.mod:
                state.atac = mdata.mod["atac"]
            ensure_design_covariates_applied()

        if args.reenter_scvi:
            pipeline_logger.info("Loading scVI model from %s.", args.reenter_scvi)
            scvi_model = load_scvi(args.reenter_scvi, adata=None, use_gpu=args.use_gpu)
            scvi_history = scvi_model.get_epoch_metrics()
            if not isinstance(scvi_history, pd.DataFrame):
                scvi_history = pd.DataFrame(scvi_history)
            state.scvi_result = SCVITrainingResult(
                model=scvi_model,
                adata=scvi_model.adata,
                history=scvi_history,
                history_path=args.reenter_scvi / "history.csv",
                figure_path=None,
                model_dir=args.reenter_scvi,
            )
            if state.rna is None:
                state.rna = scvi_model.adata

        if args.reenter_anvi:
            pipeline_logger.info("Loading scANVI model from %s.", args.reenter_anvi)
            scanvi_model = load_scanvi(args.reenter_anvi, adata=None, use_gpu=args.use_gpu)
            scanvi_history = scanvi_model.get_epoch_metrics()
            if not isinstance(scanvi_history, pd.DataFrame):
                scanvi_history = pd.DataFrame(scanvi_history)
            state.scanvi_result = ScanVIResult(
                model=scanvi_model,
                adata=scanvi_model.adata,
                history=scanvi_history,
                history_path=args.reenter_anvi / "history.csv",
                figure_path=None,
                model_dir=args.reenter_anvi,
            )
            if state.rna is None:
                state.rna = scanvi_model.adata

        training_needed = should_train_multivi or should_train_scvi or should_train_scanvi
        need_data = state.rna is None and training_needed
        if need_data:
            pipeline_logger.info("Inspecting input H5 files.")
            summaries = inspect_h5_files(
                args.h5_atac_dir,
                args.h5_gex_dir,
                log_manager.get_logger("inspect"),
                require_atac=use_multivi_pipeline,
            )
            atac_files = [summary.path for summary in summaries["atac"]]
            gex_files = [summary.path for summary in summaries["gex"]]

            if use_multivi_pipeline:
                pipeline_logger.info("Preparing MuData object.")
                mdata, gex, atac = prepare_mudata(
                    atac_files=atac_files,
                    gex_files=gex_files,
                    logger=log_manager.get_logger("prep"),
                    default_loader=args.default_h5_load,
                    seed=args.seed,
                    peak_bin_size=args.atac_peak_bin if args.atac_peak_bin > 0 else None,
                )

                if args.fast_run:
                    fast_logger = log_manager.get_logger("fast_run")
                    fast_logger.info(
                        "Applying fast-run subsampling (<=%d barcodes per source, %d features per modality).",
                        100,
                        100,
                    )
                    try:
                        mdata, gex, atac = apply_fast_run(
                            mdata=mdata,
                            logger=fast_logger,
                            seed=args.seed,
                        )
                    except FastRunError as exc:
                        fast_logger.error("Fast-run preprocessing failed: %s", exc)
                        raise

                state.mdata = mdata
                state.rna = gex
                state.atac = atac

                ensure_design_covariates_applied()

                save_prefiltered_modalities(
                    rna=gex,
                    atac=atac,
                    outputs=outputs,
                    prefix=pipeline_prefix,
                    logger=log_manager.get_logger("prefilter"),
                )

                if args.atac_feats is not None:
                    desired = args.atac_feats
                    fallback = gex.n_vars
                    feature_logger = log_manager.get_logger("features")
                    feature_logger.info(
                        "Selecting ATAC variable features (target=%s, fallback gene count=%d).",
                        "Inf" if math.isinf(desired) else int(desired),
                        fallback,
                    )
                    atac_filtered, _ = select_variable_atac_features(atac, desired, fallback, feature_logger)
                    mdata.mod["atac"] = atac_filtered
                    mdata.update()
                    state.atac = atac_filtered

                save_data_object(mdata, outputs, "preprocessed", pipeline_prefix, log_manager.get_logger("prep"))
            else:
                if atac_files:
                    pipeline_logger.info(
                        "ATAC inputs detected but select_model=%s; proceeding with RNA-only processing.",
                        args.select_model,
                    )
                gex = prepare_gex_only(
                    gex_files=gex_files,
                    logger=log_manager.get_logger("prep"),
                    default_loader=args.default_h5_load,
                    seed=args.seed,
                )
                state.mdata = None
                state.rna = gex
                state.atac = None

                ensure_design_covariates_applied()
                save_data_object(gex, outputs, "preprocessed", pipeline_prefix, log_manager.get_logger("prep"))
        if design_covariate_keys is None and (design_spec or args.use_cell_type_covar):
            ensure_design_covariates_applied()

        if should_train_multivi:
            if state.mdata is None:
                raise RuntimeError("MuData object missing for multiVI training.")
            pipeline_logger.info("Training multiVI.")
            state.multivi_result = train_multivi(
                mdata=state.mdata,
                outputs=outputs,
                epochs=args.multi_epochs,
                seed=args.seed,
                logger=log_manager.get_logger("multivi"),
                prefix=stage_prefix_for("multivi"),
                save_plots=args.multi_plots,
                save_model_summary=args.multi_model,
                use_gpu=args.use_gpu,
                batch_key=batch_key or "source_file",
                categorical_covariate_keys=design_covariate_keys,
                n_hidden=args.shared_hidden_n,
                n_layers=args.shared_hidden_layers,
                n_latent=args.shared_latent_n,
                dropout_rate=args.shared_dropout_rate,
                kl_weight=args.multi_kl_weight,
                n_epochs_kl_warmup=args.multi_n_epochs_kl_warmup,
                weight_decay=args.multi_weight_decay,
                early_stopping_monitor=args.multi_early_stopping_monitor,
                early_stopping_patience=args.multi_early_stopping_patience,
                early_stopping_min_delta=args.multi_early_stopping_min_delta,
                early_stopping_warmup_epochs=args.multi_early_stopping_warmup_epochs,
                early_stopping_mode=args.multi_early_stopping_mode,
                reduce_lr_on_plateau=args.multi_reduce_lr_on_plateau,
                learning_rate=args.multivi_learning_rate,
                batch_size=args.shared_batch_size,
                validation_size=shared_validation_size,
            )
            multivi_model = state.multivi_result.model
        elif state.multivi_result is not None:
            multivi_model = state.multivi_result.model

        if should_train_scvi:
            if state.rna is None:
                raise RuntimeError("RNA AnnData missing for scVI training.")
            pipeline_logger.info("Training scVI.")
            state.scvi_result = train_scvi(
                rna=state.rna,
                outputs=outputs,
                epochs=args.scvi_epochs,
                seed=args.seed,
                logger=log_manager.get_logger("scvi"),
                prefix=stage_prefix_for("scvi"),
                save_plots=args.scvi_plots,
                save_model_summary=args.scvi_model,
                use_gpu=args.use_gpu,
                categorical_covariate_keys=design_covariate_keys,
                batch_key=batch_key or "source_file",
                n_hidden=args.shared_hidden_n,
                n_layers=args.shared_hidden_layers,
                n_latent=args.shared_latent_n,
                dropout_rate=args.shared_dropout_rate,
                kl_weight=args.scvi_kl_weight,
                n_epochs_kl_warmup=args.scvi_n_epochs_kl_warmup,
                weight_decay=args.scvi_weight_decay,
                reduce_lr_on_plateau=args.scvi_reduce_lr_on_plateau,
                early_stopping_monitor=args.scvi_early_stopping_monitor,
                early_stopping_patience=args.scvi_early_stopping_patience,
                early_stopping_min_delta=args.scvi_early_stopping_min_delta,
                early_stopping_warmup_epochs=args.scvi_early_stopping_warmup_epochs,
                early_stopping_mode=args.scvi_early_stopping_mode,
                learning_rate=args.scvi_learning_rate,
                batch_size=args.shared_batch_size,
                validation_size=shared_validation_size,
            )
            scvi_model = state.scvi_result.model
        elif state.scvi_result is not None:
            scvi_model = state.scvi_result.model

        if should_train_scanvi:
            base_scvi_model: Optional[scvi.model.SCVI]
            if scvi_model is not None and (require_scvi_for_scanvi or args.reenter_scvi is not None):
                base_scvi_model = scvi_model
            else:
                base_scvi_model = None
            if require_scvi_for_scanvi and base_scvi_model is None:
                raise RuntimeError("Requested scvi_scanvi workflow requires an scVI model.")
            if state.rna is None:
                raise RuntimeError("RNA AnnData missing for scANVI fine tuning.")
            annotations = load_mapmy_annotations(
                directory=args.h5_mapmy_dir,
                annotation_column=args.mapmy_annotation,
                barcode_column=args.mapmy_barcode,
                probability_column=args.mapmy_prob,
                probability_threshold=args.mapmy_prob_threshold,
                count_threshold=args.mapmy_count_threshold,
                logger=log_manager.get_logger("mapmy"),
            )
            pipeline_logger.info("Fine-tuning scANVI.")
            state.scanvi_result = fine_tune_scanvi(
                rna=state.rna,
                annotations=annotations,
                outputs=outputs,
                epochs=args.anvi_epoch,
                seed=args.seed,
                logger=log_manager.get_logger("scanvi"),
                prefix=stage_prefix_for("scanvi"),
                save_plots=args.anvi_plots,
                save_model_summary=args.anvi_model,
                use_gpu=args.use_gpu,
                batch_key=batch_key or "source_file",
                categorical_covariate_keys=design_covariate_keys,
                n_hidden=args.shared_hidden_n,
                n_layers=args.shared_hidden_layers,
                n_latent=args.shared_latent_n,
                dropout_rate=args.shared_dropout_rate,
                kl_weight=args.anvi_kl_weight,
                n_epochs_kl_warmup=args.anvi_n_epochs_kl_warmup,
                weight_decay=args.anvi_weight_decay,
                early_stopping_monitor=args.anvi_early_stopping_monitor,
                early_stopping_patience=args.anvi_early_stopping_patience,
                early_stopping_min_delta=args.anvi_early_stopping_min_delta,
                early_stopping_warmup_epochs=args.anvi_early_stopping_warmup_epochs,
                early_stopping_mode=args.anvi_early_stopping_mode,
                learning_rate=args.anvi_learning_rate,
                batch_size=args.shared_batch_size,
                validation_size=shared_validation_size,
                base_scvi=base_scvi_model,
            )
            scanvi_model = state.scanvi_result.model
        elif state.scanvi_result is not None:
            scanvi_model = state.scanvi_result.model

        ensure_design_covariates_applied()

        if state.multivi_result is not None:
            multivi_model = state.multivi_result.model
        if state.scvi_result is not None:
            scvi_model = state.scvi_result.model
        if state.scanvi_result is not None:
            scanvi_model = state.scanvi_result.model

        if args.choose_inference == "scvi_scanvi":
            inference_sequence = ["scvi", "scanvi"]
        else:
            inference_sequence = [args.choose_inference]

        model_lookup: dict[str, Optional[scvi.model.base.BaseModelClass]] = {
            "scvi": scvi_model,
            "multivi": multivi_model,
            "scanvi": scanvi_model,
        }

        for label in inference_sequence:
            model = model_lookup.get(label)
            if model is None:
                raise RuntimeError(
                    f"No trained or loaded model available for '{label}' inference; check training flags or reentry options."
                )
            reuse = state.inference_results.get(label)
            _execute_inference_branch(
                label=label,
                model=model,
                args=args,
                outputs=outputs,
                log_manager=log_manager,
                state=state,
                sample_strings=sample_strings,
                branch_prefix=stage_prefix_for(label),
                reuse_inference=reuse,
                combine_groups=combine_groups,
            )

        if args.debugging:
            debug_logger = log_manager.get_logger("debug")
            if state.mdata is not None:
                summary = debugging.summarize_mudata(state.mdata)
                debug_path = outputs.log / "mudata_summary.json"
                debugging.export_summary(summary, debug_path)
                debug_logger.info("Exported MuData summary to %s", debug_path)
            for label, inference_result in state.inference_results.items():
                summary = debugging.summarize_anndata(inference_result.adata)
                debug_path = outputs.log / f"adata_summary_{label}.json"
                debugging.export_summary(summary, debug_path)
                debug_logger.info("Exported AnnData summary for %s inference to %s", label, debug_path)

        if args.de_disable:
            pipeline_logger.info("Differential expression disabled; skipping DE stage.")

        pipeline_logger.info("Pipeline completed successfully.")
    except Exception as exc:  # pragma: no cover - defensive
        pipeline_logger.exception("Pipeline failed: %s", exc)
        raise


if __name__ == "__main__":
    main()
