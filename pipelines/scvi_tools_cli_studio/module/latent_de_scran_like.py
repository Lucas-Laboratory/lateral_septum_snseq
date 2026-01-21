"""Pairwise scran-like differential expression on latent representation."""

from __future__ import annotations

import inspect
import logging
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import dataclass
from itertools import combinations
from pathlib import Path
from typing import Dict, List, Optional

import numpy as np
import pandas as pd
import scvi

from de_utils import add_empirical_pvals, slugify
from utils import OutputPaths, apply_prefix, apply_suffix


@dataclass
class ScranLikeComparison:
    cluster1: str
    cluster2: str
    path: Path
    dataframe: pd.DataFrame


@dataclass
class ScranLikeSummary:
    cluster: str
    metric: str
    path: Path
    dataframe: pd.DataFrame


@dataclass
class ScranLikeDEResult:
    comparisons: List[ScranLikeComparison]
    summaries: List[ScranLikeSummary]


def _validate_mode(mode: str) -> str:
    normalized = mode.lower()
    valid_modes = {"vanilla", "change", "bayes"}
    if normalized not in valid_modes:
        raise ValueError(f"Invalid latent DE mode '{mode}'; expected one of {sorted(valid_modes)}.")
    return normalized


def differential_expression_scran_like(
    model: scvi.model.base.BaseModelClass,
    cluster_key: str,
    outputs: OutputPaths,
    logger: logging.Logger,
    mode: str,
    batch_correction: bool,
    delta: float,
    prefix: Optional[str] = None,
    suffix: Optional[str] = None,
    workers: int = 1,
) -> ScranLikeDEResult:
    outputs.ensure()
    adata = model.adata
    if cluster_key not in adata.obs:
        raise ValueError(f"Cluster key '{cluster_key}' not present in AnnData observations.")

    normalized_mode = _validate_mode(mode)
    if delta < 0.0:
        raise ValueError(f"Delta must be non-negative; received {delta}.")

    de_params = inspect.signature(model.differential_expression).parameters

    cluster_series = adata.obs[cluster_key].astype(str)
    clusters = sorted(cluster_series.unique())

    if workers <= 0:
        raise ValueError("workers must be a positive integer.")

    comparisons: List[ScranLikeComparison] = []
    summaries: List[ScranLikeSummary] = []

    summary_store: Dict[str, Dict[str, Dict[str, pd.Series]]] = {
        "lfc_mean": defaultdict(dict),
        "fdr": defaultdict(dict),
        "prob_not": defaultdict(dict),
        "pct_diff": defaultdict(dict),
    }

    def _run_pair(pair: tuple[str, str]):
        cluster1, cluster2 = pair
        idx1 = np.where(cluster_series == cluster1)[0]
        idx2 = np.where(cluster_series == cluster2)[0]
        if len(idx1) == 0 or len(idx2) == 0:
            logger.warning(
                "Skipping scran-like comparison %s vs %s due to insufficient cells (%d vs %d).",
                cluster1,
                cluster2,
                len(idx1),
                len(idx2),
            )
            return None

        logger.info(
            "Running scran-like latent DE comparison %s vs %s (mode=%s, delta=%.3f, batch_correction=%s, cells=%d vs %d).",
            cluster1,
            cluster2,
            normalized_mode,
            delta,
            batch_correction,
            len(idx1),
            len(idx2),
        )
        subset_indices = np.concatenate([idx1, idx2])
        pair_adata = adata[subset_indices].copy()
        local_idx1 = list(range(len(idx1)))
        local_idx2 = list(range(len(idx1), len(subset_indices)))

        kwargs = {
            "adata": pair_adata,
            "idx1": local_idx1,
            "idx2": local_idx2,
            "mode": normalized_mode,
            "all_stats": True,
            "batch_correction": batch_correction,
        }
        if "delta" in de_params:
            kwargs["delta"] = delta
        else:
            logger.warning(
                "scvi differential_expression signature missing 'delta'; proceeding with library default."
            )
        # Suppress scvi's progress bar to avoid tqdm_asyncio state issues in threaded runs.
        kwargs["silent"] = True

        df = model.differential_expression(**kwargs)
        df = df.rename_axis("gene").reset_index()
        df["cluster1"] = cluster1
        df["cluster2"] = cluster2
        df = add_empirical_pvals(df)

        base_name = apply_prefix(
            f"scran_like_cluster_{slugify(cluster1)}_vs_{slugify(cluster2)}_latent",
            prefix,
        )
        filename = f"{apply_suffix(base_name, suffix)}.csv"
        path = outputs.de_scran_like_latent / filename
        df.to_csv(path, index=False)
        logger.info("Saved scran-like latent DE for %s vs %s to %s", cluster1, cluster2, path)

        indexed = df.set_index("gene")
        for column in ("lfc_mean", "is_de_fdr_0.05", "proba_not_de", "non_zeros_proportion1", "non_zeros_proportion2"):
            if column not in indexed.columns:
                raise KeyError(f"Expected column '{column}' in differential expression results.")

        series_lfc = indexed["lfc_mean"].copy()
        series_fdr = indexed["is_de_fdr_0.05"].copy()
        series_prob = indexed["proba_not_de"].copy()
        series_pct = (indexed["non_zeros_proportion1"] - indexed["non_zeros_proportion2"]).copy()

        comparison = ScranLikeComparison(cluster1=cluster1, cluster2=cluster2, path=path, dataframe=df)
        metrics = {
            "lfc_mean": series_lfc,
            "fdr": series_fdr,
            "prob_not": series_prob,
            "pct_diff": series_pct,
        }
        return comparison, cluster1, cluster2, metrics

    pair_results: List[tuple[ScranLikeComparison, str, str, Dict[str, pd.Series]]] = []
    pairs = list(combinations(clusters, 2))
    if workers == 1 or len(pairs) <= 1:
        for pair in pairs:
            result = _run_pair(pair)
            if result is not None:
                pair_results.append(result)
    else:
        with ThreadPoolExecutor(max_workers=workers) as executor:
            future_map = {executor.submit(_run_pair, pair): pair for pair in pairs}
            for future in as_completed(future_map):
                result = future.result()
                if result is not None:
                    pair_results.append(result)

    for comparison, cluster1, cluster2, metrics in pair_results:
        comparisons.append(comparison)

        series_lfc = metrics["lfc_mean"]
        series_fdr = metrics["fdr"]
        series_prob = metrics["prob_not"]
        series_pct = metrics["pct_diff"]

        summary_store["lfc_mean"][cluster1][cluster2] = series_lfc
        summary_store["fdr"][cluster1][cluster2] = series_fdr
        summary_store["prob_not"][cluster1][cluster2] = series_prob
        summary_store["pct_diff"][cluster1][cluster2] = series_pct

        summary_store["lfc_mean"][cluster2][cluster1] = -series_lfc
        summary_store["fdr"][cluster2][cluster1] = series_fdr
        summary_store["prob_not"][cluster2][cluster1] = series_prob
        summary_store["pct_diff"][cluster2][cluster1] = -series_pct

    for metric, cluster_map in summary_store.items():
        for cluster, comparator_map in cluster_map.items():
            if not comparator_map:
                continue
            gene_index = sorted({gene for series in comparator_map.values() for gene in series.index})
            summary_df = pd.DataFrame(index=gene_index)
            for comparator, series in sorted(comparator_map.items(), key=lambda item: item[0]):
                summary_df[comparator] = series.reindex(gene_index)
            summary_df = summary_df.sort_index()

            base_name = apply_prefix(
                f"scran_like_de_{metric}_cluster_{slugify(cluster)}",
                prefix,
            )
            filename = f"{apply_suffix(base_name, suffix)}.csv"
            path = outputs.de_scran_like_summary / filename
            summary_df.to_csv(path)
            summaries.append(
                ScranLikeSummary(
                    cluster=cluster,
                    metric=metric,
                    path=path,
                    dataframe=summary_df,
                )
            )
            logger.info(
                "Saved scran-like summary (%s) for cluster '%s' with %d comparisons to %s",
                metric,
                cluster,
                len(comparator_map),
                path,
            )

    return ScranLikeDEResult(comparisons=comparisons, summaries=summaries)


__all__ = [
    "ScranLikeComparison",
    "ScranLikeSummary",
    "ScranLikeDEResult",
    "differential_expression_scran_like",
]
