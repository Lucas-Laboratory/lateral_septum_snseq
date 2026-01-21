"""Pseudobulk differential expression per cluster versus rest."""

from __future__ import annotations

import logging
from dataclasses import dataclass
from pathlib import Path
from typing import List, Optional

import numpy as np
import pandas as pd
import scvi

from de_utils import benjamini_hochberg, mannwhitney_with_z, slugify
from utils import OutputPaths, apply_prefix, apply_suffix


@dataclass
class PseudobulkDEResult:
    cluster: str
    path: Path
    dataframe: pd.DataFrame


def _aggregate_by_sample(
    expr: pd.DataFrame,
    sample_series: pd.Series,
) -> pd.DataFrame:
    if sample_series.isnull().any():
        sample_series = sample_series.fillna("unknown")
    return expr.groupby(sample_series, sort=False).sum()


def pseudobulk_cluster_rest(
    model: scvi.model.base.BaseModelClass,
    cluster_key: str,
    outputs: OutputPaths,
    logger: logging.Logger,
    prefix: Optional[str] = None,
    suffix: Optional[str] = None,
) -> List[PseudobulkDEResult]:
    outputs.ensure()
    adata = model.adata
    if cluster_key not in adata.obs:
        raise ValueError(f"Cluster key '{cluster_key}' not present in AnnData observations.")

    if "source_file" not in adata.obs:
        raise ValueError("Expected 'source_file' column in observations for pseudobulk aggregation.")

    expr = model.get_normalized_expression(adata=adata, return_numpy=False)
    clusters = adata.obs[cluster_key].astype(str)
    sample_series = adata.obs["source_file"].astype(str)

    results: List[PseudobulkDEResult] = []

    for cluster in sorted(clusters.unique()):
        cluster_mask = clusters == cluster
        rest_mask = ~cluster_mask
        if cluster_mask.sum() < 3 or rest_mask.sum() < 3:
            logger.warning("Skipping cluster '%s' for pseudobulk DE due to insufficient cells.", cluster)
            continue

        cluster_pb = _aggregate_by_sample(expr.loc[cluster_mask], sample_series.loc[cluster_mask])
        rest_pb = _aggregate_by_sample(expr.loc[rest_mask], sample_series.loc[rest_mask])

        if cluster_pb.shape[0] < 1 or rest_pb.shape[0] < 1:
            logger.warning(
                "Skipping cluster '%s' for pseudobulk DE due to insufficient sample replicates.",
                cluster,
            )
            continue

        genes = expr.columns
        records = []
        for gene in genes:
            x = cluster_pb[gene].to_numpy()
            y = rest_pb[gene].to_numpy()
            if x.size == 0 or y.size == 0:
                continue
            stat, pval = mannwhitney_with_z(x, y)
            if np.isnan(pval):
                continue
            mean_cluster = np.mean(x)
            mean_rest = np.mean(y)
            log_fc = np.log2(mean_cluster + 1e-9) - np.log2(mean_rest + 1e-9)
            records.append(
                {
                    "gene": gene,
                    "wilcoxon_stat": stat,
                    "p_value": pval,
                    "log2_fc": log_fc,
                    "mean_cluster": mean_cluster,
                    "mean_rest": mean_rest,
                }
            )

        if not records:
            continue

        df = pd.DataFrame.from_records(records)
        df["p_adj"] = benjamini_hochberg(df["p_value"])
        df["cluster"] = cluster

        base_name = apply_prefix(f"cluster_{slugify(cluster)}_vs_rest_pseudobulk", prefix)
        filename = f"{apply_suffix(base_name, suffix)}.csv"
        path = outputs.de_pseudobulk_clust_rest / filename
        df.to_csv(path, index=False)
        results.append(PseudobulkDEResult(cluster=cluster, path=path, dataframe=df))
        logger.info("Saved pseudobulk DE for cluster '%s' to %s", cluster, path)

    return results


__all__ = ["PseudobulkDEResult", "pseudobulk_cluster_rest"]
