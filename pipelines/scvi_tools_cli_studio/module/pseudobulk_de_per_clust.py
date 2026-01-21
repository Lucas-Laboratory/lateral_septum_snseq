"""Pseudobulk differential expression per cluster across sample-defined groups."""

from __future__ import annotations

import logging
from dataclasses import dataclass
from itertools import combinations
from pathlib import Path
from typing import List, Optional, Sequence

import numpy as np
import pandas as pd
import scvi

from de_utils import benjamini_hochberg, mannwhitney_with_z, slugify
from utils import OutputPaths, apply_prefix, apply_suffix


@dataclass
class PseudobulkPerClusterResult:
    cluster: str
    group1: str
    group2: str
    path: Path
    dataframe: pd.DataFrame


def _assign_groups(obs_names: Sequence[str], sample_strings: Sequence[str]) -> pd.Series:
    series = pd.Series(index=pd.Index(obs_names, name="barcode"), dtype="object")
    for token in sample_strings:
        mask = series.index.str.contains(token, regex=False)
        series.loc[mask & series.isna()] = token
    return series.fillna("unassigned")


def _aggregate(expr: pd.DataFrame, samples: pd.Series) -> pd.DataFrame:
    if samples.isnull().any():
        samples = samples.fillna("unknown")
    return expr.groupby(samples, sort=False).sum()


def pseudobulk_per_cluster(
    model: scvi.model.base.BaseModelClass,
    cluster_key: str,
    sample_strings: Sequence[str],
    outputs: OutputPaths,
    logger: logging.Logger,
    prefix: Optional[str] = None,
    suffix: Optional[str] = None,
) -> List[PseudobulkPerClusterResult]:
    if len(sample_strings) < 2:
        raise ValueError("At least two sample strings are required for per-cluster pseudobulk DE.")

    outputs.ensure()
    adata = model.adata
    if cluster_key not in adata.obs:
        raise ValueError(f"Cluster key '{cluster_key}' not present in AnnData observations.")
    if "source_file" not in adata.obs:
        raise ValueError("Expected 'source_file' column in observations for pseudobulk aggregation.")

    expr = model.get_normalized_expression(adata=adata, return_numpy=False)
    clusters = adata.obs[cluster_key].astype(str)
    samples = adata.obs["source_file"].astype(str)
    group_assignments = _assign_groups(adata.obs_names, sample_strings)
    groups_available = [token for token in sample_strings if (group_assignments == token).any()]

    if len(groups_available) < 2:
        raise ValueError("Sample strings do not match enough barcodes for pseudobulk comparisons.")

    results: List[PseudobulkPerClusterResult] = []

    for cluster in sorted(clusters.unique()):
        cluster_mask = clusters == cluster
        for group1, group2 in combinations(groups_available, 2):
            g1_mask = cluster_mask & (group_assignments == group1)
            g2_mask = cluster_mask & (group_assignments == group2)
            if g1_mask.sum() < 3 or g2_mask.sum() < 3:
                logger.warning(
                    "Skipping cluster '%s' pseudobulk comparison %s vs %s due to insufficient cells.",
                    cluster,
                    group1,
                    group2,
                )
                continue

            g1_pb = _aggregate(expr.loc[g1_mask], samples.loc[g1_mask])
            g2_pb = _aggregate(expr.loc[g2_mask], samples.loc[g2_mask])

            if g1_pb.shape[0] < 1 or g2_pb.shape[0] < 1:
                logger.warning(
                    "Skipping cluster '%s' pseudobulk comparison %s vs %s due to insufficient replicates.",
                    cluster,
                    group1,
                    group2,
                )
                continue

            genes = expr.columns
            records = []
            for gene in genes:
                x = g1_pb[gene].to_numpy()
                y = g2_pb[gene].to_numpy()
                if x.size == 0 or y.size == 0:
                    continue
                stat, pval = mannwhitney_with_z(x, y)
                if np.isnan(pval):
                    continue
                mean_g1 = np.mean(x)
                mean_g2 = np.mean(y)
                log_fc = np.log2(mean_g1 + 1e-9) - np.log2(mean_g2 + 1e-9)
                records.append(
                    {
                        "gene": gene,
                        "wilcoxon_stat": stat,
                        "p_value": pval,
                        "log2_fc": log_fc,
                        "mean_group1": mean_g1,
                        "mean_group2": mean_g2,
                        "group1": group1,
                        "group2": group2,
                        "cluster": cluster,
                    }
                )

            if not records:
                continue

            df = pd.DataFrame.from_records(records)
            df["p_adj"] = benjamini_hochberg(df["p_value"])
            base_name = apply_prefix(
                f"cluster_{slugify(cluster)}_{slugify(group1)}_vs_{slugify(group2)}_pseudobulk",
                prefix,
            )
            filename = f"{apply_suffix(base_name, suffix)}.csv"
            path = outputs.de_pseudobulk_per_clust / filename
            df.to_csv(path, index=False)
            results.append(
                PseudobulkPerClusterResult(
                    cluster=cluster,
                    group1=group1,
                    group2=group2,
                    path=path,
                    dataframe=df,
                )
            )
            logger.info(
                "Saved pseudobulk per-cluster DE for cluster '%s' (%s vs %s) to %s",
                cluster,
                group1,
                group2,
                path,
            )

    return results


__all__ = ["PseudobulkPerClusterResult", "pseudobulk_per_cluster"]
