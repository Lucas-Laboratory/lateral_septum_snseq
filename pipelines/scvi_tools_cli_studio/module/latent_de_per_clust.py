"""Per-cluster per-condition differential expression on latent representation."""

from __future__ import annotations

import inspect
import logging
from dataclasses import dataclass
from itertools import combinations
from pathlib import Path
from typing import List, Optional, Sequence

import numpy as np
import pandas as pd
import scvi

from de_utils import add_empirical_pvals, slugify
from utils import OutputPaths, apply_prefix, apply_suffix


@dataclass
class LatentPerClusterResult:
    cluster: str
    group1: str
    group2: str
    path: Path
    dataframe: pd.DataFrame


def _assign_sample_groups(obs_names: Sequence[str], sample_strings: Sequence[str]) -> pd.Series:
    groups = pd.Series(index=pd.Index(obs_names, name="barcode"), dtype="object")
    for token in sample_strings:
        mask = groups.index.str.contains(token, regex=False)
        groups.loc[mask & groups.isna()] = token
    groups = groups.fillna("unassigned")
    return groups


def differential_expression_per_cluster(
    model: scvi.model.base.BaseModelClass,
    cluster_key: str,
    sample_strings: Sequence[str],
    outputs: OutputPaths,
    logger: logging.Logger,
    mode: str,
    batch_correction: bool,
    delta: float,
    prefix: Optional[str] = None,
    suffix: Optional[str] = None,
) -> List[LatentPerClusterResult]:
    if len(sample_strings) < 2:
        raise ValueError("At least two sample strings are required for per-cluster DE analysis.")

    outputs.ensure()
    adata = model.adata
    if cluster_key not in adata.obs:
        raise ValueError(f"Cluster key '{cluster_key}' not present in AnnData observations.")

    normalized_mode = mode.lower()
    valid_modes = {"vanilla", "change", "bayes"}
    if normalized_mode not in valid_modes:
        raise ValueError(f"Invalid latent DE mode '{mode}'; expected one of {sorted(valid_modes)}.")

    if delta < 0.0:
        raise ValueError(f"Delta must be non-negative; received {delta}.")

    de_params = inspect.signature(model.differential_expression).parameters

    groups = _assign_sample_groups(adata.obs_names, sample_strings)
    available_groups = [token for token in sample_strings if (groups == token).any()]
    if len(available_groups) < 2:
        raise ValueError("Sample strings do not match sufficient barcodes for comparison.")

    results: List[LatentPerClusterResult] = []
    cluster_series = adata.obs[cluster_key].astype(str)

    for cluster in sorted(cluster_series.unique()):
        cluster_mask = cluster_series == cluster
        for group1, group2 in combinations(available_groups, 2):
            idx1 = np.where(cluster_mask & (groups == group1))[0]
            idx2 = np.where(cluster_mask & (groups == group2))[0]
            if len(idx1) == 0 or len(idx2) == 0:
                logger.warning(
                    "Skipping cluster '%s' comparison %s vs %s due to insufficient cells.",
                    cluster,
                    group1,
                    group2,
                )
                continue

            logger.info(
                "Running per-cluster latent DE for '%s': %s vs %s using mode '%s' (delta=%.3f, batch_correction=%s, cells: %d vs %d).",
                cluster,
                group1,
                group2,
                normalized_mode,
                delta,
                batch_correction,
                len(idx1),
                len(idx2),
            )
            kwargs = {
                "adata": adata,
                "idx1": idx1.tolist(),
                "idx2": idx2.tolist(),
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
            df = model.differential_expression(**kwargs)
            # Differential expression results use genes as the index; surface them as a column.
            df = df.rename_axis("gene").reset_index()
            df["cluster"] = cluster
            df["group1"] = group1
            df["group2"] = group2
            df = add_empirical_pvals(df)
            base_name = apply_prefix(
                f"cluster_{slugify(cluster)}_{slugify(group1)}_vs_{slugify(group2)}_latent",
                prefix,
            )
            filename = f"{apply_suffix(base_name, suffix)}.csv"
            path = outputs.de_latent_per_clust / filename
            df.to_csv(path, index=False)
            results.append(
                LatentPerClusterResult(
                    cluster=cluster,
                    group1=group1,
                    group2=group2,
                    path=path,
                    dataframe=df,
                )
            )
            logger.info(
                "Saved latent per-cluster DE for cluster '%s' (%s vs %s) to %s",
                cluster,
                group1,
                group2,
                path,
            )

    return results


__all__ = ["LatentPerClusterResult", "differential_expression_per_cluster"]
