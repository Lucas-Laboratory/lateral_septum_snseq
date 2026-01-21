"""Cluster vs rest differential expression on latent representation."""

from __future__ import annotations

import inspect
import logging
from dataclasses import dataclass
from pathlib import Path
from typing import List, Optional

import pandas as pd
import scvi

from de_utils import add_empirical_pvals, slugify
from utils import OutputPaths, apply_prefix, apply_suffix


@dataclass
class LatentDEResult:
    cluster: str
    path: Path
    dataframe: pd.DataFrame


def differential_expression_cluster_rest(
    model: scvi.model.base.BaseModelClass,
    cluster_key: str,
    outputs: OutputPaths,
    logger: logging.Logger,
    mode: str,
    batch_correction: bool,
    delta: float,
    prefix: Optional[str] = None,
    suffix: Optional[str] = None,
) -> List[LatentDEResult]:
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

    clusters = adata.obs[cluster_key].astype(str).unique()
    results: List[LatentDEResult] = []

    for cluster in sorted(clusters):
        logger.info(
            "Running latent DE for cluster '%s' vs rest using mode '%s' (delta=%.3f, batch_correction=%s).",
            cluster,
            normalized_mode,
            delta,
            batch_correction,
        )
        kwargs = {
            "adata": adata,
            "groupby": cluster_key,
            "group1": [cluster],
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
        # scvi-tools returns genes as the DataFrame index; expose them as an explicit column.
        df = df.rename_axis("gene").reset_index()
        df["cluster"] = cluster
        df = add_empirical_pvals(df)
        base_name = apply_prefix(f"cluster_{slugify(cluster)}_vs_rest_latent", prefix)
        filename = f"{apply_suffix(base_name, suffix)}.csv"
        path = outputs.de_latent_clust_rest / filename
        df.to_csv(path, index=False)
        results.append(LatentDEResult(cluster=cluster, path=path, dataframe=df))
        logger.info("Saved latent DE for cluster '%s' to %s", cluster, path)

    return results


__all__ = ["LatentDEResult", "differential_expression_cluster_rest"]
