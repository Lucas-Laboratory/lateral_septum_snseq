"""ATAC variable feature selection."""

from __future__ import annotations

import logging
import math
from typing import Optional, Tuple

import numpy as np
from anndata import AnnData


def select_variable_atac_features(
    atac: AnnData,
    desired_features: Optional[float],
    fallback_gene_count: int,
    logger: logging.Logger,
) -> Tuple[AnnData, np.ndarray]:
    try:
        import scanpy as sc
    except ImportError as exc:  # pragma: no cover - dependency check
        raise ImportError("scanpy is required for variable feature selection.") from exc

    total_features = atac.n_vars
    if desired_features is None:
        target = min(fallback_gene_count, total_features)
        logger.info("Selecting top %d ATAC features (matching gene count).", target)
    elif math.isinf(desired_features):
        logger.info("Retaining all %d ATAC features (bypassing selection).", total_features)
        atac.var["highly_variable"] = True
        atac.var["highly_variable_rank"] = np.arange(total_features)
        return atac, atac.var_names.to_numpy()
    else:
        target = min(int(desired_features), total_features)
        logger.info("Selecting top %d ATAC features (requested=%s).", target, desired_features)

    if target <= 0:
        raise ValueError("Requested number of ATAC features must be positive.")

    temp = atac.copy()
    hvgs = sc.pp.highly_variable_genes(
        temp,
        flavor="seurat_v3",
        n_top_genes=target,
        inplace=False,
    )
    hvgs.index = temp.var_names
    ranked = hvgs.sort_values("highly_variable_rank")
    selected_names = ranked.index[:target].to_numpy()

    filtered = atac[:, selected_names].copy()
    filtered.var["highly_variable"] = True
    filtered.var["highly_variable_rank"] = np.arange(len(selected_names))
    logger.info("Retained %d ATAC features after selection.", filtered.n_vars)
    return filtered, selected_names


__all__ = ["select_variable_atac_features"]
