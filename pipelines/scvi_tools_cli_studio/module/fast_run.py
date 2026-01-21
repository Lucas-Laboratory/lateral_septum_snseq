"""Helpers for downsampling data in fast-run debug mode."""

from __future__ import annotations

import logging
from typing import Iterable, Optional, Sequence, Tuple

import numpy as np
from anndata import AnnData
from mudata import MuData

BARCODES_PER_SOURCE = 100
FEATURES_PER_MOD = 100


class FastRunError(RuntimeError):
    """Raised when fast-run subsampling encounters an unrecoverable issue."""


def _ensure_column(adata: AnnData, column: str) -> None:
    if column not in adata.obs:
        raise FastRunError(
            f"Expected '{column}' column in observations but it was not found. "
            "Ensure preprocessing retained batch labels before enabling --fast_run."
        )


def _select_barcodes(
    adata: AnnData,
    rng: np.random.Generator,
    logger: logging.Logger,
    barcodes_per_source: int,
) -> Sequence[str]:
    _ensure_column(adata, "source_file")
    grouped = adata.obs.groupby("source_file", sort=True)
    selections: list[np.ndarray] = []
    for source, frame in grouped:
        indices = frame.index.to_numpy()
        if indices.size == 0:
            logger.warning("Fast run encountered zero barcodes for source '%s'; skipping.", source)
            continue
        take = min(barcodes_per_source, indices.size)
        if indices.size > take:
            chosen_pos = rng.choice(indices.size, size=take, replace=False)
            chosen = indices[np.sort(chosen_pos)]
        else:
            chosen = indices
        selections.append(chosen)
        logger.info(
            "Fast run selecting %d of %d barcodes for source '%s'.",
            chosen.size,
            indices.size,
            source,
        )

    if not selections:
        raise FastRunError("Fast run failed to select any barcodes; no sources contained observations.")

    concatenated = np.concatenate(selections)
    # Preserve original order as in the AnnData object
    order = adata.obs.loc[concatenated].index.to_numpy()
    return order


def _features_shared_across_sources(adata: AnnData) -> Iterable[str]:
    _ensure_column(adata, "source_file")
    grouped = adata.obs.groupby("source_file", sort=True)
    common: Optional[set[str]] = None
    for _, frame in grouped:
        cells = adata[frame.index].copy()
        present = np.asarray((cells.X > 0).sum(axis=0)).ravel()
        # Features expressed in at least one cell of the source
        expressed = set(adata.var_names[np.flatnonzero(present)])
        if common is None:
            common = expressed
        else:
            common &= expressed
        if not common:
            break
    if common is None:
        common = set()
    return common


def _select_features(
    adata: AnnData,
    rng: np.random.Generator,
    logger: logging.Logger,
    features_per_mod: int,
    modality_label: str,
) -> AnnData:
    available = np.array(adata.var_names)
    if available.size == 0:
        raise FastRunError(f"Fast run received zero features for modality '{modality_label}'.")

    shared = np.array(sorted(_features_shared_across_sources(adata)))
    if shared.size < features_per_mod:
        logger.warning(
            "Fast run found only %d shared features for modality '%s'; defaulting to shared set.",
            shared.size,
            modality_label,
        )
        candidates = shared if shared.size > 0 else available
    else:
        candidates = shared

    if candidates.size <= features_per_mod:
        logger.info(
            "Fast run retaining %d features for modality '%s' (requested %d).",
            candidates.size,
            modality_label,
            features_per_mod,
        )
        selected = candidates
    else:
        chosen_pos = rng.choice(candidates.size, size=features_per_mod, replace=False)
        selected = np.sort(candidates[chosen_pos])
        logger.info(
            "Fast run selecting %d features from %d shared candidates for modality '%s'.",
            features_per_mod,
            candidates.size,
            modality_label,
        )

    return adata[:, selected].copy()


def apply_fast_run(
    mdata: MuData,
    logger: logging.Logger,
    seed: Optional[int],
    barcodes_per_source: int = BARCODES_PER_SOURCE,
    features_per_mod: int = FEATURES_PER_MOD,
) -> Tuple[MuData, AnnData, AnnData]:
    """Subsample barcodes and features for a lightweight debug run."""
    if "rna" not in mdata.mod or "atac" not in mdata.mod:
        raise FastRunError("Fast run requires MuData with 'rna' and 'atac' modalities.")

    rng = np.random.default_rng(seed)
    rna = mdata.mod["rna"]
    atac = mdata.mod["atac"]

    selected_barcodes = _select_barcodes(rna, rng, logger, barcodes_per_source)

    rna_subset = rna[selected_barcodes].copy()
    atac_subset = atac[selected_barcodes].copy()

    rna_subset = _select_features(
        rna_subset,
        rng,
        logger,
        features_per_mod,
        modality_label="rna",
    )
    atac_subset = _select_features(
        atac_subset,
        rng,
        logger,
        features_per_mod,
        modality_label="atac",
    )

    # Subset the MuData to the selected barcodes before replacing modalities
    mdata_fast = mdata[np.asarray(selected_barcodes)].copy()
    mdata_fast.mod["rna"] = rna_subset
    mdata_fast.mod["atac"] = atac_subset
    if "barcode" in mdata_fast.obs.columns:
        mdata_fast.obs["barcode"] = mdata_fast.obs.index
    mdata_fast.update()

    logger.info(
        "Fast run applied (%d barcodes, %d RNA features, %d ATAC features).",
        rna_subset.n_obs,
        rna_subset.n_vars,
        atac_subset.n_vars,
    )

    return mdata_fast, rna_subset, atac_subset


__all__ = ["apply_fast_run", "FastRunError"]
