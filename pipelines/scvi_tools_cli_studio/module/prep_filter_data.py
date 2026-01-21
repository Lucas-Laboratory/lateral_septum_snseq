"""Prepare ATAC and GEX inputs for `scvi-tools`."""

from __future__ import annotations

import logging
import re
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

import h5py
import numpy as np
import pandas as pd
from anndata import AnnData
from mudata import MuData
from scipy.sparse import csc_matrix, csr_matrix

from utils import list_input_files


DEFAULT_ATAC_PEAK_BIN = 200
PEAK_PATTERN = re.compile(r"^(?P<chrom>[^:]+):(?P<start>\d+)-(?P<end>\d+)$")


def _decode_array(values: np.ndarray) -> np.ndarray:
    if values.dtype.kind == "S":
        return values.astype("U")
    return values


def _read_matrix_group(group: h5py.Group) -> csr_matrix:
    data = group["data"][:]
    indices = group["indices"][:]
    indptr = group["indptr"][:]
    shape = tuple(group["shape"][:])
    if len(shape) != 2:
        raise ValueError(f"Expected 2D matrix shape, found {shape}.")

    if len(indptr) == shape[0] + 1:
        return csr_matrix((data, indices, indptr), shape=shape)

    if len(indptr) == shape[1] + 1:
        # 10x-style H5 stores matrices in CSC format (features x barcodes); transpose to cell-major CSR.
        return csc_matrix((data, indices, indptr), shape=shape).T.tocsr()

    raise ValueError(
        "Unexpected sparse matrix structure: "
        f"shape={shape}, len(indptr)={len(indptr)}, expected {shape[0] + 1} or {shape[1] + 1}."
    )


def _read_manual_h5(path: Path, modality: str) -> AnnData:
    with h5py.File(path, "r") as handle:
        matrix = handle["matrix"]
        x = _read_matrix_group(matrix)

        barcodes = _decode_array(matrix["barcodes"][:])
        obs = pd.DataFrame(index=pd.Index(barcodes, name="barcode"))

        features = matrix["features"]
        var_dict: Dict[str, np.ndarray] = {}
        for key in features.keys():
            var_dict[key] = _decode_array(features[key][:])
        var_df = pd.DataFrame(var_dict)

        if "name" in var_df.columns:
            var_names = var_df["name"].astype(str).to_numpy()
        elif "id" in var_df.columns:
            var_names = var_df["id"].astype(str).to_numpy()
        else:
            var_names = var_df.index.astype(str).to_numpy()
        var_df.index = var_names
        var_df.index.name = "feature"

        adata = AnnData(X=x, obs=obs, var=var_df)
        adata.obs_names_make_unique()
        adata.var_names_make_unique()
        adata.uns["source_file"] = path.name
        adata.uns["modality"] = modality
        return adata


def _read_via_scanpy(path: Path, modality: str, logger: logging.Logger) -> Optional[AnnData]:
    try:
        if modality == "gex":
            import scanpy as sc

            adata = sc.read_10x_h5(path)
            adata.obs_names = adata.obs_names.astype(str)
        else:
            from scvi.data import read_10x_atac

            adata = read_10x_atac(path)
    except Exception as exc:
        logger.warning("Default reader failed for %s (%s), falling back to manual loader.", path, exc)
        return None

    adata.obs_names_make_unique()
    adata.var_names_make_unique()
    adata.uns["source_file"] = path.name
    adata.uns["modality"] = modality
    return adata


def _load_single_file(path: Path, modality: str, logger: logging.Logger, default_loader: bool) -> AnnData:
    if default_loader:
        adata = _read_via_scanpy(path, modality, logger)
        if adata is not None:
            return adata
    return _read_manual_h5(path, modality)


def _canonicalize_atac_names(adata: AnnData, bin_size: Optional[int], logger: logging.Logger) -> Optional[np.ndarray]:
    if bin_size is None or bin_size <= 0:
        return None
    if "name" not in adata.var.columns:
        logger.debug("ATAC feature canonicalisation skipped; 'name' column missing.")
        return None

    canonical: list[str] = []
    for value in adata.var["name"].astype(str).to_numpy():
        match = PEAK_PATTERN.match(value)
        if match is None:
            logger.debug("ATAC feature canonicalisation aborted; unable to parse peak '%s'.", value)
            return None
        chrom = match.group("chrom")
        start = int(match.group("start"))
        end = int(match.group("end"))
        start_bin = int(round(start / bin_size) * bin_size)
        end_bin = int(round(end / bin_size) * bin_size)
        if end_bin <= start_bin:
            end_bin = start_bin + bin_size
        canonical.append(f"{chrom}:{start_bin}-{end_bin}")

    return np.asarray(canonical, dtype=object)


def _align_features(
    adatas: List[AnnData],
    modality: str,
    logger: logging.Logger,
    peak_bin_size: Optional[int] = None,
) -> Tuple[List[AnnData], str]:
    if len(adatas) == 1:
        return adatas, "outer"

    use_canonical = False
    canonical_names: List[Optional[np.ndarray]] = []
    if modality == "atac":
        temp: List[Optional[np.ndarray]] = []
        for adata in adatas:
            canonical = _canonicalize_atac_names(adata, peak_bin_size, logger)
            temp.append(canonical)
        if all(names is not None for names in temp):
            canonical_names = temp  # type: ignore[assignment]
            use_canonical = True
            logger.info(
                "Harmonising ATAC peaks using %s bp rounding for feature alignment.",
                peak_bin_size,
            )
        else:
            canonical_names = [None] * len(adatas)
    else:
        canonical_names = [None] * len(adatas)

    feature_names: List[pd.Index] = []
    for adata, canonical in zip(adatas, canonical_names):
        if canonical is not None:
            feature_names.append(pd.Index(canonical))
        else:
            feature_names.append(pd.Index(adata.var_names))

    feature_sets = [set(names) for names in feature_names]
    union = set().union(*feature_sets)
    intersection = set(feature_sets[0])
    for names in feature_sets[1:]:
        intersection &= names

    if intersection:
        excluded = len(union) - len(intersection)
        if excluded > 0:
            logger.warning(
                "%s features trimmed from %d to %d shared entries; %d features excluded.",
                modality.upper(),
                len(union),
                len(intersection),
                excluded,
            )
        ordered_common: List[str] = []
        seen: set[str] = set()
        for name in feature_names[0]:
            if name in intersection and name not in seen:
                ordered_common.append(str(name))
                seen.add(str(name))

        trimmed: List[AnnData] = []
        for adata, names_idx, canonical in zip(adatas, feature_names, canonical_names):
            index_lookup: Dict[str, int] = {}
            for idx, key in enumerate(names_idx):
                index_lookup.setdefault(str(key), idx)
            aligned_names = [name for name in ordered_common if name in index_lookup]
            indices = [index_lookup[name] for name in aligned_names]
            subset = adata[:, indices].copy()
            if use_canonical and canonical is not None:
                subset.var["original_peak_name"] = subset.var_names
                subset.var_names = pd.Index(aligned_names)
                subset.var["canonical_peak_name"] = subset.var_names
            trimmed.append(subset)
        return trimmed, "inner"

    logger.warning(
        "No overlapping %s features detected across files. Falling back to an outer join and zero-filling missing peaks.",
        modality.upper(),
    )
    total_features = len(union)
    for adata, names in zip(adatas, feature_sets):
        missing = total_features - len(names)
        logger.warning(
            "%s file %s missing %d of %d features; missing values will be filled with zeros.",
            modality.upper(),
            adata.uns.get("source_file", "unknown"),
            missing,
            total_features,
        )
    return adatas, "outer"


def _concatenate(
    adatas: List[AnnData],
    modality: str,
    rng: np.random.Generator,
    logger: logging.Logger,
    peak_bin_size: Optional[int] = None,
) -> AnnData:
    import anndata as ad

    labels = [adata.uns.get("source_file", f"{modality}_{idx}") for idx, adata in enumerate(adatas)]
    prepared = []
    for label, adata in zip(labels, adatas):
        copy = adata.copy()
        copy.obs["source_file"] = label
        copy.obs["modality"] = modality
        prepared.append(copy)

    peak_size = peak_bin_size if modality == "atac" else None
    aligned, join_mode = _align_features(prepared, modality, logger, peak_size)
    fill_value = 0 if join_mode == "outer" else None
    combined = ad.concat(aligned, join=join_mode, merge="same", index_unique=None, fill_value=fill_value)

    duplicated = combined.obs_names.duplicated(keep=False)
    if duplicated.any():
        duplicates = combined.obs_names[duplicated]
        unique_dups = pd.Index(duplicates).unique()
        logger.warning(
            "%s duplicate barcodes detected (%d entries). Resolving by random selection.",
            modality.upper(),
            len(duplicates),
        )
        mask = np.ones(combined.n_obs, dtype=bool)
        for barcode in unique_dups:
            indices = np.flatnonzero(combined.obs_names == barcode)
            keep_idx = rng.choice(indices)
            mask[indices] = False
            mask[keep_idx] = True
        combined = combined[mask].copy()
    return combined


def load_and_prepare_modalities(
    atac_files: Sequence[Path],
    gex_files: Sequence[Path],
    logger: logging.Logger,
    default_loader: bool = False,
    seed: Optional[int] = None,
    peak_bin_size: Optional[int] = DEFAULT_ATAC_PEAK_BIN,
) -> Tuple[AnnData, AnnData]:
    rng = np.random.default_rng(seed)

    atac_adatas = [_load_single_file(path, "atac", logger, default_loader) for path in atac_files]
    gex_adatas = [_load_single_file(path, "gex", logger, default_loader) for path in gex_files]

    atac = _concatenate(atac_adatas, "atac", rng, logger, peak_bin_size=peak_bin_size)
    gex = _concatenate(gex_adatas, "gex", rng, logger)
    return atac, gex


def _filter_intersection(gex: AnnData, atac: AnnData, logger: logging.Logger) -> Tuple[AnnData, AnnData]:
    gex_barcodes = pd.Index(gex.obs_names)
    atac_barcodes = pd.Index(atac.obs_names)
    intersection = gex_barcodes.intersection(atac_barcodes)
    if len(intersection) == 0:
        raise ValueError("No overlapping barcodes between GEX and ATAC modalities.")

    if len(intersection) < len(gex_barcodes):
        logger.warning("GEX barcodes reduced from %d to %d after intersection.", len(gex_barcodes), len(intersection))
    if len(intersection) < len(atac_barcodes):
        logger.warning("ATAC barcodes reduced from %d to %d after intersection.", len(atac_barcodes), len(intersection))

    ordered = intersection.sort_values()
    gex = gex[ordered].copy()
    atac = atac[ordered].copy()

    if "source_file" in gex.obs.columns:
        atac.obs["source_file"] = gex.obs["source_file"].values
    else:
        logger.warning(
            "GEX observations missing 'source_file'; ATAC batch labels will remain unchanged."
        )

    logger.info("Number of overlapping barcodes: %d", len(ordered))
    return gex, atac


def prepare_mudata(
    atac_files: Sequence[Path],
    gex_files: Sequence[Path],
    logger: logging.Logger,
    default_loader: bool = False,
    seed: Optional[int] = None,
    peak_bin_size: Optional[int] = DEFAULT_ATAC_PEAK_BIN,
) -> Tuple[MuData, AnnData, AnnData]:
    atac, gex = load_and_prepare_modalities(
        atac_files,
        gex_files,
        logger,
        default_loader=default_loader,
        seed=seed,
        peak_bin_size=peak_bin_size,
    )
    gex, atac = _filter_intersection(gex, atac, logger)

    shared_obs = gex.obs.copy()
    shared_obs["barcode"] = shared_obs.index
    mdata = MuData({"rna": gex, "atac": atac})
    mdata.obs = shared_obs
    mdata.update()

    return mdata, gex, atac


def prepare_gex_only(
    gex_files: Sequence[Path],
    logger: logging.Logger,
    default_loader: bool = False,
    seed: Optional[int] = None,
) -> AnnData:
    if not gex_files:
        raise FileNotFoundError("Unable to locate GEX inputs.")
    rng = np.random.default_rng(seed)
    gex_adatas = [_load_single_file(path, "gex", logger, default_loader) for path in gex_files]
    return _concatenate(gex_adatas, "gex", rng, logger)


def prepare_from_directories(
    atac_dir: Path,
    gex_dir: Path,
    logger: logging.Logger,
    default_loader: bool = False,
    seed: Optional[int] = None,
    peak_bin_size: Optional[int] = DEFAULT_ATAC_PEAK_BIN,
) -> Tuple[MuData, AnnData, AnnData]:
    atac_files = list_input_files(atac_dir, (".h5", ".hdf5"))
    gex_files = list_input_files(gex_dir, (".h5", ".hdf5"))
    if not atac_files or not gex_files:
        raise FileNotFoundError("Unable to locate both ATAC and GEX inputs.")
    return prepare_mudata(
        atac_files,
        gex_files,
        logger,
        default_loader=default_loader,
        seed=seed,
        peak_bin_size=peak_bin_size,
    )


__all__ = ["prepare_mudata", "prepare_gex_only", "prepare_from_directories", "load_and_prepare_modalities"]
