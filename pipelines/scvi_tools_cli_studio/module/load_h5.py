"""H5 validation helpers for the `scvi-tools` pipeline."""

from __future__ import annotations

import logging
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Iterable, List, Sequence

import h5py

from utils import list_input_files


@dataclass
class H5Summary:
    path: Path
    lines: List[str]
    modality: str


ATAC_MATRIX_KEYS = {"barcodes", "data", "features", "indices", "indptr", "shape"}
ATAC_FEATURE_KEYS = {"feature_type", "gene_distance", "gene_name", "genome", "id", "name", "peak_type"}

GEX_MATRIX_KEYS = {"barcodes", "data", "features", "indices", "indptr", "shape"}
GEX_FEATURE_KEYS = {"feature_type", "id", "name"}


def _summarize_h5(path: Path) -> List[str]:
    lines: List[str] = []

    def visitor(name: str, obj: h5py.Dataset | h5py.Group) -> None:
        if isinstance(obj, h5py.Dataset):
            lines.append(f"DATASET  : /{name} shape={tuple(obj.shape)} dtype={obj.dtype}")
        else:
            keys = ", ".join(sorted(obj.keys()))
            lines.append(f"GROUP    : /{name} keys=[{keys}]")

    with h5py.File(path, "r") as handle:
        handle.visititems(visitor)
    return lines


def _validate_structure(path: Path, modality: str) -> None:
    with h5py.File(path, "r") as handle:
        if "matrix" not in handle:
            raise ValueError(f"{path} missing 'matrix' group.")
        matrix = handle["matrix"]
        if not isinstance(matrix, h5py.Group):
            raise ValueError(f"{path} has 'matrix' but it is not a group.")

        matrix_keys = set(matrix.keys())
        expected_matrix = ATAC_MATRIX_KEYS if modality == "atac" else GEX_MATRIX_KEYS
        missing = expected_matrix - matrix_keys
        if missing:
            raise ValueError(f"{path} missing datasets for {modality}: {sorted(missing)}")

        if "features" not in matrix:
            raise ValueError(f"{path} missing 'features' subgroup.")

        features = matrix["features"]
        if not isinstance(features, h5py.Group):
            raise ValueError(f"{path} has 'features' but it is not a group.")
        feature_keys = set(features.keys())
        expected_features = ATAC_FEATURE_KEYS if modality == "atac" else GEX_FEATURE_KEYS
        missing_features = expected_features - feature_keys
        if missing_features:
            raise ValueError(f"{path} missing feature metadata for {modality}: {sorted(missing_features)}")


def inspect_h5_files(
    atac_dir: Path,
    gex_dir: Path,
    logger: logging.Logger,
    atac_suffixes: Sequence[str] = (".h5", ".hdf5"),
    gex_suffixes: Sequence[str] = (".h5", ".hdf5"),
    require_atac: bool = True,
) -> Dict[str, List[H5Summary]]:
    summaries: Dict[str, List[H5Summary]] = {"atac": [], "gex": []}

    atac_files = list_input_files(atac_dir, atac_suffixes)
    gex_files = list_input_files(gex_dir, gex_suffixes)

    if not atac_files and require_atac:
        raise FileNotFoundError(f"No ATAC h5 files found in {atac_dir}")
    if not gex_files:
        raise FileNotFoundError(f"No GEX h5 files found in {gex_dir}")

    for modality, files in (("atac", atac_files), ("gex", gex_files)):
        for path in files:
            logger.info("Inspecting %s file: %s", modality.upper(), path)
            _validate_structure(path, modality)
            lines = _summarize_h5(path)
            for line in lines:
                logger.info("[%s] %s", modality.upper(), line)
            summaries[modality].append(H5Summary(path=path, lines=lines, modality=modality))

    return summaries


def log_custom_files(files: Iterable[Path], modality: str, logger: logging.Logger) -> None:
    for path in files:
        logger.info("Registered %s input: %s", modality.upper(), path)


__all__ = ["H5Summary", "inspect_h5_files", "log_custom_files"]
