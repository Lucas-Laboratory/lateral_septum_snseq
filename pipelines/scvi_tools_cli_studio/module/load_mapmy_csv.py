"""MapMyCells metadata loader."""

from __future__ import annotations

import logging
from dataclasses import dataclass
from pathlib import Path
from typing import Optional, Sequence, Tuple

import pandas as pd

from utils import list_input_files

UNLABELED_LABEL = "Unlabeled"

_CELL_TYPE_LOOKUP = {
    "dopa": "dopa",
    "dopa-gaba": "mixed",
    "gaba": "gaba",
    "gaba-chol": "mixed",
    "gaba-glut": "mixed",
    "glut": "glut",
    "glut-chol": "mixed",
    "glut-sero": "mixed",
    "gly": "glyc",
    "gly-gaba": "mixed",
    "glyc": "glyc",
    "glyc-gaba": "mixed",
    "hist": "hist",
    "hist-gaba": "mixed",
    "sero": "sero",
    "chol": "chol",
}


@dataclass
class MapMyAnnotations:
    dataframe: pd.DataFrame
    barcode_column: str
    annotation_column: str
    probability_column: str


@dataclass
class CellTypeCategories:
    dataframe: pd.DataFrame
    barcode_column: str
    designation_column: str
    category_column: str


def _simplify_class_name(raw: str) -> str:
    trimmed = str(raw).strip()
    if not trimmed:
        return ""
    if " " in trimmed:
        trimmed = trimmed.rsplit(" ", 1)[-1]
    return trimmed.lower()


def _map_designation_to_category(designation: str) -> str:
    if not designation:
        return "other"
    direct = _CELL_TYPE_LOOKUP.get(designation)
    if direct is not None:
        return direct
    for key in sorted(_CELL_TYPE_LOOKUP.keys(), key=len, reverse=True):
        if designation == key or key in designation:
            return _CELL_TYPE_LOOKUP[key]
    return "other"


def _infer_probability_column(annotation_column: str) -> str:
    suffix = "_name"
    base = annotation_column[:- len(suffix)] if annotation_column.endswith(suffix) else annotation_column
    return f"{base}_bootstrapping_probability"


def load_mapmy_annotations(
    directory: Path,
    annotation_column: str,
    barcode_column: str,
    probability_column: Optional[str],
    probability_threshold: float,
    count_threshold: int,
    logger: logging.Logger,
    suffixes: Sequence[str] = (".csv",),
) -> MapMyAnnotations:
    files = list_input_files(directory, suffixes)
    if not files:
        raise FileNotFoundError(f"No MapMyCells CSV files found in {directory}")
    if len(files) > 1:
        logger.warning("Multiple MapMyCells CSV files detected; using %s", files[0])

    path = files[0]
    df = pd.read_csv(path)
    logger.info("Loaded MapMyCells annotations from %s (rows=%d).", path, len(df))

    prob_col = probability_column or _infer_probability_column(annotation_column)
    required = {barcode_column, annotation_column, prob_col}
    missing = required - set(df.columns)
    if missing:
        raise ValueError(f"Missing required columns in MapMyCells CSV: {sorted(missing)}")

    df = df.copy()
    df[barcode_column] = df[barcode_column].astype(str)
    df[annotation_column] = df[annotation_column].astype(str).fillna("")
    df[prob_col] = pd.to_numeric(df[prob_col], errors="coerce").fillna(0.0)

    duplicates = df.duplicated(subset=barcode_column, keep="first")
    if duplicates.any():
        count = int(duplicates.sum())
        logger.warning("MapMyCells metadata contains %d duplicate barcodes; keeping first occurrence.", count)
        df = df[~duplicates].copy()

    df["mapmy_annotation_raw"] = df[annotation_column]
    df["mapmy_probability"] = df[prob_col]
    df["mapmy_annotation_filtered"] = df["mapmy_annotation_raw"]
    below_prob = df["mapmy_probability"] < probability_threshold
    if below_prob.any():
        logger.info(
            "Flagging %d annotations as %s due to probability threshold (%.3f).",
            int(below_prob.sum()),
            UNLABELED_LABEL,
            probability_threshold,
        )
        df.loc[below_prob, "mapmy_annotation_filtered"] = UNLABELED_LABEL

    counts = df["mapmy_annotation_raw"].value_counts()
    low_count_labels = counts[counts < count_threshold].index
    if len(low_count_labels) > 0:
        logger.info(
            "Flagging %d annotations as %s due to count threshold (%d).",
            len(low_count_labels),
            UNLABELED_LABEL,
            count_threshold,
        )
        df.loc[df["mapmy_annotation_raw"].isin(low_count_labels), "mapmy_annotation_filtered"] = UNLABELED_LABEL

    logger.info(
        "Annotation summary after filtering: %s",
        ", ".join(f"{label}:{count}" for label, count in df["mapmy_annotation_filtered"].value_counts().items()),
    )

    return MapMyAnnotations(
        dataframe=df,
        barcode_column=barcode_column,
        annotation_column="mapmy_annotation_filtered",
        probability_column="mapmy_probability",
    )


def load_mapmy_cell_type_categories(
    directory: Path,
    barcode_column: str,
    logger: logging.Logger,
    class_column: str = "class_name",
    map_categories: bool = True,
) -> CellTypeCategories:
    files = list_input_files(directory, (".csv",))
    if not files:
        raise FileNotFoundError(f"No MapMyCells CSV files found in {directory}")
    if len(files) > 1:
        logger.warning("Multiple MapMyCells CSV files detected; using %s", files[0])

    path = files[0]
    df = pd.read_csv(path)
    logger.info("Loaded MapMyCells annotations from %s for cell type covariate (rows=%d).", path, len(df))

    required = {barcode_column, class_column}
    missing = required - set(df.columns)
    if missing:
        raise ValueError(f"Missing required MapMyCells columns for cell type covariate: {sorted(missing)}")

    df = df.copy()
    df[barcode_column] = df[barcode_column].astype(str)
    df[class_column] = df[class_column].astype(str).fillna("")
    duplicates = df.duplicated(subset=barcode_column, keep="first")
    if duplicates.any():
        count = int(duplicates.sum())
        logger.warning(
            "MapMyCells metadata contains %d duplicate barcodes for cell type covariate; keeping first occurrence.",
            count,
        )
        df = df[~duplicates].copy()

    df["mapmy_designation"] = df[class_column].map(_simplify_class_name)
    if map_categories:
        df["mapmy_category"] = df["mapmy_designation"].map(_map_designation_to_category)
    else:
        df["mapmy_category"] = df["mapmy_designation"]
    summary = df["mapmy_category"].value_counts(dropna=False).to_dict()
    logger.info(
        "Derived cell type categories (%d unique): %s",
        len(summary),
        ", ".join(f"{cat}:{count}" for cat, count in summary.items()),
    )

    trimmed = df[[barcode_column, "mapmy_designation", "mapmy_category"]].rename(
        columns={
            barcode_column: "barcode",
            "mapmy_designation": "designation",
            "mapmy_category": "category",
        }
    )
    return CellTypeCategories(
        dataframe=trimmed,
        barcode_column="barcode",
        designation_column="designation",
        category_column="category",
    )


__all__ = [
    "CellTypeCategories",
    "MapMyAnnotations",
    "load_mapmy_annotations",
    "load_mapmy_cell_type_categories",
    "UNLABELED_LABEL",
]
