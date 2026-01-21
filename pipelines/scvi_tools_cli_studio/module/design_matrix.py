"""Utilities for parsing and applying design matrix covariates."""

from __future__ import annotations

import logging
import re
from typing import Dict, Iterable, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd
from anndata import AnnData
from mudata import MuData

from utils import OutputPaths, apply_prefix

_DESIGN_TOKEN = re.compile(r"""(['"])(.+?)\1""")
_UNASSIGNED = "Unassigned"


class DesignMatrixParseError(ValueError):
    """Raised when a design covariate specification cannot be parsed."""


def parse_design_covariates(raw: Optional[str]) -> Optional[Dict[str, List[str]]]:
    """Parse ``--design_covars`` style string into a mapping.

    The expected format is ``"Covar: 'LevelA' 'LevelB', Other: 'Foo'"``.
    Quotes may be single or double. Returns ``None`` when ``raw`` is falsey.
    """

    if raw is None:
        return None

    spec: Dict[str, List[str]] = {}
    chunks = [chunk.strip() for chunk in raw.split(",") if chunk.strip()]
    if not chunks:
        raise DesignMatrixParseError("Design covariate string did not contain any covariates.")

    for chunk in chunks:
        if ":" not in chunk:
            raise DesignMatrixParseError(
                f"Design covariate chunk '{chunk}' missing ':' separator. "
                "Use NAME: 'Level1' 'Level2', Other: 'Foo'."
            )
        name_part, levels_part = chunk.split(":", 1)
        covar = name_part.strip().strip("\"'")
        if not covar:
            raise DesignMatrixParseError(f"Design covariate chunk '{chunk}' missing covariate name.")
        matches = _DESIGN_TOKEN.findall(levels_part)
        levels = [level for _, level in matches]
        if not levels:
            raise DesignMatrixParseError(
                f"Design covariate '{covar}' must include at least one quoted level."
            )
        deduped: List[str] = []
        seen: set[str] = set()
        for level in levels:
            trimmed = level.strip()
            if not trimmed:
                continue
            if trimmed in seen:
                continue
            seen.add(trimmed)
            deduped.append(trimmed)
        if not deduped:
            raise DesignMatrixParseError(
                f"Design covariate '{covar}' did not yield any non-empty unique levels."
            )
        spec[covar] = deduped

    return spec


def build_design_matrix(
    barcodes: Sequence[str],
    covariates: Mapping[str, Sequence[str]],
    logger: logging.Logger,
) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Construct categorical assignments and one-hot design matrix for barcodes."""

    if len(barcodes) == 0:
        raise ValueError("Cannot build design matrix: no barcodes provided.")

    index = pd.Index(barcodes, name="barcode")
    assignments = pd.DataFrame(index=index)

    lower_tokens = {
        covar: [token.lower() for token in tokens]
        for covar, tokens in covariates.items()
    }

    for covar, tokens in covariates.items():
        lower_list = lower_tokens[covar]
        values: List[str] = []
        unassigned = 0
        ambiguous = 0
        for barcode in index:
            lower_barcode = barcode.lower()
            hits = [token for token, token_lower in zip(tokens, lower_list) if token_lower in lower_barcode]
            if not hits:
                values.append(_UNASSIGNED)
                unassigned += 1
                continue
            if len(hits) > 1:
                ambiguous += 1
                # Prefer the longest match to reduce false positives.
                hits.sort(key=len, reverse=True)
            values.append(hits[0])
        assignments[covar] = pd.Categorical(values, categories=None)
        logger.info(
            "Design covariate '%s': %d total values (%d unassigned, %d ambiguous).",
            covar,
            len(values),
            unassigned,
            ambiguous,
        )

    dummy_df = pd.get_dummies(assignments.astype(str), prefix_sep="_", dtype=np.int8)
    dummy_df.index = index
    return assignments, dummy_df


def apply_assignments_to_data(
    assignments: pd.DataFrame,
    rna: Optional[AnnData],
    atac: Optional[AnnData],
    mdata: Optional[MuData],
) -> List[str]:
    """Attach categorical covariate assignments to AnnData/MuData objects."""

    covariate_keys = list(assignments.columns)
    def _make_categorical(index: Iterable[str], key: str) -> pd.Categorical:
        series = assignments[key].astype(str)
        shared = series.reindex(index)
        filled = shared.fillna(_UNASSIGNED)
        return pd.Categorical(filled)

    if rna is not None:
        for key in covariate_keys:
            rna.obs[key] = _make_categorical(rna.obs_names, key)
    if atac is not None:
        for key in covariate_keys:
            atac.obs[key] = _make_categorical(atac.obs_names, key)
    if mdata is not None:
        for key in covariate_keys:
            if hasattr(mdata, "obs"):
                mdata.obs[key] = _make_categorical(mdata.obs_names, key)
        for mod_key in ("rna", "atac"):
            if mod_key in mdata.mod:
                mod = mdata.mod[mod_key]
                for key in covariate_keys:
                    mod.obs[key] = _make_categorical(mod.obs_names, key)
    return covariate_keys


def save_design_matrix(
    design_matrix: pd.DataFrame,
    outputs: OutputPaths,
    prefix: Optional[str],
) -> str:
    """Persist the numeric design matrix to ``/data`` under the output directory."""

    outputs.ensure()
    outputs.data_dir.mkdir(parents=True, exist_ok=True)
    filename = apply_prefix("design_matrix_S", prefix)
    path = outputs.data_dir / f"{filename}.csv"
    design_matrix.to_csv(path, index=True)
    return str(path)


__all__ = [
    "DesignMatrixParseError",
    "apply_assignments_to_data",
    "build_design_matrix",
    "parse_design_covariates",
    "save_design_matrix",
]
