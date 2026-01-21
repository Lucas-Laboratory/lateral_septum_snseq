"""Debugging helpers for pipeline development."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any, Dict, Iterable

import pandas as pd
from anndata import AnnData
from mudata import MuData


def summarize_anndata(adata: AnnData) -> Dict[str, Any]:
    return {
        "n_obs": int(adata.n_obs),
        "n_vars": int(adata.n_vars),
        "obs_columns": list(adata.obs.columns),
        "var_columns": list(adata.var.columns),
        "obsm_keys": list(adata.obsm.keys()),
        "layers": list(adata.layers.keys()),
    }


def summarize_mudata(mdata: MuData) -> Dict[str, Any]:
    return {
        "n_obs": int(mdata.n_obs),
        "modalities": {name: summarize_anndata(mod) for name, mod in mdata.mod.items()},
        "obs_columns": list(mdata.obs.columns),
        "obsm_keys": list(mdata.obsm.keys()),
    }


def export_summary(report: Dict[str, Any], path: Path) -> None:
    path.write_text(json.dumps(report, indent=2))


def head_dataframe(df: pd.DataFrame, n: int = 5) -> pd.DataFrame:
    return df.head(n).copy()


__all__ = ["summarize_anndata", "summarize_mudata", "export_summary", "head_dataframe"]
