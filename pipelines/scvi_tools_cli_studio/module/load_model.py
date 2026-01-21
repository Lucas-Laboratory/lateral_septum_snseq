"""Load persisted `scvi-tools` models."""

from __future__ import annotations

from pathlib import Path
from typing import Optional

import scvi
from anndata import AnnData
from mudata import MuData


def load_multivi(
    model_dir: Path,
    mdata: MuData | None = None,
    use_gpu: Optional[bool] = None,
) -> scvi.model.MULTIVI:
    load_kwargs = {"adata": mdata}
    if use_gpu is None:
        return scvi.model.MULTIVI.load(model_dir, **load_kwargs)
    try:
        return scvi.model.MULTIVI.load(model_dir, use_gpu=use_gpu, **load_kwargs)
    except TypeError:
        return scvi.model.MULTIVI.load(model_dir, **load_kwargs)


def load_scanvi(
    model_dir: Path,
    adata: AnnData | None = None,
    use_gpu: Optional[bool] = None,
) -> scvi.model.SCANVI:
    load_kwargs = {"adata": adata}
    if use_gpu is None:
        return scvi.model.SCANVI.load(model_dir, **load_kwargs)
    try:
        return scvi.model.SCANVI.load(model_dir, use_gpu=use_gpu, **load_kwargs)
    except TypeError:
        return scvi.model.SCANVI.load(model_dir, **load_kwargs)

def load_scvi(
    model_dir: Path,
    adata: AnnData | None = None,
    use_gpu: Optional[bool] = None,
) -> scvi.model.SCVI:
    load_kwargs = {"adata": adata}
    if use_gpu is None:
        return scvi.model.SCVI.load(model_dir, **load_kwargs)
    try:
        return scvi.model.SCVI.load(model_dir, use_gpu=use_gpu, **load_kwargs)
    except TypeError:
        return scvi.model.SCVI.load(model_dir, **load_kwargs)


__all__ = ["load_multivi", "load_scanvi", "load_scvi"]
