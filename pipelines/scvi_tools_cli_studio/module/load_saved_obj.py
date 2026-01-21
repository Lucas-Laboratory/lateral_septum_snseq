"""Load persisted AnnData or MuData objects."""

from __future__ import annotations

from pathlib import Path
from typing import Union

from anndata import AnnData, read_h5ad
from mudata import MuData


def load_data_object(path: Path) -> Union[AnnData, MuData]:
    suffix = path.suffix.lower()
    if suffix == ".h5ad":
        return read_h5ad(path)
    if suffix == ".h5mu":
        return MuData.read_h5mu(path)  # type: ignore[attr-defined]
    raise ValueError(f"Unsupported data object format: {path}")


__all__ = ["load_data_object"]
