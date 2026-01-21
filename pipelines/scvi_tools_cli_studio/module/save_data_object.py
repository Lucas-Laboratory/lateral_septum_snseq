"""Persist AnnData or MuData objects to disk."""

from __future__ import annotations

import logging
from pathlib import Path
from typing import Iterable, Union

from anndata import AnnData
from mudata import MuData

from utils import OutputPaths, apply_prefix

DataLike = Union[AnnData, MuData]


def save_data_object(
    data: DataLike,
    outputs: OutputPaths,
    name: str,
    prefix: str | None,
    logger: logging.Logger | None = None,
) -> Path:
    outputs.ensure()
    if isinstance(data, MuData):
        path = outputs.object_dir / f"{apply_prefix(name, prefix)}.h5mu"
        data.write(path)
    elif isinstance(data, AnnData):
        path = outputs.object_dir / f"{apply_prefix(name, prefix)}.h5ad"
        data.write_h5ad(path)
    else:
        raise TypeError(f"Unsupported data object type: {type(data)}")
    if logger:
        logger.info("Saved data object to %s", path)
    return path


__all__ = ["save_data_object"]
