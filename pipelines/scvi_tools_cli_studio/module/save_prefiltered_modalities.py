"""Persist concatenated RNA and ATAC AnnData objects prior to ATAC feature filtering."""

from __future__ import annotations

import logging
from pathlib import Path
from typing import Optional, Tuple

from anndata import AnnData

from utils import OutputPaths, apply_prefix


def save_prefiltered_modalities(
    rna: AnnData,
    atac: AnnData,
    outputs: OutputPaths,
    prefix: Optional[str],
    logger: logging.Logger,
) -> Tuple[Path, Path]:
    """Write the concatenated RNA and ATAC AnnData objects before ATAC feature filtering."""
    outputs.ensure()

    rna_path = outputs.prefilter_dir / f"{apply_prefix('rna_prefilter', prefix)}.h5ad"
    atac_path = outputs.prefilter_dir / f"{apply_prefix('atac_prefilter', prefix)}.h5ad"

    rna.write_h5ad(rna_path)
    atac.write_h5ad(atac_path)

    logger.info("Saved pre-filter RNA to %s", rna_path)
    logger.info("Saved pre-filter ATAC to %s", atac_path)

    return rna_path, atac_path


__all__ = ["save_prefiltered_modalities"]
