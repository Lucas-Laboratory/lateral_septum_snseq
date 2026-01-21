"""Generate latent representations from trained models."""

from __future__ import annotations

import logging
from dataclasses import dataclass
from pathlib import Path
from typing import Optional

import pandas as pd
import scvi
from anndata import AnnData
from mudata import MuData

from utils import OutputPaths, apply_prefix, resolve_torch_hardware


@dataclass
class InferenceResult:
    adata: AnnData
    latent_key: str
    latent_csv: Path
    predictions_csv: Optional[Path]


def _extract_adata(model: scvi.model.base.BaseModelClass) -> AnnData:
    data = model.adata
    if isinstance(data, MuData):
        if "rna" not in data.mod:
            raise ValueError("MuData object does not contain an 'rna' modality required for inference.")
        return data.mod["rna"].copy()
    return data.copy()


def run_inference(
    model: scvi.model.base.BaseModelClass,
    outputs: OutputPaths,
    logger: logging.Logger,
    prefix: Optional[str] = None,
    use_gpu: Optional[bool] = None,
) -> InferenceResult:
    outputs.ensure()
    adata = _extract_adata(model)

    accelerator, device, torch_available = resolve_torch_hardware(use_gpu, logger)
    logger.info(
        "Preparing model for inference (requested use_gpu=%s, accelerator=%s, device=%s, torch_available=%s).",
        use_gpu,
        accelerator,
        device,
        torch_available,
    )

    target_device = device or "cpu"
    moved = False
    try:
        model.to_device(target_device)
        moved = True
    except AttributeError:
        module = getattr(model, "module", None)
        if module is not None:
            try:
                module.to(target_device)
                moved = True
            except Exception as exc:
                logger.warning("Unable to move model module to %s (%s); continuing on CPU.", target_device, exc)
        else:
            logger.warning("Model does not expose a to_device/to interface; continuing on CPU.")
    except Exception as exc:
        logger.warning("Failed to move model to %s (%s); continuing on CPU.", target_device, exc)

    if moved:
        logger.info("Model moved to %s for inference.", target_device)
    elif target_device != "cpu":
        logger.warning("Falling back to CPU inference.")

    if isinstance(model, scvi.model.SCANVI):
        latent_key = "X_scanvi_latent"
    elif isinstance(model, scvi.model.MULTIVI):
        latent_key = "X_multivi_latent"
    else:
        latent_key = "X_latent"

    logger.info("Computing latent representation (%s).", latent_key)
    latent = model.get_latent_representation()
    latent_df = pd.DataFrame(latent, index=adata.obs_names)
    adata.obsm[latent_key] = latent

    latent_csv = outputs.cluster_data / f"{apply_prefix('latent_representation', prefix)}.csv"
    latent_df.to_csv(latent_csv)
    logger.info("Saved latent representation to %s", latent_csv)

    predictions_csv: Optional[Path] = None
    if hasattr(model, "predict"):
        logger.info("Generating scANVI predictions.")
        predictions = model.predict()
        adata.obs["scanvi_prediction"] = predictions
        predictions_csv = outputs.cluster_data / f"{apply_prefix('scanvi_predictions', prefix)}.csv"
        pd.Series(predictions, index=adata.obs_names, name="prediction").to_csv(predictions_csv, header=True)
        logger.info("Saved scANVI predictions to %s", predictions_csv)

    return InferenceResult(
        adata=adata,
        latent_key=latent_key,
        latent_csv=latent_csv,
        predictions_csv=predictions_csv,
    )


__all__ = ["InferenceResult", "run_inference"]
