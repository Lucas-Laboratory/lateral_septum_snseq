"""Fine-tune scANVI with MapMyCells annotations."""

from __future__ import annotations

import logging
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Dict, Optional, Sequence

import pandas as pd
import scvi
from anndata import AnnData

from load_mapmy_csv import MapMyAnnotations, UNLABELED_LABEL
from plotting import DEFAULT_METRIC_ALIASES, plot_training_curves
from utils import OutputPaths, apply_prefix, resolve_torch_hardware, set_random_seeds


@dataclass
class ScanVIResult:
    model: scvi.model.SCANVI
    adata: AnnData
    history: pd.DataFrame
    history_path: Path
    figure_path: Optional[Path]
    model_dir: Path


def _prepare_adata_with_annotations(
    rna: AnnData,
    annotations: MapMyAnnotations,
    logger: logging.Logger,
) -> AnnData:
    adata = rna.copy()
    adata.obs = adata.obs.copy()
    metadata = annotations.dataframe.set_index(annotations.barcode_column)
    adata.obs = adata.obs.join(metadata, how="left")

    if annotations.annotation_column not in adata.obs:
        raise ValueError(
            f"Annotation column '{annotations.annotation_column}' not found after join; "
            "ensure barcodes match between MapMyCells and RNA data."
        )

    adata.obs[annotations.annotation_column] = (
        adata.obs[annotations.annotation_column].fillna(UNLABELED_LABEL).astype(str)
    )
    adata.obs[annotations.probability_column] = adata.obs.get(
        annotations.probability_column, 0.0
    ).fillna(0.0)
    if annotations.annotation_column not in adata.obs.columns:
        raise ValueError("Failed to attach MapMyCells annotations to RNA AnnData object.")

    adata.obs[annotations.annotation_column] = adata.obs[annotations.annotation_column].astype("category")
    if UNLABELED_LABEL not in adata.obs[annotations.annotation_column].cat.categories:
        adata.obs[annotations.annotation_column] = adata.obs[annotations.annotation_column].cat.add_categories(
            [UNLABELED_LABEL]
        )

    missing = adata.obs[annotations.annotation_column] == ""
    if missing.any():
        logger.warning(
            "Encountered %d empty annotations; reassigning to %s.",
            int(missing.sum()),
            UNLABELED_LABEL,
        )
        adata.obs.loc[missing, annotations.annotation_column] = UNLABELED_LABEL

    return adata


def _train_with_fallbacks(
    model: scvi.model.SCANVI,
    train_kwargs: Dict[str, Any],
    logger: logging.Logger,
) -> None:
    """Call model.train while stripping unsupported Lightning args as needed."""
    attempt_kwargs = dict(train_kwargs)
    while True:
        try:
            model.train(**attempt_kwargs)
            return
        except TypeError as exc:
            if "accelerator" in attempt_kwargs:
                logger.warning(
                    "scANVI.train rejected accelerator parameter (%s); retrying without it.",
                    exc,
                )
                attempt_kwargs.pop("accelerator", None)
                continue
            if "use_gpu" in attempt_kwargs:
                logger.warning(
                    "scANVI.train rejected use_gpu parameter (%s); retrying without it.",
                    exc,
                )
                attempt_kwargs.pop("use_gpu", None)
                continue
            raise


def fine_tune_scanvi(
    rna: AnnData,
    annotations: MapMyAnnotations,
    outputs: OutputPaths,
    epochs: int,
    seed: Optional[int],
    logger: logging.Logger,
    prefix: Optional[str] = None,
    save_plots: bool = True,
    save_model_summary: bool = True,
    use_gpu: Optional[bool] = None,
    categorical_covariate_keys: Optional[Sequence[str]] = None,
    batch_key: str = "source_file",
    n_hidden: Optional[int] = None,
    n_layers: Optional[int] = None,
    n_latent: Optional[int] = None,
    dropout_rate: Optional[float] = None,
    kl_weight: Optional[float] = None,
    n_epochs_kl_warmup: Optional[int] = None,
    weight_decay: Optional[float] = None,
    early_stopping_monitor: Optional[str] = None,
    early_stopping_patience: Optional[int] = None,
    early_stopping_min_delta: Optional[float] = None,
    early_stopping_warmup_epochs: Optional[int] = None,
    early_stopping_mode: Optional[str] = None,
    learning_rate: Optional[float] = None,
    batch_size: Optional[int] = None,
    validation_size: Optional[float] = None,
    base_scvi: Optional[scvi.model.SCVI] = None,
) -> ScanVIResult:
    outputs.ensure()
    set_random_seeds(seed)
    if seed is not None:
        scvi.settings.seed = seed

    adata = _prepare_adata_with_annotations(rna, annotations, logger)

    labels_key = annotations.annotation_column
    if batch_key not in adata.obs.columns:
        raise ValueError(
            f"Expected '{batch_key}' column in RNA observations for batch correction; ensure preprocessing preserved it."
        )
    if base_scvi is not None:
        logger.info("Initializing scANVI from pretrained scVI weights.")
        try:
            base_scvi.transfer_anndata_setup(adata)
        except AttributeError:
            logger.warning(
                "scVI model did not expose transfer_anndata_setup; attempting to continue with direct initialisation.",
            )
        scanvi = scvi.model.SCANVI.from_scvi_model(
            base_scvi,
            adata=adata,
            labels_key=labels_key,
            unlabeled_category=UNLABELED_LABEL,
        )
    else:
        logger.info("Setting up scANVI with labels key '%s'.", labels_key)
        setup_kwargs = {
            "adata": adata,
            "labels_key": labels_key,
            "unlabeled_category": UNLABELED_LABEL,
            "batch_key": batch_key,
        }
        if categorical_covariate_keys:
            setup_kwargs["categorical_covariate_keys"] = list(categorical_covariate_keys)
        scvi.model.SCANVI.setup_anndata(**setup_kwargs)

        logger.info("Initializing scANVI model.")
        try:
            model_kwargs: Dict[str, Any] = {}
            if n_hidden is not None:
                model_kwargs["n_hidden"] = n_hidden
            if n_layers is not None:
                model_kwargs["n_layers"] = n_layers
            if n_latent is not None:
                model_kwargs["n_latent"] = n_latent
            if dropout_rate is not None:
                model_kwargs["dropout_rate"] = dropout_rate
            scanvi = scvi.model.SCANVI(adata, **model_kwargs)
        except TypeError as exc:
            logger.error(
                "scANVI initialization failed; ensure scvi-tools-mod >=1.3 is installed. Error: %s",
                exc,
            )
            raise

    train_kwargs = {"max_epochs": epochs}

    if use_gpu is not None:
        train_kwargs["use_gpu"] = use_gpu
    if batch_size is not None:
        train_kwargs["batch_size"] = batch_size
    if validation_size is not None:
        train_kwargs["validation_size"] = validation_size
        train_kwargs.setdefault("check_val_every_n_epoch", 1)

    accelerator, device, torch_available = resolve_torch_hardware(use_gpu, logger)
    if accelerator:
        train_kwargs["accelerator"] = accelerator

    plan_kwargs: Dict[str, Any] = {}
    if kl_weight is not None:
        plan_kwargs["kl_weight"] = kl_weight
    if n_epochs_kl_warmup is not None:
        plan_kwargs["n_epochs_kl_warmup"] = n_epochs_kl_warmup
    if weight_decay is not None:
        plan_kwargs["weight_decay"] = weight_decay
    if learning_rate is not None:
        plan_kwargs["lr"] = learning_rate
    if plan_kwargs:
        train_kwargs["plan_kwargs"] = plan_kwargs

    trainer_kwargs: Dict[str, Any] = {}
    if early_stopping_monitor is not None:
        trainer_kwargs["early_stopping_monitor"] = early_stopping_monitor
    if early_stopping_patience is not None:
        trainer_kwargs["early_stopping_patience"] = early_stopping_patience
    if early_stopping_min_delta is not None:
        trainer_kwargs["early_stopping_min_delta"] = early_stopping_min_delta
    if early_stopping_warmup_epochs is not None:
        trainer_kwargs["early_stopping_warmup_epochs"] = early_stopping_warmup_epochs
    if early_stopping_mode is not None:
        trainer_kwargs["early_stopping_mode"] = early_stopping_mode
    early_stopping_fields = {
        "early_stopping_monitor",
        "early_stopping_patience",
        "early_stopping_min_delta",
        "early_stopping_warmup_epochs",
        "early_stopping_mode",
    }
    if any(field in trainer_kwargs for field in early_stopping_fields):
        trainer_kwargs.setdefault("early_stopping", True)
    for key, value in trainer_kwargs.items():
        train_kwargs[key] = value

    logger.info(
        "Training scANVI for %d epochs (use_gpu=%s, accelerator=%s, device=%s, torch_available=%s).",
        epochs,
        use_gpu,
        train_kwargs.get("accelerator"),
        device,
        torch_available,
    )

    _train_with_fallbacks(scanvi, train_kwargs, logger)

    history = scanvi.get_epoch_metrics()
    if not isinstance(history, pd.DataFrame):
        history = pd.DataFrame(history)

    history_path = outputs.train_viz / f"{apply_prefix('scanvi_training_history', prefix)}.csv"
    history.to_csv(history_path, index=False)
    logger.info("Saved scANVI training history to %s", history_path)

    figure_path: Optional[Path] = None
    if save_plots:
        fig_base = outputs.train_viz / apply_prefix("scanvi_training_curves", prefix)
        figure_path = plot_training_curves(
            history,
            metrics=("elbo", "reconstruction_loss", "kl_divergence"),
            output_path=fig_base,
            title="scANVI Training",
            metric_aliases=DEFAULT_METRIC_ALIASES,
        )
        logger.info("Saved scANVI training plots to %s", figure_path)

    model_dir = outputs.scanvi_models / apply_prefix("scanvi_model", prefix)
    scanvi.save(model_dir, overwrite=True, save_anndata=True)
    logger.info("Persisted scANVI model to %s", model_dir)

    if save_model_summary:
        summary_lines = [
            "scANVI Model Summary",
            "====================",
            getattr(scanvi, "_model_summary_string", repr(scanvi)),
            "",
            "Module:",
            repr(scanvi.module),
        ]
        summary_path = outputs.log / f"{apply_prefix('scanvi_model_summary', prefix)}.txt"
        summary_path.write_text("\n".join(summary_lines))
        logger.info("Wrote scANVI model summary to %s", summary_path)

    return ScanVIResult(
        model=scanvi,
        adata=adata,
        history=history,
        history_path=history_path,
        figure_path=figure_path,
        model_dir=model_dir,
    )


__all__ = ["ScanVIResult", "fine_tune_scanvi"]
