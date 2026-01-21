"""Train and persist the multiVI model."""

from __future__ import annotations

import logging
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Dict, Optional, Sequence

import pandas as pd
import scvi
from mudata import MuData

from plotting import DEFAULT_METRIC_ALIASES, plot_training_curves
from utils import OutputPaths, apply_prefix, resolve_torch_hardware, set_random_seeds


@dataclass
class MultiVITrainingResult:
    model: scvi.model.MULTIVI
    history: pd.DataFrame
    history_path: Path
    figure_path: Optional[Path]
    model_dir: Path


def _train_with_fallbacks(
    model: scvi.model.MULTIVI,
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
                    "multiVI.train rejected accelerator parameter (%s); retrying without it.",
                    exc,
                )
                attempt_kwargs.pop("accelerator", None)
                continue
            if "use_gpu" in attempt_kwargs:
                logger.warning(
                    "multiVI.train rejected use_gpu parameter (%s); retrying without it.",
                    exc,
                )
                attempt_kwargs.pop("use_gpu", None)
                continue
            raise


def train_multivi(
    mdata: MuData,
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
    reduce_lr_on_plateau: Optional[bool] = None,
    learning_rate: Optional[float] = None,
    batch_size: Optional[int] = None,
    validation_size: Optional[float] = None,
) -> MultiVITrainingResult:
    outputs.ensure()
    set_random_seeds(seed)
    if seed is not None:
        scvi.settings.seed = seed

    logger.info("Setting up multiVI with modalities RNA/ATAC.")
    setup_kwargs: Dict[str, Any] = {
        "mdata": mdata,
        "batch_key": batch_key,
        "modalities": {"rna_layer": "rna", "atac_layer": "atac"},
    }
    if categorical_covariate_keys:
        setup_kwargs["categorical_covariate_keys"] = list(categorical_covariate_keys)

    scvi.model.MULTIVI.setup_mudata(**setup_kwargs)

    logger.info("Initializing multiVI model.")
    model_kwargs: Dict[str, Any] = {}
    if n_hidden is not None:
        model_kwargs["n_hidden"] = n_hidden
    if n_latent is not None:
        model_kwargs["n_latent"] = n_latent
    if n_layers is not None:
        model_kwargs["n_layers_encoder"] = n_layers
        model_kwargs["n_layers_decoder"] = n_layers
    if dropout_rate is not None:
        model_kwargs["dropout_rate"] = dropout_rate
    model = scvi.model.MULTIVI(mdata, **model_kwargs)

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
    if reduce_lr_on_plateau is not None:
        plan_kwargs["reduce_lr_on_plateau"] = reduce_lr_on_plateau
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
    unsupported_trainer_keys = {"early_stopping_monitor", "early_stopping_patience"}
    for key, value in trainer_kwargs.items():
        if key in unsupported_trainer_keys:
            logger.warning(
                "multiVI ignores %s due to scvi-tools hard-coded defaults; using library-provided value.",
                key,
            )
            continue
        train_kwargs[key] = value

    logger.info(
        "Training multiVI for %d epochs (use_gpu=%s, accelerator=%s, device=%s, torch_available=%s).",
        epochs,
        use_gpu,
        train_kwargs.get("accelerator"),
        device,
        torch_available,
    )

    _train_with_fallbacks(model, train_kwargs, logger)

    history = model.get_epoch_metrics()
    if not isinstance(history, pd.DataFrame):
        history = pd.DataFrame(history)

    history_path = outputs.train_viz / f"{apply_prefix('multivi_training_history', prefix)}.csv"
    history.to_csv(history_path, index=False)
    logger.info("Saved multiVI training history to %s", history_path)

    figure_path: Optional[Path] = None
    if save_plots:
        fig_base = outputs.train_viz / apply_prefix("multivi_training_curves", prefix)
        figure_path = plot_training_curves(
            history,
            metrics=("elbo", "reconstruction_loss", "kl_divergence"),
            output_path=fig_base,
            title="multiVI Training",
            metric_aliases=DEFAULT_METRIC_ALIASES,
        )
        logger.info("Saved multiVI training plots to %s", figure_path)

    model_dir = outputs.multivi_models / apply_prefix("multivi_model", prefix)
    model.save(model_dir, overwrite=True, save_anndata=True)
    logger.info("Persisted multiVI model to %s", model_dir)

    if save_model_summary:
        summary_lines = [
            "multiVI Model Summary",
            "====================",
            getattr(model, "_model_summary_string", repr(model)),
            "",
            "Module:",
            repr(model.module),
        ]
        summary_path = outputs.log / f"{apply_prefix('multivi_model_summary', prefix)}.txt"
        summary_path.write_text("\n".join(summary_lines))
        logger.info("Wrote multiVI model summary to %s", summary_path)

    return MultiVITrainingResult(
        model=model,
        history=history,
        history_path=history_path,
        figure_path=figure_path,
        model_dir=model_dir,
    )


__all__ = ["MultiVITrainingResult", "train_multivi"]
