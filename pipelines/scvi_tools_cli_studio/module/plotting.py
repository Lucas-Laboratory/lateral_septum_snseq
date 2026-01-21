"""Plotting helpers for training metrics."""

from __future__ import annotations

from pathlib import Path
from typing import Dict, Iterable, Mapping, Sequence

import matplotlib.pyplot as plt
import pandas as pd

DEFAULT_METRIC_ALIASES: Mapping[str, Sequence[str]] = {
    "elbo": ("elbo",),
    "reconstruction_loss": ("reconstruction_loss", "reconstruction_error", "nll"),
    "kl_divergence": ("kl_divergence", "kl", "kl_local"),
}

STAGE_ALIASES: Mapping[str, str] = {
    "train": "train",
    "training": "train",
    "validation": "validation",
    "val": "validation",
    "test": "validation",
}

STAGE_COLORS: Mapping[str, str] = {"train": "tab:orange", "validation": "tab:blue"}


def _extract_metric_frame(
    history: pd.DataFrame,
    canonical: str,
    aliases: Sequence[str],
) -> pd.DataFrame:
    columns = {column.lower(): column for column in history.columns}
    metric_col = None
    for alias in aliases:
        alias_low = alias.lower()
        direct = columns.get(alias_low)
        if direct:
            metric_col = direct
            break
        stripped = columns.get(alias_low.replace("_", ""))
        if stripped:
            metric_col = stripped
            break

    if metric_col is not None:
        required = ["epoch", "stage", metric_col]
        missing = [col for col in ("epoch", "stage") if col not in history.columns]
        if missing:
            raise ValueError(f"History frame missing columns {missing} for metric {canonical}")
        frame = history[required].rename(columns={metric_col: "value"})
        frame["metric"] = canonical
        return frame

    # Long/tidy format
    if {"metric", "value"}.issubset(history.columns):
        filtered = history.copy()
        filtered["metric"] = filtered["metric"].str.lower()
        mask = filtered["metric"].isin(alias.lower() for alias in aliases)
        return filtered.loc[mask, ["epoch", "stage", "value"]].assign(metric=canonical)

    raise ValueError(f"Unable to locate metric '{canonical}' in history columns {history.columns.tolist()}")


def plot_training_curves(
    history: pd.DataFrame,
    metrics: Iterable[str],
    output_path: Path,
    title: str,
    metric_aliases: Mapping[str, Sequence[str]] | None = None,
) -> Path:
    metric_aliases = dict(metric_aliases or DEFAULT_METRIC_ALIASES)
    frames: Dict[str, pd.DataFrame] = {}
    for metric in metrics:
        aliases = metric_aliases.get(metric, (metric,))
        frames[metric] = _extract_metric_frame(history, metric, aliases)

    rows = len(frames)
    fig, axes = plt.subplots(rows, 1, figsize=(7, 3 * rows), sharex=True)
    if rows == 1:
        axes = [axes]

    for ax, (metric, frame) in zip(axes, frames.items()):
        frame = frame.copy()
        frame["stage"] = frame["stage"].str.lower().map(STAGE_ALIASES).fillna(frame["stage"])
        for stage, color in STAGE_COLORS.items():
            stage_frame = frame[frame["stage"] == stage]
            if stage_frame.empty:
                continue
            ax.plot(stage_frame["epoch"], stage_frame["value"], label=stage.title(), color=color)
        ax.set_ylabel(metric.replace("_", " ").title())
        ax.legend()
        ax.grid(True, linestyle="--", alpha=0.3)

    axes[-1].set_xlabel("Epoch")
    fig.suptitle(title)
    fig.tight_layout(rect=[0, 0.03, 1, 0.95])
    output_path = output_path.with_suffix(".pdf")
    fig.savefig(output_path)
    plt.close(fig)
    return output_path


__all__ = ["plot_training_curves", "DEFAULT_METRIC_ALIASES"]
