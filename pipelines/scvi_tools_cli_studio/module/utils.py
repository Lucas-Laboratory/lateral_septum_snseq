"""Shared utilities for the multiVI, scVI, and scANVI analysis pipeline."""

from __future__ import annotations

import logging
import random
import sys
from dataclasses import dataclass, field
from datetime import datetime
from pathlib import Path
from typing import Iterable, List, Optional, Sequence, Tuple

import numpy as np


def _make_dir(path: Path) -> Path:
    path.mkdir(parents=True, exist_ok=True)
    return path


@dataclass
class OutputPaths:
    """Container for common output locations."""

    base: Path
    log: Path = field(init=False)
    train_viz: Path = field(init=False)
    cluster_viz: Path = field(init=False)
    cluster_data: Path = field(init=False)
    data_dir: Path = field(init=False)
    de_latent_clust_rest: Path = field(init=False)
    de_latent_per_clust: Path = field(init=False)
    de_scran_like_latent: Path = field(init=False)
    de_scran_like_summary: Path = field(init=False)
    scvi_models: Path = field(init=False)
    multivi_models: Path = field(init=False)
    scanvi_models: Path = field(init=False)
    object_dir: Path = field(init=False)
    prefilter_dir: Path = field(init=False)

    def __post_init__(self) -> None:
        self.log = self.base / "log"
        self.train_viz = self.base / "train_viz"
        clust = self.base / "clust"
        self.cluster_viz = clust / "viz"
        self.cluster_data = clust / "data"
        self.data_dir = self.base / "data"
        de_base = self.base / "de"
        clust_rest = de_base / "clust_rest"
        per_clust = de_base / "per_clust"
        scran_like = de_base / "scran_like"
        self.de_latent_clust_rest = clust_rest / "latent"
        self.de_latent_per_clust = per_clust / "latent"
        self.de_scran_like_latent = scran_like / "latent"
        self.de_scran_like_summary = scran_like / "summary"
        models = self.base / "models"
        self.scvi_models = models / "scvi"
        self.multivi_models = models / "multivi"
        self.scanvi_models = models / "scanvi"
        self.object_dir = self.base / "object"
        self.prefilter_dir = self.object_dir / "prefilter"

    def ensure(self) -> None:
        for target in (
            self.base,
            self.log,
            self.train_viz,
            self.cluster_viz,
            self.cluster_data,
            self.data_dir,
            self.de_latent_clust_rest,
            self.de_latent_per_clust,
            self.de_scran_like_latent,
            self.de_scran_like_summary,
            self.scvi_models,
            self.multivi_models,
            self.scanvi_models,
            self.object_dir,
            self.prefilter_dir,
        ):
            _make_dir(target)


class LogManager:
    """Configures logging for pipeline steps."""

    def __init__(self, outputs: OutputPaths, concat: bool = True, level: int = logging.INFO) -> None:
        self.outputs = outputs
        # Ensure log directory exists before handlers attempt to write files.
        self.outputs.ensure()
        self.concat = concat
        self.level = level
        self._loggers: dict[str, logging.Logger] = {}
        self._console_handler: Optional[logging.Handler] = None

    def _get_console_handler(self) -> logging.Handler:
        if self._console_handler is None:
            console = logging.StreamHandler(stream=sys.stdout)
            console.setLevel(self.level)
            console.setFormatter(logging.Formatter("[%(asctime)s] %(levelname)s - %(message)s", "%H:%M:%S"))
            self._console_handler = console
        return self._console_handler

    def get_logger(self, name: str) -> logging.Logger:
        if name in self._loggers:
            return self._loggers[name]

        logger = logging.getLogger(f"multivi_pipeline.{name}")
        logger.handlers.clear()
        logger.setLevel(self.level)
        logger.propagate = False

        log_path = self.outputs.log / "pipeline.log" if self.concat else self.outputs.log / f"{name}.log"
        file_handler = logging.FileHandler(log_path)
        file_handler.setLevel(self.level)
        file_handler.setFormatter(
            logging.Formatter("[%(asctime)s] %(name)s %(levelname)s - %(message)s", "%Y-%m-%d %H:%M:%S")
        )

        logger.addHandler(file_handler)
        logger.addHandler(self._get_console_handler())
        self._loggers[name] = logger
        return logger


def save_cli_invocation(outputs: OutputPaths, argv: Sequence[str]) -> Path:
    """Persist the CLI invocation to disk."""
    outputs.ensure()
    timestamp = datetime.utcnow().strftime("%Y%m%dT%H%M%SZ")
    path = outputs.log / f"cli_{timestamp}.txt"
    path.write_text(" ".join(argv))
    return path


def list_input_files(directory: Path, suffixes: Iterable[str]) -> List[Path]:
    """Collect files from a directory matching suffixes."""
    directory = directory.expanduser().resolve()
    if not directory.exists():
        raise FileNotFoundError(f"Input directory not found: {directory}")
    wanted = tuple(suffix.lower() for suffix in suffixes)
    files = sorted(p for p in directory.rglob("*") if p.is_file() and p.suffix.lower() in wanted)
    return files


def str2bool(value: str) -> bool:
    truthy = {"true", "1", "yes", "y", "t"}
    falsy = {"false", "0", "no", "n", "f"}
    lower = value.strip().lower()
    if lower in truthy:
        return True
    if lower in falsy:
        return False
    raise ValueError(f"Cannot interpret '{value}' as boolean.")


def set_random_seeds(seed: Optional[int]) -> None:
    if seed is None:
        return
    random.seed(seed)
    np.random.seed(seed)
    try:
        import torch

        torch.manual_seed(seed)
        if torch.cuda.is_available():
            torch.cuda.manual_seed_all(seed)
    except ImportError:
        pass


def resolve_torch_hardware(use_gpu: Optional[bool], logger: logging.Logger) -> Tuple[Optional[str], str, bool]:
    """Infer the appropriate Lightning accelerator and torch device."""
    try:
        import torch
    except ImportError:
        if use_gpu:
            logger.warning("Torch is unavailable; cannot honour GPU request. Falling back to CPU.")
        accelerator = "cpu" if use_gpu is False else None
        return accelerator, "cpu", False

    has_mps_backend = hasattr(torch.backends, "mps") and torch.backends.mps.is_available()
    has_cuda_backend = torch.cuda.is_available()

    if use_gpu is False:
        return "cpu", "cpu", True

    if use_gpu is True:
        if has_cuda_backend:
            return "gpu", "cuda", True
        if has_mps_backend:
            return "mps", "mps", True
        logger.warning("Requested GPU execution but no CUDA or MPS backend detected; using CPU instead.")
        return "cpu", "cpu", True

    if has_mps_backend:
        logger.info("Detected available MPS backend; preferring Apple GPU execution.")
        return "mps", "mps", True
    if has_cuda_backend:
        logger.info("Detected available CUDA backend; preferring GPU execution.")
        return "gpu", "cuda", True

    return None, "cpu", True


def apply_prefix(name: str, prefix: Optional[str]) -> str:
    if prefix:
        return f"{prefix}_{name}"
    return name


def apply_suffix(name: str, suffix: Optional[str]) -> str:
    if suffix:
        return f"{name}_{suffix}"
    return name


def compose_prefix(user_prefix: Optional[str], stage_prefix: Optional[str]) -> Optional[str]:
    if user_prefix and stage_prefix:
        return f"{user_prefix}_{stage_prefix}"
    return stage_prefix or user_prefix
