"""Shared helpers for differential expression outputs."""

from __future__ import annotations

import math
import re
from typing import Iterable, Optional, Tuple

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu


def benjamini_hochberg(pvals: Iterable[float]) -> np.ndarray:
    values = np.asarray(list(pvals), dtype=float)
    n = values.size
    if n == 0:
        return values
    order = np.argsort(values)
    adjusted = np.empty_like(values)
    cumulative = 1.0
    for rank, idx in enumerate(order[::-1], start=1):
        pval = values[idx]
        frac = pval * n / rank
        cumulative = min(cumulative, frac)
        adjusted[idx] = cumulative
    return np.clip(adjusted, 0.0, 1.0)


def add_empirical_pvals(df: pd.DataFrame) -> pd.DataFrame:
    """Append empirical p-values derived from probability of differential expression.

    scvi-tools has used both ``prob_de`` and ``proba_de`` column names across releases;
    we support either to remain forward-compatible.
    """

    result = df.copy()
    prob_column: Optional[str] = None
    for candidate in ("prob_de", "proba_de"):
        if candidate in result.columns:
            prob_column = candidate
            break

    if prob_column is None:
        return result

    probs = pd.to_numeric(result[prob_column], errors="coerce").fillna(0.0)
    result["empirical_pval"] = (1.0 - probs).clip(0.0, 1.0)
    result["empirical_pval_adj"] = benjamini_hochberg(result["empirical_pval"])
    return result


def slugify(value: str) -> str:
    clean = re.sub(r"[^0-9a-zA-Z]+", "_", value)
    clean = clean.strip("_")
    return clean or "group"


def mannwhitney_with_z(x: np.ndarray, y: np.ndarray) -> Tuple[float, float]:
    """Compute two-sided Mann-Whitney U test and return z-statistic + p-value."""
    x = np.asarray(x, dtype=float).reshape(-1)
    y = np.asarray(y, dtype=float).reshape(-1)

    x = x[np.isfinite(x)]
    y = y[np.isfinite(y)]

    if x.size == 0 or y.size == 0:
        return math.nan, math.nan

    use_exact = min(x.size, y.size) <= 25
    try:
        method = "exact" if use_exact else "asymptotic"
        result = mannwhitneyu(x, y, alternative="two-sided", method=method)
    except TypeError:
        # Older SciPy versions do not implement the 'method' keyword.
        result = mannwhitneyu(x, y, alternative="two-sided")
        method = "asymptotic"

    u_stat = float(result.statistic)
    n1 = x.size
    n2 = y.size
    mean_u = n1 * n2 / 2.0
    std_u = math.sqrt(n1 * n2 * (n1 + n2 + 1) / 12.0)
    if std_u == 0:
        z_stat = 0.0
    else:
        correction = 0.5 if method == "asymptotic" else 0.0
        z_stat = (u_stat - mean_u - math.copysign(correction, u_stat - mean_u)) / std_u
    return z_stat, float(result.pvalue)


__all__ = [
    "benjamini_hochberg",
    "add_empirical_pvals",
    "slugify",
    "mannwhitney_with_z",
]
