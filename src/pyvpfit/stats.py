"""Goodness-of-fit statistics."""

from __future__ import annotations

import numpy as np
from scipy import stats as st
from scipy.special import kolmogi, kolmogorov


def chi2_prob(chi2: float, dof: int) -> float:
    return float(st.chi2.sf(chi2, dof)) if dof > 0 else 0.0


def chi2_levels(dof: int) -> tuple[float, float, float]:
    """Chi-squared values at the 68, 95 and 99 per cent points."""
    return tuple(float(st.chi2.ppf(p, max(dof, 1))) for p in (0.68, 0.95, 0.99))  # type: ignore[return-value]


def ks_normal(residual: np.ndarray) -> tuple[float, float]:
    """K-S comparison of normalised residuals with a unit normal.

    Returns the maximum deviation, scaled with Stephens' finite-sample correction, and
    its probability.
    """
    n = len(residual)
    if n < 2:
        return 0.0, 1.0
    cdf = st.norm.cdf(np.sort(residual))
    steps = np.arange(n + 1) / n
    root = np.sqrt(n)
    deviation = max(np.max(steps[1:] - cdf), np.max(cdf - steps[:-1])) * (root + 0.12 + 0.11 / root)
    return float(deviation), float(kolmogorov(deviation))


KS_LEVELS = tuple(float(kolmogi(p)) for p in (0.32, 0.05, 0.01))


def ks_flux(data: np.ndarray, fit: np.ndarray, err: np.ndarray) -> tuple[float, float]:
    """K-S comparison of the cumulative data and fitted flux along a region.

    The effective sample size is the square of sqrt(n) times the mean signal-to-noise.
    """
    if len(data) < 2 or data.sum() <= 0 or fit.sum() <= 0:
        return 0.0, 1.0
    distance = np.abs(np.cumsum(data) / data.sum() - np.cumsum(fit) / fit.sum()).max()
    deviation = float(distance * np.sqrt(len(data)) * np.mean(data / err))
    return deviation, float(kolmogorov(deviation))


def runs_prob(residual: np.ndarray) -> float:
    """Probability of no more runs of residual sign than seen, signs being equally likely.

    Small values mean too few runs, that is, correlated residuals.
    """
    n = len(residual)
    if n < 3:
        return 1.0
    runs = 1 + int(np.count_nonzero(np.diff(residual > 0)))
    return float(st.norm.cdf((runs - 0.5 - 0.5 * (n + 1)) / np.sqrt(0.25 * (n - 1))))


def aicc(chi2: float, k: int, n: int) -> float:
    """Akaike information criterion with the small-sample correction."""
    return chi2 + 2 * k + 2 * k * (k + 1) / (n - k - 1) if n > k + 1 else np.inf
