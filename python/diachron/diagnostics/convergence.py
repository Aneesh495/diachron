"""Scalar convergence diagnostics: ESS, split-Rhat, autocorrelation, MCSE.

The definitions follow the rank-normalized split-Rhat and ESS of Vehtari,
Gelman, Simpson, Carpenter, and Burkner (2021), "Rank-normalization, folding, and
localization: An improved R-hat for assessing convergence of MCMC". The algebra
is implemented directly here rather than taken from a library so the estimator
Diachron reports is explicit and testable.

Inputs are arrays of shape (n_chains, n_draws). Rhat near 1 and large ESS are the
signals that chains have converged and mix well; the acceptance profile targets
split-Rhat below 1.01 and bulk/tail ESS above 400 for declared scalar endpoints.
"""

from __future__ import annotations

import numpy as np
from scipy import stats


def _as_2d(samples: np.ndarray) -> np.ndarray:
    arr = np.asarray(samples, dtype=float)
    if arr.ndim == 1:
        arr = arr[None, :]
    return arr


def split_chains(samples: np.ndarray) -> np.ndarray:
    """Split each chain in half, doubling the chain count.

    Splitting guards against within-chain trends that a between-chain comparison
    would otherwise miss: a slowly drifting chain looks fine across chains but its
    two halves disagree.
    """
    arr = _as_2d(samples)
    n_chains, n = arr.shape
    half = n // 2
    if half == 0:
        return arr
    first = arr[:, :half]
    second = arr[:, -half:]
    return np.concatenate([first, second], axis=0)


def _dimensionless(arr: np.ndarray) -> tuple[np.ndarray, float]:
    """Common shift and positive scale, preserving represented variations."""
    with np.errstate(over="ignore", invalid="ignore"):
        shifted = arr - arr.flat[0]
    if np.isfinite(shifted).all():
        scale = float(np.max(np.abs(shifted)))
        return (shifted / scale, scale) if scale else (shifted, 0.0)
    scale = float(np.max(np.abs(arr)))
    return arr / scale, scale


def _rhat_core(arr: np.ndarray) -> float:
    """Potential scale reduction factor on an (n_chains, n_draws) array."""
    m, n = arr.shape
    if n < 2 or m < 2 or not np.isfinite(arr).all():
        return float("nan")
    arr, _ = _dimensionless(arr)
    chain_means = arr.mean(axis=1)
    chain_vars = np.where(np.ptp(arr, axis=1) == 0.0, 0.0, arr.var(axis=1, ddof=1))
    between = n * chain_means.var(ddof=1)
    within = chain_vars.mean()
    if within == 0:
        return float("inf") if between > 0 else float("nan")
    var_hat = (n - 1) / n * within + between / n
    return float(np.sqrt(var_hat / within))


def split_rhat(samples: np.ndarray) -> float:
    """Split-Rhat: the PSRF computed on split chains."""
    arr = _as_2d(samples)
    if not np.isfinite(arr).all():
        return float("nan")
    return _rhat_core(split_chains(arr))


def _rank_normalize(arr: np.ndarray) -> np.ndarray:
    """Rank-normalize values to approximate normal scores (Blom transform)."""
    flat = arr.reshape(-1)
    ranks = stats.rankdata(flat).reshape(arr.shape)
    n = flat.size
    # Blom offset gives approximately normal scores.
    z = stats.norm.ppf((ranks - 0.375) / (n + 0.25))
    return z


def rank_normalized_rhat(samples: np.ndarray) -> float:
    """Rank-normalized split-Rhat, robust to heavy tails and non-normality."""
    arr = _as_2d(samples)
    if not np.isfinite(arr).all():
        return float("nan")
    split = split_chains(arr)
    if not split.size:
        return float("nan")
    location = _rhat_core(_rank_normalize(split))
    normalized, _ = _dimensionless(split)
    spread = _rhat_core(_rank_normalize(np.abs(normalized - np.median(normalized))))
    # A defined infinite diagnostic is conclusive nonconvergence even when
    # its other component is undefined (e.g. symmetric, separated constants).
    if np.isinf(location) or np.isinf(spread):
        return float("inf")
    return max(location, spread) if np.isfinite(location) and np.isfinite(spread) else float("nan")


def autocorrelation(x: np.ndarray, max_lag: int | None = None) -> np.ndarray:
    """Autocorrelation function of a 1D series via FFT."""
    x = np.asarray(x, dtype=float)
    if x.ndim != 1 or not x.size or not np.isfinite(x).all():
        raise ValueError("autocorrelation requires a nonempty finite 1D series")
    n = x.size
    if max_lag is None:
        max_lag = n - 1
    elif (isinstance(max_lag, (bool, np.bool_))
          or not isinstance(max_lag, (int, np.integer)) or max_lag < 0):
        raise ValueError("max_lag must be a nonnegative integer")
    max_lag = min(max_lag, n - 1)
    # Subtract the origin before scaling when representable, retaining
    # small variations around a large common offset. Fall back to
    # scaling first for opposite-sign extremes whose difference overflows.
    with np.errstate(over="ignore", invalid="ignore"):
        shifted = x - x[0]
    if not np.isfinite(shifted).all():
        scaled = x / np.max(np.abs(x))
        shifted = scaled - scaled[0]
    scale = np.max(np.abs(shifted))
    if scale == 0:
        return np.zeros(max_lag + 1)
    x = shifted / scale
    x = x - x.mean()
    # FFT-based autocovariance in dimensionless units. The normalized
    # autocorrelation is invariant to this nonzero scale.
    size = 1
    while size < 2 * n:
        size *= 2
    f = np.fft.rfft(x, size)
    acov = np.fft.irfft(f * np.conjugate(f), size)[:n].real
    acov /= n
    if acov[0] == 0:
        return np.zeros(min(max_lag + 1, n))
    acf = acov / acov[0]
    return acf[: max_lag + 1]


def effective_sample_size(samples: np.ndarray) -> float:
    """Effective sample size using the Geyer initial-monotone-sequence estimator.

    Combines autocorrelations across chains and truncates the sum where the
    paired autocorrelations turn negative, the standard way to get a stable ESS
    without summing noise from the autocorrelation tail.
    """
    arr = _as_2d(samples)
    m, n = arr.shape
    if m == 0 or n < 4 or not np.isfinite(arr).all():
        return 0.0
    arr, _ = _dimensionless(arr)
    variances = np.where(np.ptp(arr, axis=1) == 0.0, 0.0, arr.var(axis=1, ddof=1))
    within = float(variances.mean())
    if within <= 0:
        return 0.0
    between = arr.mean(axis=1).var(ddof=1) if m > 1 else 0.0
    pooled = within * (n - 1) / n + between
    covariances = np.mean([
        autocorrelation(chain) * variance * (n - 1) / n
        for chain, variance in zip(arr, variances)
    ], axis=0)
    rho = 1.0 - (within - covariances) / pooled
    rho[0] = 1.0

    total = 0.0
    previous = np.inf
    for even in range(0, n - 1, 2):
        pair = rho[even] + rho[even + 1]
        if pair <= 0:
            break
        previous = min(pair, previous)
        total += previous
    tau = max(2.0 * total - 1.0, 1.0)
    return float(m * n / tau)


def bulk_ess(samples: np.ndarray) -> float:
    """Bulk-ESS: ESS of rank-normalized draws (sensitive to the bulk)."""
    arr = _as_2d(samples)
    if not arr.size or not np.isfinite(arr).all():
        return 0.0
    return effective_sample_size(_rank_normalize(split_chains(arr)))


def tail_ess(samples: np.ndarray) -> float:
    """Tail-ESS: the smaller of the ESS of the 5% and 95% tail indicators."""
    arr = _as_2d(samples)
    if not arr.size or not np.isfinite(arr).all():
        return 0.0
    arr = split_chains(arr)
    if not arr.size:
        return 0.0
    flat = arr.reshape(-1)
    # Only the indicators are needed, not the interpolated threshold.
    # Between two adjacent order statistics, no observed draw lies strictly
    # between them. Use exact integer indices for the lower/upper tails.
    # This avoids overflow when interpolation subtracts opposite-sign extremes.
    lo_index = (flat.size - 1) * 5 // 100
    hi_index = ((flat.size - 1) * 95 + 99) // 100
    ordered = np.partition(flat, (lo_index, hi_index))
    low = (arr <= ordered[lo_index]).astype(float)
    high = (arr >= ordered[hi_index]).astype(float)
    return float(min(effective_sample_size(low), effective_sample_size(high)))


def mcse_mean(samples: np.ndarray) -> float:
    """Monte Carlo standard error of the mean: sd / sqrt(ESS)."""
    arr = _as_2d(samples)
    ess = effective_sample_size(arr)
    if ess <= 0:
        return float("nan")
    normalized, scale = _dimensionless(arr)
    return float((normalized.std(ddof=1) / np.sqrt(ess)) * scale)


def batch_mcse_profile(samples: np.ndarray, block_sizes) -> list[dict]:
    """Compare iid and nonoverlapping batch-mean MCSE on identical draws.

    Each chain is divided into complete blocks separately, dropping its own
    remainder. The block estimate assumes approximately independent block
    means; sensitivity to block length is diagnostic, not proof of convergence.
    """
    arr = _as_2d(samples)
    if arr.ndim != 2 or not arr.size or not np.isfinite(arr).all():
        raise ValueError("expected finite chains of scalar draws")
    chains, draws = arr.shape
    results = []
    for size in block_sizes:
        if isinstance(size, (bool, np.bool_)) or not isinstance(size, (int, np.integer)) or not 2 <= size <= draws:
            raise ValueError("block size must be an integer in [2, draws]")
        blocks = draws // size
        count = chains * blocks
        if count < 2:
            raise ValueError("at least two complete blocks are required")
        prefix = arr[:, :blocks * size]
        with np.errstate(over="ignore", invalid="ignore"):
            shifted = prefix - prefix[0, 0]
        if np.isfinite(shifted).all():
            scale = float(np.max(np.abs(shifted)))
            normalized = shifted / scale if scale else shifted
        else:
            scale = float(np.max(np.abs(prefix)))
            normalized = prefix / scale
        means = normalized.reshape(count, size).mean(axis=1)
        iid = float(normalized.std(ddof=1) / np.sqrt(prefix.size))
        batch = float(means.std(ddof=1) / np.sqrt(count))
        results.append({
            "block_size": int(size), "blocks": count,
            "draws_used": prefix.size, "discarded_draws": arr.size - prefix.size,
            "iid_mcse": iid * scale, "batch_mcse": batch * scale,
            "variance_inflation": (batch / iid) ** 2 if iid else None,
        })
    return results
