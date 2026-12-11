"""Window variance of a sequence of window sums about a quadratic trend, with block errors.
Moved unchanged from exp130 `ana130.py` (`detrended_V`; exp125 `ana125.py` had the same statistic with a fixed 20 blocks)."""
import numpy as np


def detrended_V(sums, Y, D, nblock=20):
    """sums: window sums (length M, real or complex), Y: window length, D: mean |f|^2.
    Returns (V, block error, M) with V = sum |residual|^2 / (M - 3) / (Y D) about a quadratic trend in the window index."""
    M = len(sums); t = np.linspace(-1, 1, M)
    X = np.vstack([np.ones(M), t, t * t]).T
    res = sums - X @ np.linalg.lstsq(X, sums, rcond=None)[0]
    a2 = np.abs(res) ** 2
    V = a2.sum() / (M - 3) / (Y * D)
    nb = min(nblock, max(5, M // 30))
    vb = np.array([b.mean() for b in np.array_split(a2, nb)]) / (Y * D)
    return V, vb.std(ddof=1) / np.sqrt(nb), M
