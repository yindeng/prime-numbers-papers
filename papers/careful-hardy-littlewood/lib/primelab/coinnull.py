"""Coin-walk null for running sums observed at checkpoints.
Moved unchanged from exp295 `null295.py` (function `null_stats`).
For checkpoints with step counts N_1 < N_2 < ..., simulates independent +-1 walks (Gaussian increments with variance =
new steps) and returns, per simulation, the sd and the mean over the checkpoints of W_k/sqrt(N_k)."""
import numpy as np


def null_stats(Ns, nsim=4000, seed=1):
    rng = np.random.default_rng(seed); Ns = np.asarray(Ns, float)
    inc = np.diff(np.concatenate([[0.0], Ns]))
    W = np.cumsum(rng.standard_normal((nsim, len(Ns))) * np.sqrt(inc), axis=1) / np.sqrt(Ns)
    return W.std(axis=1, ddof=1), W.mean(axis=1)
