"""Exp 295: coin-walk null for the spread of S/sqrt(N) over a log grid of checkpoints.
For a statistic observed at checkpoints with step counts N_1 < N_2 < ..., simulate independent +-1 walks (Gaussian
increments with variance = new steps) and return the null distribution of sd_k(W_k/sqrt(N_k)) and mean over the grid.
Usage (module): null_sd(Ns, nsim, rng) -> array of sds."""
import numpy as np
def null_stats(Ns, nsim=4000, seed=1):
    rng = np.random.default_rng(seed); Ns = np.asarray(Ns, float)
    inc = np.diff(np.concatenate([[0.0], Ns]))
    W = np.cumsum(rng.standard_normal((nsim, len(Ns))) * np.sqrt(inc), axis=1) / np.sqrt(Ns)
    return W.std(axis=1, ddof=1), W.mean(axis=1)
