"""primelab.bsdprod: Birch–Swinnerton-Dyer partial Euler products at s = 1 (exp 776).

`model(g, t, sig)` returns (F1, F2) on the grid t for zero ordinates g, Gaussian-smoothed with width sig in t:
  F1 = 2 sum sin(g t)/g,  F2 = F1 - (2/t) sum cos(g t)/g^2   (each zero damped by exp(-g^2 sig^2/2)).
`smooth(y, sig, h)` is the matching discrete Gaussian convolution of samples y on a grid of step h; it returns the
smoothed array and the half-width k (in grid steps) of the kernel, whose edges are unreliable.
Moved unchanged from exp776 `ana776.py` (model, smooth) by exp777.  New in exp777: `load776`, `scaled_error`, which
repeat ana776.py's loading and its D computation (D = t (log P - r log t - log C), C = sqrt 2 e^{r gamma} r!/L^(r)(1)).
"""
import math
import numpy as np


def model(g, t, sig=0.0):
    w = np.exp(-0.5 * (g * sig) ** 2)
    s1 = 2 * (np.sin(np.outer(t, g)) * (w / g)).sum(1)
    s2 = 2 * (np.cos(np.outer(t, g)) * (w / g ** 2)).sum(1)
    return s1, s1 - s2 / t


def smooth(y, sig, h=0.005):
    k = int(round(4 * sig / h)); u = np.arange(-k, k + 1) * h; w = np.exp(-0.5 * (u / sig) ** 2); w /= w.sum()
    return np.convolve(y, w, mode="same"), k


def load776(raw, lvals, zeros):
    """Read exp 776-format files: RAW ('E N rank r' / 'C x L npr' lines), lvals (N rank Lr p:fac ...), zeros (N g...).
    Returns dicts data[N] = (x, L), lv[N] = (r, Lr as string, [(p, fac)]), zs[N] = array of ordinates."""
    lv, zs, data, cur = {}, {}, {}, None
    for l in open(lvals):
        if l.startswith("#"): continue
        f = l.split(); lv[int(f[0])] = (int(f[1]), f[2], [(int(a.split(":")[0]), float(a.split(":")[1])) for a in f[3:]])
    for l in open(zeros):
        f = l.split(); zs[int(f[0])] = np.array([float(x) for x in f[1:]])
    for l in open(raw):
        if l.startswith("E "): cur = int(l.split()[1]); data[cur] = []
        elif l.startswith("C "): f = l.split(); data[cur].append((float(f[1]), float(f[2])))
    return {N: (np.array([a for a, b in v]), np.array([b for a, b in v])) for N, v in data.items()}, lv, zs


def scaled_error(x, L, r, Lr, loc):
    """t = log x and D(t) = t (log P - r log t - log C) from the good-prime sum L and local factors loc = [(p, fac)]."""
    from mpmath import mpf, log as mlog, euler, factorial
    logC = float(mlog(mpf(2)) / 2 + r * euler + mlog(factorial(r)) - mlog(mpf(Lr)))
    S = L.copy()
    for p, fac in loc: S = S + np.where(x >= p, math.log(fac), 0.0)
    t = np.log(x)
    return t, t * (S - r * np.log(t) - logC)
