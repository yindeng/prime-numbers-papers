"""Exp 271: grade the fresh run n in (4e9, 1e10] against pred271.txt.
Usage: PYTHONPATH=../../lib python3 analyze271.py -> analyze271_out.txt"""
import math
import numpy as np

KAPPA = -1.8710
NAMES = ["W0 plain", "W1 m", "W2a m+<=30", "W2b m+<=100", "W3 +p_q", "WL <=100 only"]


def zc(obs, pred):
    r = obs / pred - 1
    rb = np.sum(r * pred) / np.sum(pred)
    res = (r - rb) * pred
    phi = float(np.sum(res ** 2 / pred) / (len(r) - 1))
    return (obs.sum() - pred.sum()) / math.sqrt(phi * pred.sum()), phi


if __name__ == "__main__":
    from primelab import provenance_line
    print(provenance_line())
    F = np.loadtxt("run271_fresh.txt")
    obs, W = F[:, 1], F[:, 2:8]
    print(f"fresh (4e9, 1e10]: blocks {len(F)}, primes N = {int(obs.sum()):,}, W0 = {W[:,0].sum():,.1f}")
    for i, nm in enumerate(NAMES):
        z, phi = zc(obs, W[:, i])
        print(f"  {nm:14s} N/model-1 = {obs.sum()/W[:, i].sum()-1:+.4%}  z = {z:+6.2f} (phi {phi:.2f})")
    m = np.arange(math.isqrt(4 * 10 ** 9), math.isqrt(10 ** 10) + 1, dtype=float)
    C = KAPPA * np.sum(np.sqrt(m) / np.log(m ** 3))
    w0 = W[:, 0].sum()
    print(f"kappa-law deficit (kappa = {KAPPA}): {C/w0:+.4%}; primes {obs.sum()/w0-1:+.4%}; "
          f"ratio observed/law = {(obs.sum()/w0-1)/(C/w0):.4f}; W2b/law = {(W[:,3].sum()/w0-1)/(C/w0):.4f}")
