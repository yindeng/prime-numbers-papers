"""Exp 270: grade the fresh run (c = 3/2, n in (1e9, 4e9]) against pred270.txt,
and redo the exploratory comparison on exp 269's counts.
Usage: PYTHONPATH=../../lib python3 analyze270.py -> analyze270_out.txt"""
import math
import numpy as np

NAMES = ["W0 plain", "W1 m", "W2a m+<=30", "W2b m+<=100", "W3 +p_q", "WL <=100 only"]


def zc(obs, pred):
    """Centred dispersion: residuals after removing the mean relative deficit."""
    r = obs / pred - 1
    rb = np.sum(r * pred) / np.sum(pred)
    res = (r - rb) * pred
    phi = float(np.sum(res ** 2 / pred) / (len(r) - 1))
    return (obs.sum() - pred.sum()) / math.sqrt(phi * pred.sum()), phi


def report(title, obs, W):
    print(title)
    for i, nm in enumerate(NAMES):
        z, phi = zc(obs, W[:, i])
        print(f"  {nm:14s} N/model-1 = {obs.sum()/W[:, i].sum()-1:+.4%}  z = {z:+6.2f} (phi {phi:.2f})")


if __name__ == "__main__":
    from primelab import provenance_line
    print(provenance_line())
    F = np.loadtxt("run270_3_2_fresh.txt")
    print(f"fresh: blocks {len(F)}, N = {int(F[:,1].sum()):,}")
    report("GRADED fresh range c = 3/2, n in (1e9, 4e9]:", F[:, 1], F[:, 2:8])
    D = np.loadtxt("design270_3_2_seen.txt")
    O = np.loadtxt("../exp269_ps_sequences/run269_3_2.txt")[:100]   # block 100 holds only n = 1e9
    report("exploratory (seen): exp 269 counts, c = 3/2, n <= 1e9:", O[:, 1], D[:, 2:8])
