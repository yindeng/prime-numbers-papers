"""Exp 295, post hoc: is the mean of S_a/sqrt(N_a) over the 81 checkpoints in [1e9, 1e11] a drift or a coin-walk excursion?
Compares each mean with the coin-null distribution of the same grid mean (null295.py), and splits the dev range too.
Usage: python3 posthoc295.py > posthoc295_out.txt"""
import numpy as np, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from null295 import null_stats
rows = [l.split() for l in open('count295_1e11.txt') if l.startswith('X ')]
xs = np.array([float(r[1]) for r in rows])
S = np.array([[float(r[3 + 2 * (k - 1)]) for k in range(1, 21)] for r in rows]); N = np.array([[float(r[4 + 2 * (k - 1)]) for k in range(1, 21)] for r in rows])
for lo, hi in ((1e6, 1e9), (1e9, 1e11)):
    sel = (xs >= lo) & (xs <= hi * 1.0000001)
    print(f"# range [{lo:.0e}, {hi:.0e}], {sel.sum()} checkpoints: grid mean of S_a/sqrt(N_a), and its rank in the coin null")
    for k in range(10):
        z = S[sel, k] / np.sqrt(N[sel, k]); _, mn = null_stats(N[sel, k], nsim=4000, seed=7 + k)
        p = (np.sum(np.abs(mn) >= abs(z.mean())) + 1) / (len(mn) + 1)
        print(f"  a={k+1:2d}: mean {z.mean():+.2f}  null sd of the mean {mn.std():.2f}  two-sided p = {p:.3f}")
