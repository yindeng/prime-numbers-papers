"""Exp 293, after review: calibrate the serial-test combination against random-bit simulations (calib293.c).
Fisher's chi^2 law assumes independent p-values; the nabla psi^2_k reuse the same windows, so they are correlated.
Usage: python3 calibrate293.py calib293_sims.txt serial293_out.txt > calibrate293_out.txt"""
import sys, re, math
import numpy as np
from scipy.stats import chi2
sims = np.array([[float(x) for x in l.split()[2:]] for l in open(sys.argv[1]) if l.startswith('SIM')])
K = sims.shape[1]; dof = np.array([2 ** (k - 1) for k in range(1, K + 1)])
obs = np.array([float(re.search(r"nabla_psi2=\s*(\S+)", l)[1]) for l in open(sys.argv[2]) if l.startswith('k=')])
def stats(d):
    p = chi2.sf(d, dof); return -2 * np.sum(np.log(np.maximum(p, 1e-300)), axis=-1), p.min(axis=-1), ((d - dof) / np.sqrt(2 * dof))
Xs, mins, zs = stats(sims); Xo, mino, zo = stats(obs)
n = len(sims)
print(f"# {n} random-bit sequences of length 999 999 999, K = {K}")
print(f"null Fisher X: mean {Xs.mean():.2f} sd {Xs.std():.2f} (independent-p theory: mean {2*K}, sd {math.sqrt(4*K):.2f})")
print(f"null correlation of z_k with z_(k+1), averaged over k: {np.mean([np.corrcoef(zs[:, k], zs[:, k+1])[0, 1] for k in range(K-1)]):+.3f}")
print(f"null sd of mean z over k >= 10: {zs[:, 9:].mean(axis=1).std():.3f} (independent: {1/math.sqrt(K-9):.3f})")
print(f"null rejection rate of the uncalibrated Fisher test at nominal 1%: {np.mean(chi2.sf(Xs, 2*K) < 0.01):.3f}")
pX = (1 + np.sum(Xs >= Xo)) / (n + 1); pXlow = (1 + np.sum(Xs <= Xo)) / (n + 1); pmin = (1 + np.sum(mins <= mino)) / (n + 1)
print(f"lambda: Fisher X = {Xo:.2f}; calibrated p(X >= obs) = {pX:.4f}, p(X <= obs) = {pXlow:.4f}; min per-k p = {mino:.4f}, calibrated p(min <= obs) = {pmin:.4f}")
print(f"lambda: mean z over k >= 10 = {zo[9:].mean():+.3f}; null fraction at or below: {(1 + np.sum(zs[:, 9:].mean(axis=1) <= zo[9:].mean())) / (n + 1):.4f}")
