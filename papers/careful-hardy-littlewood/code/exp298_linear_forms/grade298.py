"""Exp 298: grade pred298.txt from lin298_1e8.txt.  Usage: python3 grade298.py > grade298_out.txt"""
import math
import numpy as np
P = lambda ok: 'PASS' if ok else 'FAIL'
rows = [l.split() for l in open('lin298_1e8.txt') if l.startswith('D ')]
R = [r for r in rows if int(r[3]) == 10 ** 8]
d = np.array([float(r[1]) for r in R]); h = np.array([int(r[2]) for r in R]); N = 10 ** 8
z = np.array([float(r[4]) for r in R]) / math.sqrt(N - 1)
za = np.array([[float(r[5 + 2 * (a - 1)]) / math.sqrt(float(r[6 + 2 * (a - 1)])) for a in range(1, 7)] for r in R])
print("  d          h   z(lambda(n)lambda(dn+h))   z_a for a = 1..6 (given Omega(n) = a)")
for i in range(len(R)): print(f"  {int(d[i]):>10d} {h[i]:2d}   {z[i]:+.2f}      " + " ".join(f"{v:+.2f}" for v in za[i]))
print(f"P1 max|z| {np.abs(z).max():.2f} (<= 4); rms {np.sqrt(np.mean(z**2)):.3f} in [0.7,1.3] -> {P(np.abs(z).max() <= 4 and 0.7 <= np.sqrt(np.mean(z**2)) <= 1.3)}")
hi, lo = d >= 1000, d <= 30; ratio = np.sqrt(np.mean(z[hi] ** 2)) / np.sqrt(np.mean(z[lo] ** 2))
X = np.vstack([np.ones_like(d), np.log(d)]).T; y = z ** 2; beta, res, *_ = np.linalg.lstsq(X, y, rcond=None)
sig2 = np.sum((y - X @ beta) ** 2) / (len(y) - 2); se = math.sqrt(sig2 * np.linalg.inv(X.T @ X)[1, 1]); t = beta[1] / se
print(f"P2 rms ratio (d>=1000 : d<=30) {ratio:.3f} in [0.6,1.6]; slope of z^2 on log d {beta[1]:+.4f} (t = {t:+.2f}, |t| < 3) -> {P(0.6 <= ratio <= 1.6 and abs(t) < 3)}")
print(f"P3 conditioned: max|z_a| {np.abs(za).max():.2f} (<= 4.5); rms {np.sqrt(np.mean(za**2)):.3f} in [0.75,1.25] -> {P(np.abs(za).max() <= 4.5 and 0.75 <= np.sqrt(np.mean(za**2)) <= 1.25)}")
z1 = za[:, 0]
print(f"P4 primes lambda(dp+h): rms {np.sqrt(np.mean(z1**2)):.3f} in [0.7,1.3]; mean {z1.mean():+.3f} in [-0.45,0.45] -> {P(0.7 <= np.sqrt(np.mean(z1**2)) <= 1.3 and abs(z1.mean()) <= 0.45)}")
print(f"(mean of z over the 50 forms {z.mean():+.3f}; mean z_a by a: " + " ".join(f"{za[:,a].mean():+.2f}" for a in range(6)) + ")")
