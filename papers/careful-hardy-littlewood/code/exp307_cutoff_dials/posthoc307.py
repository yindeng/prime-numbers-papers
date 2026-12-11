"""Exp 307 post hoc: the forward dial for 1 < u <= 2 from the full expansion of the exact identity
sum_{n<=X} fwd = L(X) + 2 sum_{m<=K} lambda(m)(pi(X/m) - pi(y)), K = X/y, pi(t) ~ t/log t (1 + 1/log t + 2/log^2 t):
mean * log^2 X ~ B(K) log X + D(K) + E(K)/log X, with lambda(m) for m <= K (small-scale input; post hoc, not registered).
Usage: python3 posthoc307.py > posthoc307_out.txt"""
import math, re
import numpy as np
def lam_upto(N):
    spf = np.arange(N + 1); 
    for p in range(2, int(N ** 0.5) + 1):
        if spf[p] == p:
            s = spf[p * p::p]; m = s == np.arange(p * p, N + 1, p); s[m] = p; spf[p * p::p] = s
    Om = np.zeros(N + 1, dtype=np.int64)
    for n in range(2, N + 1): Om[n] = Om[n // spf[n]] + 1
    return np.where(Om % 2 == 0, 1, -1)
D = {}
for X in (10 ** 9, 10 ** 10, 10 ** 11):
    for l in open(f'cut307_{X}.txt'):
        if l.startswith('T '):
            _, lab, y, f, r = l.split(); D[(X, lab)] = (int(y), int(f) / X)
Kmax = max(X // D[(X, f'u={u}')][0] for X in (10 ** 9, 10 ** 10, 10 ** 11) for u in (1.25, 1.5, 1.75))
lam = lam_upto(Kmax + 1)
print(f"# lambda(m) for m <= {Kmax}")
for X in (10 ** 9, 10 ** 10, 10 ** 11):
    L = math.log(X)
    for u in (1.25, 1.5, 1.75):
        y, f = D[(X, f'u={u}')]; K = X / y; m = np.arange(1, int(K) + 1); lm = np.log(m); lk = math.log(K); w = lam[1:int(K) + 1]
        B = 2 * np.sum(w * (1 / m - 1 / K)); Dk = 2 * np.sum(w * ((lm + 1) / m - (lk + 1) / K)); E = 2 * np.sum(w * ((lm ** 2 + 2 * lm + 2) / m - (lk ** 2 + 2 * lk + 2) / K))
        pred = B * L + Dk + E / L; F = f * L * L
        print(f"  X={X:.0e} u={u}: K={K:.0f}  measured F={F:+.3f}  full prediction {pred:+.3f} (B log X = {B * L:+.3f}, D = {Dk:+.3f}, E/log X = {E / L:+.3f})  diff {F - pred:+.3f}")
