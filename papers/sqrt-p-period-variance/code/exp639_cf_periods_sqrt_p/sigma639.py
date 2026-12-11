"""Exp 639: variance constant of the Lévy CLT.  sum_{i<n} -log x_i (x_{i+1} = {1/x_i}, x_0 uniform; Gauss-map
Birkhoff sums, double precision with shadowing) has mean lambda n + O(1) and variance sigma^2 n + O(1).
Estimates sigma^2 from the slope of Var(S_n) between n = N/2 and N (removes the O(1) term).  Usage: sigma639.py seed"""
import sys, numpy as np, math
rng = np.random.default_rng(int(sys.argv[1]) if len(sys.argv) > 1 else 639)
M, N = 200000, 2000; lam = math.pi ** 2 / (12 * math.log(2))
x = rng.random(M); x = np.where(x == 0, 0.5, x)
S = np.zeros(M); half = None
for i in range(N):
    S += -np.log(x); y = 1.0 / x; x = y - np.floor(y); x = np.where(x < 1e-300, rng.random(M), x)
    if i + 1 == N // 2: half = S.copy()
vN, vh = S.var(), half.var(); mN = S.mean() / N
sig2 = (vN - vh) / (N - N // 2)
# bootstrap-ish error: split into 20 groups
g = np.array_split(np.arange(M), 20); est = [(S[k].var() - half[k].var()) / (N - N // 2) for k in g]
print(f"M {M} samples, N {N}: mean S_N/N {mN:.5f} (lambda {lam:.5f}); Var(S_N)/N {vN / N:.4f}; sigma^2 (slope) {sig2:.4f} +- {np.std(est) / math.sqrt(len(g)):.4f}")
