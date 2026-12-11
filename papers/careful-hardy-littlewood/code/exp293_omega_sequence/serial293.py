"""Exp 293: Good's overlapping serial test from the 2^KMAX block counts of omega293 (lines 'B<K> index count').
Usage: python3 serial293.py RAW_OUTPUT > serial293_out.txt"""
import sys, math
import numpy as np
from scipy.stats import chi2
K = None; cnt = None
for l in open(sys.argv[1]):
    if l.startswith('B'):
        t = l.split(); k = int(t[0][1:])
        if cnt is None: K = k; cnt = np.zeros(1 << K, dtype=np.float64)
        cnt[int(t[1])] = float(t[2])
n = cnt.sum()
psi = [0.0]
c = cnt.copy()
marg = {K: cnt}
for k in range(K - 1, 0, -1):                      # marginalise over the oldest bit (the high bit of the window)
    marg[k] = marg[k + 1].reshape(2, -1).sum(axis=0)
psi = {0: 0.0}
for k in range(1, K + 1):
    psi[k] = (2 ** k / n) * float(np.sum(marg[k] ** 2)) - n
print(f"# serial test on {n:.0f} overlapping windows (blocks of length {K}, lower k by marginalisation)")
ps = []
for k in range(1, K + 1):
    d = psi[k] - psi[k - 1]; dof = 2 ** (k - 1); p = chi2.sf(d, dof); ps.append(p)
    print(f"k={k:2d} nabla_psi2={d:14.2f} dof={dof:7d} (d-dof)/sqrt(2dof)={(d-dof)/math.sqrt(2*dof):+.2f} p={p:.4f}")
F = -2 * sum(math.log(max(p, 1e-300)) for p in ps); pF = chi2.sf(F, 2 * len(ps))
print(f"Fisher combination over k=1..{K}: X={F:.2f}; UNCALIBRATED chi^2 p={pF:.4f} (invalid: the k-statistics are correlated; see calibrate293.py); min p = {min(ps):.4g}")
