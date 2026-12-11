"""Exp 305 post hoc (after grading).  (1) B2: the eps -> 0 limit of the memory is the parity correlation
lambda(n)lambda(n+h); its significance with a t(9) reference (sigma from 10 sub-windows), and replication on the adjacent
fresh window W3b = [1e12+1e9, 1e12+2e9).  (2) A2: does adding Selberg-Delange terms (K = 5, 6) remove the large-eps residual?
Usage: python3 posthoc305.py > posthoc305_out.txt"""
import os, sys, math, cmath, collections
import numpy as np
from scipy import stats
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../lib'))
from primelab import provenance_line
from primelab.sdelange import lambdas
import mpmath as mp
print(provenance_line())
def joint(path):
    M = collections.defaultdict(dict); H = collections.defaultdict(dict)
    for l in open(path):
        t = l.split()
        if not t: continue
        if t[0] == 'M': M[int(t[1])][int(t[2])] = int(t[3])
        elif t[0] == 'H': H[(int(t[1]), int(t[2]))][(int(t[3]), int(t[4]))] = int(t[5])
    return M, H
print("(1) parity correlation C_h = E[lambda(n)lambda(n+h)] - E[lambda]^2 per window (eps = 0 limit of the memory)")
for name, path in [('W3', 'joint305_1000000000000.txt'), ('W3b (fresh, adjacent)', 'posthoc305_joint_W3b.txt'), ('W4', 'joint305_100000000000000.txt')]:
    M, H = joint(path); row = []
    for h in (1, 2, 3, 6):
        v = []
        for s in range(10):
            n = sum(M[s].values()); m = sum(c * (-1) ** a for a, c in M[s].items()) / n
            v.append(sum(c * (-1) ** (a + b) for (a, b), c in H[(h, s)].items()) / n - m * m)
        mu, sg = np.mean(v), np.std(v, ddof=1) / math.sqrt(10); t = mu / sg; p = 2 * stats.t.sf(abs(t), 9)
        row.append(f"h={h}: {mu:+.2e} t={t:+.2f} p(t9)={p:.3f}")
    print(f"  {name}: " + ' | '.join(row))
print("(2) |S - SD_K| / |SD_K| at large eps for K = 4 (registered), 5, 6 Selberg-Delange terms")
N = collections.defaultdict(dict)
for l in open('hist305_out.txt'):
    if l.startswith('N '): _, x, k, c = l.split(); N[int(x)][int(k)] = int(c)
for e in (0.3, 1.0):
    z = -cmath.exp(1j * e); lam6 = lambdas(z, K=6)
    for x in (10 ** 10, 10 ** 11):
        S = sum(c * z ** k for k, c in N[x].items()); L = mp.log(x); zz = mp.mpmathify(z); row = []
        for K in (4, 5, 6):
            sd = complex(x * mp.fsum(l * L ** (zz - 1 - k) for k, l in enumerate(lam6[:K])))
            row.append(f"K={K}: {abs(S - sd) / abs(sd):.2e} ({abs(S - sd) / math.sqrt(x):.2f} sqrt x)")
        print(f"  eps={e} x={x:.0e}: " + ' | '.join(row))
