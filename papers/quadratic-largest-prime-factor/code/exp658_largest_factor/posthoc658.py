"""Exp 658 post hoc: CDF of a = ln P+/ln n up to 1 vs the plain Dickman law rho(2/a) (smoothness of a random
number of size n^2). Usage: posthoc658.py FILE"""
import sys, math
import numpy as np
from scipy.integrate import quad
H = {}
for l in open(sys.argv[1]):
    t = l.split()
    if t and t[0] == 'H': H[int(t[1])] = int(t[2])
N = sum(H.values())
def rho(u):
    # Dickman rho by integrating u rho'(u) = -rho(u-1) on a grid
    h = 1e-4; n = int(u / h) + 2; r = np.ones(n + 1); k = int(1 / h)
    for i in range(k + 1, n + 1):
        r[i] = r[i-1] - h * 0.5 * (r[i-1-k] / ((i-1)*h) + r[i-k] / (i*h))  # trapezoid on u rho' = -rho(u-1)
    return r[int(round(u / h))]
for a in (0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0):
    o = sum(v for b, v in H.items() if b < int(round(a / 0.0005))) / N
    print(f"a = {a:.1f}: P(P+ <= n^a) observed {o:.6f}; rho(2/a) = {rho(2/a):.6f}; ratio {o/rho(2/a):.3f}")
