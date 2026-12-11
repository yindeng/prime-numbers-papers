"""Exp 295: grade pred295.txt from count295_1e11.txt and sqclass295_1e11.txt.  Usage: python3 grade295.py > grade295_out.txt"""
import math, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from null295 import null_stats
rows = [l.split() for l in open('count295_1e11.txt') if l.startswith('X ')]
xs = np.array([float(r[1]) for r in rows]); L = np.array([float(r[2]) for r in rows])
S = np.array([[float(r[3 + 2 * (k - 1)]) for k in range(1, 21)] for r in rows]); N = np.array([[float(r[4 + 2 * (k - 1)]) for k in range(1, 21)] for r in rows])
Tm = {}
for l in open('sqclass295_1e11.txt'):
    if l.startswith('T '): t = l.split(); Tm[int(t[1])] = (int(t[2]), int(t[3]))
resid = L - S.sum(1); Nrest = xs - 1 - N.sum(1)   # n with Omega(n) > 20 are not split out
assert np.all(np.abs(resid) <= Nrest), "sum rule failed"
sel = (xs >= 1e9) & (xs <= 1.0000001e11); r = np.sqrt(xs[sel]); P = lambda ok: 'PASS' if ok else 'FAIL'
print(f"# {sel.sum()} checkpoints in [1e9, 1e11]; sum rule: L - sum_(a<=20) S_a is at most #(Omega > 20) at every checkpoint (max {int(Nrest.max())} such n by 1e11)")
v = L[sel] / r
print(f"P1 mean L/sqrt x = {v.mean():+.3f} in [-0.95, -0.45] (theory -0.685) -> {P(-0.95 <= v.mean() <= -0.45)}")
sd0, _ = null_stats(xs[sel]); p5 = np.percentile(sd0, 5)
print(f"P2 sd of L/sqrt x = {v.std(ddof=1):.3f}; coin-null 5/50/95% = {p5:.3f} {np.median(sd0):.3f} {np.percentile(sd0,95):.3f} -> {P(v.std(ddof=1) < p5)}")
d = (S[sel] / r[:, None]).mean(0)
print("d_a = mean S_a/sqrt x: " + "  ".join(f"a={k+1}:{d[k]:+.3f}" for k in range(12)))
print(f"P3 d1+d2 = {d[0]+d[1]:+.3f} (<= -0.4); d6..d9 = {d[5:9].sum():+.3f} (>= 0) -> {P(d[0]+d[1] <= -0.4 and d[5:9].sum() >= 0)}")
z1 = S[sel, 0] / np.sqrt(N[sel, 0]); neg = np.mean(S[sel, 0] < 0)
print(f"P4 primes: S_1 < 0 at {100*neg:.0f}% of checkpoints (>= 80%); mean S_1/sqrt(N_1) = {z1.mean():+.2f} (<= -0.8) -> {P(neg >= 0.8 and z1.mean() <= -0.8)}")
T = np.array([Tm[int(x)][0] for x in xs[sel]]); ratio = T / S[sel, 0]
print(f"P5 median T/S_1 = {np.median(ratio):.3f} in [0.15, 0.85]; T/sqrt x at 1e9 {T[0]/r[0]:+.4f}, at 1e11 {T[-1]/r[-1]:+.4f} -> {P(0.15 <= np.median(ratio) <= 0.85)}")
inside = 0
for k in range(9):
    z = S[sel, k] / np.sqrt(N[sel, k]); sdn, _ = null_stats(N[sel, k]); lo, hi = np.percentile(sdn, [5, 95]); ok = lo <= z.std(ddof=1) <= hi; inside += ok
    print(f"   a={k+1}: sd {z.std(ddof=1):.3f}, null band [{lo:.3f}, {hi:.3f}] {'in' if ok else 'OUT'}; mean S_a/sqrt(N_a) {z.mean():+.2f}; corr with L/sqrt x {np.corrcoef(S[sel,k]/r, v)[0,1]:+.2f}")
print(f"P6 {inside}/9 parts inside the coin band (>= 6) -> {P(inside >= 6)}")
