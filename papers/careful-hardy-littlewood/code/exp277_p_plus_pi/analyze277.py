"""Exp 277: grade pk277 output against pred277.txt.  Usage: python3 analyze277.py pk277_1e11.txt"""
import sys, math
import numpy as np
L = open(sys.argv[1]).read().split("\n")
B = np.array([[float(x) for x in l.split()[1:]] for l in L if l.startswith("B ")])
C = np.array([[float(x) for x in l.split()[1:]] for l in L if l.startswith("C ")])
print(L[0])
B = B[B[:, 2] > 0]
o, e = B[:, 1], B[:, 2]
# centred block dispersion (last block partial is fine: weighted by e)
r = o / e - 1; rb = np.sum(r * e) / e.sum(); phi = float(np.sum(((r - rb) * e) ** 2 / e) / (len(r) - 1))
z = (o.sum() - e.sum()) / math.sqrt(phi * e.sum())
print(f"P1 total: obs {int(o.sum()):,}  HL {e.sum():,.1f}  obs/HL-1 {o.sum()/e.sum()-1:+.5%}  z {z:+.2f}  (phi {phi:.2f}, Poisson se {1/math.sqrt(e.sum()):.5%})")
chi = 0; dof = 0; worst = 0
print("P2 by k mod 30 (even classes):")
for q, ob, hl, n in C:
    if hl <= 0: continue
    zq = (ob - hl) / math.sqrt(phi * hl); chi += zq * zq; dof += 1; worst = max(worst, abs(zq))
    print(f"   k={int(q):2d} mod 30: obs {int(ob):>12,} HL {hl:>14,.1f}  {ob/hl-1:+.4%}  z {zq:+.2f}")
print(f"   chi2 {chi:.1f} on {dof} classes (limit {2*dof}); max |z| {worst:.2f}")
# P4 trend
x = (B[:, 0] + 0.5); w = e
A = np.vstack([np.ones_like(x), x]).T
beta, *_ = np.linalg.lstsq(A * np.sqrt(w)[:, None], r * np.sqrt(w), rcond=None)
res = r - A @ beta; s2 = np.sum(w * res ** 2) / (len(r) - 2)
cov = s2 * np.linalg.inv((A * w[:, None]).T @ A)
print(f"P4 trend: slope per block {beta[1]:+.3e} +- {math.sqrt(cov[1,1]):.3e}  (z {beta[1]/math.sqrt(cov[1,1]):+.2f})")
# P3 independence tables
for l in (3, 5, 7):
    T = np.zeros((l, l))
    for line in L:
        if line.startswith(f"T{l} "):
            a, b, c = line.split()[1:]; T[int(a), int(b)] = float(c)
    rows = [a for a in range(l) if T[a].sum() > 1000]   # drop p = 0 mod l (only p = l)
    M = T[rows]; Ex = np.outer(M.sum(1), M.sum(0)) / M.sum()
    chi2 = float(((M - Ex) ** 2 / Ex).sum()); d = (M.shape[0] - 1) * (M.shape[1] - 1)
    from math import erf
    # Wilson-Hilferty normal approximation for the chi^2 tail
    zz = ((chi2 / d) ** (1 / 3) - (1 - 2 / (9 * d))) / math.sqrt(2 / (9 * d))
    p = 0.5 * (1 - erf(zz / math.sqrt(2)))
    print(f"P3 l={l}: chi2 {chi2:.1f} on {d} dof, p ~ {p:.3g}; max cell rel. dev {np.max(np.abs(M/Ex-1)):.2e}")
