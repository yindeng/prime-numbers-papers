"""Exp 297: grade pred297.txt.  Reads classes297_omega.txt, classes297_lag_h*.txt (this experiment) and the committed
outputs of exp 295 (count295_1e11.txt) and exp 296 (lag296_1e11.txt).  Usage: python3 grade297.py > grade297_out.txt"""
import math, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '../../lib'))
from primelab import provenance_line
from primelab.coinnull import null_stats
P = lambda ok: 'PASS' if ok else 'FAIL'
NW, AM = 8, 21
WN = ['sharp s<=100', 'Y=1e3 r=1', 'Y=1e3 r=2', 'Y=1e4 r=1', 'Y=1e4 r=2', 'Y=1e5 r=1', 'Y=1e5 r=2 (primary)', 'all s<=1e5 unweighted']
PRIM = 6
print(provenance_line())
# ---------- measured, exp 295
rows = [l.split() for l in open(os.path.join(HERE, '../exp295_parity_split/count295_1e11.txt')) if l.startswith('X ')]
xs5 = np.array([float(r[1]) for r in rows]); L5 = np.array([float(r[2]) for r in rows])
S5 = np.array([[float(r[3 + 2 * (k - 1)]) for k in range(1, 21)] for r in rows]); N5 = np.array([[float(r[4 + 2 * (k - 1)]) for k in range(1, 21)] for r in rows])
g5 = (xs5 >= 1e9) & (xs5 <= 1.0000001e11); r5 = np.sqrt(xs5[g5])
d = (S5[g5] / r5[:, None]).mean(0); Lmean = (L5[g5] / r5).mean()
sig = []
for a in range(1, 11):
    _, mn = null_stats(N5[g5, a - 1], seed=100 + a); sig.append(mn.std() * np.mean(np.sqrt(N5[g5, a - 1] / xs5[g5])))
sig = np.array(sig)
# ---------- predicted, Omega split
C = np.array([[float(v) for v in l.split()[2:]] for l in open('classes297_omega.txt') if l.startswith('X ')]).reshape(-1, NW, AM)
xc = np.array([float(l.split()[1]) for l in open('classes297_omega.txt') if l.startswith('X ')])
assert np.allclose(xc, xs5[g5])
pred = (C / np.sqrt(xc)[:, None, None]).mean(0)      # (NW, AM) grid means / sqrt x
print("P0 total drift (grid mean / sqrt x; Polya 1/zeta(1/2) = -0.685; measured exp 295 L: %+.3f):" % Lmean)
for t in range(NW): print(f"   {WN[t]:26s} {pred[t,0]:+.3f}")
ok0 = abs(pred[PRIM, 0] + 0.685) <= 0.08 and abs(pred[PRIM, 0] + 0.685) < abs(pred[2, 0] + 0.685)
print(f"P0 primary {pred[PRIM,0]:+.3f}: |err| {abs(pred[PRIM,0]+0.685):.3f} (<= 0.08) and < Y=1e3 r=2 error {abs(pred[2,0]+0.685):.3f} -> {P(ok0)}")
rand = np.array([np.mean(N5[g5, a - 1] / xs5[g5]) * Lmean for a in range(1, 11)])
chi = lambda p: float(np.sum(((d[:10] - p) / sig) ** 2))
print("P1 drift shares d_a (exp 295, grid [1e9,1e11]); sigma_a; predictions:")
print("   a   measured  sigma   " + "  ".join(f"{WN[t][:12]:>12s}" for t in (0, 2, 4, PRIM, 7)) + "   random-split")
for a in range(1, 11): print(f"  {a:2d}   {d[a-1]:+.3f}   {sig[a-1]:.3f}   " + "  ".join(f"{pred[t,a]:+12.3f}" for t in (0, 2, 4, PRIM, 7)) + f"   {rand[a-1]:+.3f}")
chis = {t: chi(pred[t, 1:11]) for t in range(NW)}; chir = chi(rand)
print("   chi2 (10 a): " + ", ".join(f"{WN[t]}: {chis[t]:.1f}" for t in range(NW)) + f", random-split: {chir:.1f}")
ok1 = chis[PRIM] <= 20 and chis[PRIM] < chir
print(f"P1 primary chi2 {chis[PRIM]:.1f} (<= 20) and < random-split {chir:.1f} -> {P(ok1)}")
# ---------- lags
LAGS = [-12, -8, -6, -4, -3, -2, -1, 1, 2, 3, 4, 6, 8, 12]
rows = [l.split() for l in open(os.path.join(HERE, '../exp296_lag_split/lag296_1e11.txt')) if l.startswith('X ')]
xs6 = np.array([float(r[1]) for r in rows]); pi6 = np.array([float(r[2]) for r in rows]); B6 = np.array([[float(v) for v in r[3:]] for r in rows])
g6 = (xs6 >= 1e9) & (xs6 <= 1.0000001e11); sp = np.sqrt(pi6[g6])
b = (B6[g6] / sp[:, None]).mean(0)
_, mn = null_stats(pi6[g6], seed=7); sigh = mn.std()
ph = np.zeros((NW, 14))
for j, h in enumerate(LAGS):
    Cl = np.array([[float(v) for v in l.split()[2:]] for l in open(f'classes297_lag_h{h}.txt') if l.startswith('X ')])
    xl = np.array([float(l.split()[1]) for l in open(f'classes297_lag_h{h}.txt') if l.startswith('X ')]); assert np.allclose(xl, xs6[g6])
    ph[:, j] = (Cl / sp[:, None]).mean(0)
print(f"P2 lags (exp 296, units sqrt pi, sigma {sigh:.3f}):")
print("   h    measured  " + "  ".join(f"{WN[t][:12]:>12s}" for t in (0, 2, 4, PRIM, 7)))
for j, h in enumerate(LAGS): print(f"  {h:+3d}   {b[j]:+.3f}   " + "  ".join(f"{ph[t,j]:+12.3f}" for t in (0, 2, 4, PRIM, 7)))
chil = {t: float(np.sum(((b - ph[t]) / sigh) ** 2)) for t in range(NW)}; rr = np.corrcoef(b, ph[PRIM])[0, 1]
print("   chi2 (14 lags): " + ", ".join(f"{WN[t]}: {chil[t]:.1f}" for t in range(NW)) + f"; zero prediction: {float(np.sum((b/sigh)**2)):.1f}")
ok2 = chil[PRIM] <= 28 and rr >= 0.5
print(f"P2 primary chi2 {chil[PRIM]:.1f} (<= 28), corr {rr:+.3f} (>= 0.5) -> {P(ok2)}")
ok3 = chis[PRIM] < chis[0] and chil[PRIM] < chil[0]
print(f"P3 primary beats sharp s<=100: Omega {chis[PRIM]:.1f} vs {chis[0]:.1f}; lags {chil[PRIM]:.1f} vs {chil[0]:.1f} -> {P(ok3)}")
