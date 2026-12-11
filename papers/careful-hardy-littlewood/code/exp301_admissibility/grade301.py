"""Exp 301: grade pred301.txt from hunt301_1e9.txt.  Usage: python3 grade301.py > grade301_out.txt"""
import math, re
import numpy as np
P = lambda ok: 'PASS' if ok else 'FAIL'
N = 10 ** 9; n = N - 1
F = {}; R = {}
for l in open('hunt301_1e9.txt'):
    m = re.match(r'F (\d) "([^"]*)" (.*)', l)
    if m:
        v = [int(x) for x in m[3].split()]; F[int(m[1])] = (m[2], v)
    elif l.startswith('R '):
        t = l.split(); f, q = int(t[1]), int(t[2]); vals = list(map(int, t[3:])); R.setdefault(f, {})[q] = [(vals[2*i], vals[2*i+1]) for i in range(q)]
def parts(v):
    S, X, D = v[0], v[1], v[2]; Sa = [v[3 + 3*(a-1)] for a in range(1, 9)]; Na = [v[4 + 3*(a-1)] for a in range(1, 9)]; Da = [v[5 + 3*(a-1)] for a in range(1, 9)]
    return S, X, D, Sa, Na, Da
print("  f                 z      z_cross  D_cross/sqrtN  corrected z_cross   z_a (raw)  |  z_a corrected")
vals = []
for f in range(5):
    name, v = F[f]; S, X, D, Sa, Na, Da = parts(v)
    za = [Sa[a] / math.sqrt(Na[a]) for a in range(6)]; zc = [(Sa[a] - Da[a]) / math.sqrt(Na[a]) for a in range(6)]
    print(f"  {name:16s} {S/math.sqrt(n):+6.2f} {X/math.sqrt(n):+8.2f}   {D/math.sqrt(n):+8.2f}       {(X-D)/math.sqrt(n):+8.2f}       " + " ".join(f"{z:+.2f}" for z in za) + "  |  " + " ".join(f"{z:+.2f}" for z in zc))
    vals.append((S / math.sqrt(n), X / math.sqrt(n), D / math.sqrt(n), (X - D) / math.sqrt(n), za, zc, abs(X) / N))
ctrl = np.array([z for f in range(3) for z in [vals[f][0], vals[f][1]] + vals[f][4]])
rz = []
for f in range(3):
    for q in range(2, 13):
        for s, c in R[f][q]: rz.append(s / math.sqrt(c))
rz = np.array(rz)
ok1 = np.abs(ctrl).max() <= 4 and 0.6 <= np.sqrt(np.mean(ctrl**2)) <= 1.4 and np.abs(rz).max() <= 4.5
print(f"P1 controls: max|z| {np.abs(ctrl).max():.2f}, rms {np.sqrt(np.mean(ctrl**2)):.3f}; residue classes max|z| {np.abs(rz).max():.2f} over {len(rz)} -> {P(ok1)}")
r = vals[3]; ok2 = r[1] >= 3 and abs(r[3]) <= 3 and max(map(abs, r[5])) <= 3.5
print(f"P2 rev(n): raw z_cross {r[1]:+.2f} (>= 3); corrected {r[3]:+.2f} (|.| <= 3); corrected z_a max {max(map(abs, r[5])):.2f} (<= 3.5) -> {P(ok2)}")
r = vals[4]; ok3 = r[1] <= -3 and abs(r[3]) <= 3 and max(map(abs, r[5])) <= 3.5
print(f"P3 n+rev(n): raw z_cross {r[1]:+.2f} (<= -3); corrected {r[3]:+.2f} (|.| <= 3); corrected z_a max {max(map(abs, r[5])):.2f} (<= 3.5) -> {P(ok3)}")
print(f"P4 max |S_cross|/N over f = {max(v[6] for v in vals):.2e} (<= 1e-3) -> {P(max(v[6] for v in vals) <= 1e-3)}")
for f in (3, 4):
    rr = np.array([s / math.sqrt(c) for q in range(2, 13) for s, c in R[f][q]])
    print(f"   (residue-class check for {F[f][0]}: max|z| {np.abs(rr).max():.2f} over {len(rr)} classes)")
