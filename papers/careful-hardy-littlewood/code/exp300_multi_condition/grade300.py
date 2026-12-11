"""Exp 300: grade pred300.txt from multi300_1e9.txt.  Usage: python3 grade300.py > grade300_out.txt"""
import math
import numpy as np
P = lambda ok: 'PASS' if ok else 'FAIL'
A, B, C = [], [], []
for l in open('multi300_1e9.txt'):
    t = l.split()
    if t[0] == 'A': A.append((int(t[1]), int(t[2]), int(t[3]), int(t[4]), int(t[5])))
    if t[0] == 'B': B.append((int(t[1]), int(t[2]), int(t[3]), int(t[4])))
    if t[0] == 'C': C.append((int(t[1]), int(t[2]), int(t[3]), int(t[4]), int(t[5])))
def grade(name, cells, ni, si):
    g = [c for c in cells if c[ni] >= 1e5]; z = np.array([c[si] / math.sqrt(c[ni]) for c in g])
    ok = np.abs(z).max() <= 4.5 and 0.8 <= np.sqrt(np.mean(z ** 2)) <= 1.2
    print(f"{name}: {len(g)} graded cells; max|z| {np.abs(z).max():.2f}; rms {np.sqrt(np.mean(z**2)):.3f}; mean {z.mean():+.3f} -> {P(ok)}")
    return g, z
gA, zA = grade("P1 lambda(n+2) | (Omega(n), Omega(n+1))", A, 2, 3)
print("   z by cell (rows a = Omega(n), cols b = Omega(n+1)):")
for a in range(1, 9): print("   " + " ".join(f"{(c[3]/math.sqrt(c[2])):+5.2f}" if c[2] >= 1e5 else "   . " for c in A if c[0] == a))
grade("P2 lambda(n+1) | (Omega(n), Omega(n+2))", B, 2, 3)
grade("P3 lambda(n+3) | (Omega(n), Omega(n+1), Omega(n+2))", C, 3, 4)
mo = [c[4] / c[2] for c in gA]
print(f"P4 control: mean Omega(n+2) across graded A cells from {min(mo):.3f} to {max(mo):.3f} (spread {max(mo)-min(mo):.3f} > 1.0) -> {P(max(mo)-min(mo) > 1.0)}")
