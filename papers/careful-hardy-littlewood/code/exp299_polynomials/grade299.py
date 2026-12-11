"""Exp 299: grade pred299.txt from poly299_1e7.txt.  Usage: python3 grade299.py > grade299_out.txt"""
import math, re
import numpy as np
P = lambda ok: 'PASS' if ok else 'FAIL'
rows = []
for l in open('poly299_1e7.txt'):
    m = re.match(r'F (\d+) "([^"]*)" (\d+) (.*)', l)
    if m: rows.append((int(m[1]), m[2], int(m[3]), [int(v) for v in m[4].split()]))
full = {}
for f, name, Nf, v in rows:
    if f not in full or Nf > full[f][1]: full[f] = (name, Nf, v)
adm = range(10)
print("  f                 z        z_cross   z_a (a = 1..6)")
Z, ZA = [], []
for f in range(13):
    name, Nf, v = full[f]; n = Nf - 1; S, X = v[0], v[1]
    za = [v[2 + 2 * (a - 1)] / math.sqrt(v[3 + 2 * (a - 1)]) for a in range(1, 7)]
    print(f"  {name:16s} {S/math.sqrt(n):+8.2f} {X/math.sqrt(n):+9.2f}   " + " ".join(f"{z:+.2f}" for z in za))
    if f in adm: Z += [S / math.sqrt(n), X / math.sqrt(n)]; ZA += za
Z, ZA = np.array(Z), np.array(ZA)
print(f"P1 admissible: max|z| {np.abs(Z).max():.2f} (<= 4); rms {np.sqrt(np.mean(Z**2)):.3f} in [0.6,1.4] -> {P(np.abs(Z).max() <= 4 and 0.6 <= np.sqrt(np.mean(Z**2)) <= 1.4)}")
print(f"P2 conditioned: max|z_a| {np.abs(ZA).max():.2f} (<= 4.5); rms {np.sqrt(np.mean(ZA**2)):.3f} in [0.7,1.3] -> {P(np.abs(ZA).max() <= 4.5 and 0.7 <= np.sqrt(np.mean(ZA**2)) <= 1.3)}")
ok3 = True
for f in (10, 11):
    name, Nf, v = full[f]; n = Nf - 1
    ok3 &= all(v[2 + 2 * (a - 1)] == (-1) ** a * v[3 + 2 * (a - 1)] for a in range(1, 9)) and v[1] == n
name, Nf, v = full[12]; ok3 &= v[0] == -(Nf - 1)
print(f"P3 controls exact -> {P(ok3)}")
name, Nf, v = full[5]; n = Nf - 1; e = [v[0] / math.sqrt(n), v[1] / math.sqrt(n)] + [v[2 + 2 * (a - 1)] / math.sqrt(v[3 + 2 * (a - 1)]) for a in range(1, 7)]
print(f"P4 Euler n^2-n+41: max|z| {max(map(abs, e)):.2f} (<= 3) -> {P(max(map(abs, e)) <= 3)}")
