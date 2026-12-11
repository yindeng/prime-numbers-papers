"""Exp 739: grade pred739.txt from rank739_14a.txt and rank739_26b.txt. usage: python3 grade739.py > grade739.txt"""
import math
def load(fn):
    T = {}
    for s in open(fn):
        if s[0] == '#': continue
        c2, r, n, z, _ = s.split(); T[(int(c2), int(r))] = (int(n), int(z))
    return T
def sh(T, k): n, z = T.get(k, (0, 0)); return (z / n if n else float('nan')), n, z
def se(p, n): return math.sqrt(p * (1 - p) / n) if n else float('nan')
def ratio(T, a, b):
    pa, na, za = sh(T, a); pb, nb, zb = sh(T, b); R = pa / pb
    return R, R * math.sqrt((1 - pa) / za + (1 - pb) / zb)
def pf(b): return 'PASS' if b else 'FAIL'
A, B = load('rank739_14a.txt'), load('rank739_26b.txt')
for name, T in (('14a', A), ('26b', B)):
    for k in sorted(T, key=lambda k: (-k[0], k[1])):
        p, n, z = sh(T, k); print(f'{name} chi2 {k[0]:+d} rank {k[1]}: {z}/{n} = {p:.4f} +- {se(p, n):.4f}')
z0 = A.get((1, 0), (0, 0))[1] + B.get((-1, 0), (0, 0))[1]
print('P1: gated vanishing at r = 0:', z0, '->', pf(z0 == 0))
p1, n1, _ = sh(A, (1, 1)); p2, n2, _ = sh(A, (1, 2)); d = p2 - p1; s = math.hypot(se(p1, n1), se(p2, n2))
print(f'P2: 14a gated r2 - r1 = {d:.4f} (2 se {2 * s:.4f}) ->', pf(d > 2 * s))
R, sR = ratio(A, (-1, 1), (-1, 0)); q1, q2 = sh(A, (-1, 1))[0], sh(A, (-1, 2))[0]
print(f'P3: 14a ungated r1/r0 = {R:.3f} +- {sR:.3f}, r2 {q2:.4f} vs r1 {q1:.4f} ->', pf(1.2 <= R <= 1.9 and q2 > q1))
R, sR = ratio(B, (1, 1), (1, 0))
print(f'P4: 26b ungated r1/r0 = {R:.3f} +- {sR:.3f} ->', pf(0.8 <= R <= 1.5))
