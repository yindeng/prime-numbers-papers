"""Exp 301, POST HOC: is the Beatty map approximately multiplicative?  For f(n) = floor(n alpha), the share of n <= X with
lambda(f(d n)) = lambda(d) lambda(f(n)), d = 2..5: exact when {n alpha} < 1/d; independent coins would give 1/2.
n XOR 1 as a control.  Omega by a smallest-prime-factor sieve.  Usage: python3 mech301.py > mech301_out.txt"""
import math
import numpy as np
X = 10 ** 6; M = 5 * X * 4 + 10
spf = np.zeros(M + 1, dtype=np.int64)
for p in range(2, int(M ** 0.5) + 1):
    if spf[p] == 0:
        blk = spf[p * p::p]; blk[blk == 0] = p; spf[p * p::p] = blk
idx = np.arange(M + 1); spf[(spf == 0) & (idx >= 2)] = idx[(spf == 0) & (idx >= 2)]
om = np.zeros(M + 1, dtype=np.int16); rest = np.arange(M + 1, dtype=np.int64)
active = rest >= 2
while active.any():
    p = spf[rest[active]]; rest[active] //= p; om[active] += 1; active = rest >= 2
    # refresh spf for the reduced values
lam = np.where(om % 2 == 0, 1, -1); lam[0] = lam[1] = 1
assert lam[12] == -1 and lam[30] == -1 and lam[36] == 1 and lam[97] == -1
n = np.arange(1, X + 1)
for name, alpha in (("sqrt2", math.sqrt(2)), ("pi", math.pi)):
    f = np.floor(n * alpha).astype(np.int64)
    for d in (2, 3, 4, 5):
        fd = np.floor(d * n * alpha).astype(np.int64); ex = fd == d * f
        same = np.mean(lam[fd] == lam[d] * lam[f])
        print(f"{name}: d={d}: share lambda(f(dn)) = lambda(d) lambda(f(n)) = {same:.4f}  (exact f(dn) = d f(n): {ex.mean():.4f}; among the rest {np.mean((lam[fd] == lam[d] * lam[f])[~ex]):.4f})")
for d in (2, 3):
    f = n ^ 1; fd = (d * n) ^ 1
    print(f"XOR1 control: d={d}: share = {np.mean(lam[fd] == lam[d] * lam[f]):.4f}")
