#!/usr/bin/env python3
"""R6 experiment 4 (task E): weights |b(z)| on dyadic ranges and the rarity of 'nearly prime' z.
delta = 1:  |b(z)| = prod_{p|z} 1/|p-4| for odd squarefree z.
(a) D(Z)  = sum_{Z<=z<2Z} |b(z)|                      -- should be O(1), not O(1/ln Z)
(b) NP(Z,Y) = sum over z with NO divisor in [Y, z/Y]  -- Lemma mw:lem:np: <= c ln Y / ln Z
    (divisor condition tested literally by enumerating all divisors)
(c) characterisation used in the proof: such z = m' p, p prime > z/Y, m' < Y  (needs Z >= Y^3).
"""
import math, sys
import numpy as np

ZMAX = int(float(sys.argv[1])) if len(sys.argv) > 1 else 2 * 10 ** 6
N = 2 * ZMAX + 1
spf = np.zeros(N + 1, dtype=np.int32)
for i in range(2, N + 1):
    if spf[i] == 0:
        spf[i::i] = np.where(spf[i::i] == 0, i, spf[i::i])

def fact(z):
    ps = []
    while z > 1:
        p = int(spf[z]); ps.append(p); z //= p
    return ps

def divisors(ps):
    ds = [1]
    for p in ps:
        ds += [d * p for d in ds]
    return ds

print("%10s %8s | %8s | %10s %10s %8s | charact." % ("Z", "Y", "D(Z)", "NP(Z,Y)", "lnY/lnZ", "ratio"))
for Z in [10 ** 4, 10 ** 5, 10 ** 6, ZMAX]:
    D = 0.0
    rows = {}
    Ys = [y for y in (4, 8, 16, 32, 64) if y ** 3 <= Z]
    NP = {y: 0.0 for y in Ys}; bad = {y: 0 for y in Ys}
    for z in range(Z | 1, 2 * Z, 2):
        ps = fact(z)
        if len(set(ps)) != len(ps): continue
        b = 1.0
        for p in ps: b /= abs(p - 4)
        D += b
        ds = None
        for y in Ys:
            # quick test via characterisation, then literal verification
            pk = max(ps) if ps else 1
            cand = (pk * y > z) and (z // pk < y)
            if ds is None: ds = divisors(ps)
            lit = not any(y <= d and d * y <= z for d in ds)
            if lit != cand: bad[y] += 1
            if lit: NP[y] += b
    for y in Ys:
        print("%10d %8d | %8.4f | %10.5f %10.5f %8.3f | mismatches %d" % (Z, y, D, NP[y], math.log(y) / math.log(Z), NP[y] / (math.log(y) / math.log(Z)), bad[y]))
