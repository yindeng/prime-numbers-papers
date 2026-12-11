"""Exp 272: compare per-class excess of the exact-residue weight with the kappa theory.
Usage: python3 analyze272.py diag272_*.txt -> analyze272_out.txt"""
import sys, math
import numpy as np

A = (math.pi ** 2 / 6) * 1.2020569031595942853997 / (math.pi ** 6 / 945)


def factors(v):
    out, d = set(), 2
    while d * d <= v:
        while v % d == 0:
            out.add(d); v //= d
        d += 1
    if v > 1:
        out.add(v)
    return out


def g(p):
    return (p - 1) ** 2 / (p * p - p + 1)


def E(c, r):
    if c == 0:
        if r == 0: return 0.0
        return A / (7 / 6) * math.prod(g(p) for p in factors(r) if p != 3)
    if c == 1:
        if r == 0: return 0.0
        return A / 1.75 * math.prod(g(p) for p in factors(r) if p >= 5)
    v = abs(2 * r - 1)
    return A / 1.75 * math.prod(g(p) for p in factors(v) if p >= 5) if v > 1 else A / 1.75


THEORY = {0: -1.26593, 1: -0.70330, 2: 0.09833}
for f in sys.argv[1:]:
    L = open(f).read().split("\n")
    sq = float(L[0].split()[1])
    D = np.array([list(map(float, l.split())) for l in L[1:] if l.strip()])
    print(f"== {f}  (sum sqrt m = {sq:.0f})")
    tot_meas = tot_theo_counts = 0
    for c in range(3):
        R = D[D[:, 0] == c]
        meas = (R[:, 3] - R[:, 2]).sum() / sq
        # theory with MEASURED counts per r (r < RMAX), E(r) from the formula
        small = R[R[:, 1] < 4000]
        th_counts = sum((E(c, int(r)) - 1) * n for _, r, n, _ in small) / sq
        tail = R[R[:, 1] >= 4000]
        tailx = (tail[:, 3] - tail[:, 2]).sum() / sq
        tot_meas += meas; tot_theo_counts += th_counts + tailx
        print(f"  class {c}: measured {meas:+.5f}  | theory-with-measured-counts {th_counts + tailx:+.5f} | kappa-series {THEORY[c]:+.5f}")
        for r in (0, 1, 2, 3, 4, 5, 6):
            row = R[R[:, 1] == r]
            if len(row):
                n, sw = row[0, 2], row[0, 3]
                print(f"      r={r}: count/sum sqrt m = {n/sq:.4f}  mean w = {sw/n:.4f}  E(r) = {E(c, r):.4f}")
    print(f"  TOTAL measured {tot_meas:+.5f}  theory-with-measured-counts {tot_theo_counts:+.5f}  kappa -1.87100")
