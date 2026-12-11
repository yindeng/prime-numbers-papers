"""Exp 272: attribute (measured - theory) to windows around x = t/m = +-2j/q.
Usage: python3 windows272.py diag272t_*.txt -> windows272_out.txt"""
import sys
from fractions import Fraction
import numpy as np

for f in sys.argv[1:]:
    L = open(f).read().split("\n")
    D = np.array([list(map(float, l.split())) for l in L[1:] if l.strip()])
    x, d = D[:, 1], D[:, 2] - D[:, 3]
    used = np.zeros(len(x), bool)
    print(f"== {f}: total diff {d.sum():+.5f} (measured {D[:,2].sum():+.5f}, theory {D[:,3].sum():+.5f})")
    seen = set()
    for q in range(2, 13):
        tot = 0.0
        for j in range(1, q):
            c = Fraction(2 * j, q)
            if c > 1 or c in seen:
                continue
            seen.add(c)
            for s in (1, -1):
                w = np.abs(x - s * float(c)) < 0.006   # includes the bins near x = -1 (review fix)
                tot += d[w & ~used].sum(); used |= w
        print(f"   q={q:2d}: windows around +-2j/q contribute {tot:+.5f}")
    print(f"   elsewhere: {d[~used].sum():+.5f}  (|bin| noise sd ~ {d[~used].std():.5f} per bin)")
