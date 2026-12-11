"""Exp 722 post hoc: zeros of alpha mod 11 by number of prime factors of N, split into L = 0 and 11 | b > 0.
usage: python3 posthoc722.py out722.txt explore722.txt"""
import sys
from collections import defaultdict
def omega(N):
    k = 0; d = 2
    while d * d <= N:
        if N % d == 0:
            k += 1
            while N % d == 0: N //= d
        d += 1
    return k + (N > 1)
T = defaultdict(lambda: [0, 0, 0, 0])
for f in sys.argv[1:]:
    for l in open(f):
        if not l[0].isdigit(): continue
        r = l.split(); N, a, b = int(r[0]), int(r[1]), int(r[3]); w = omega(N)
        T[w][0] += 1; T[w][1] += a == 0; T[w][2] += b == 0; T[w][3] += b > 0 and b % 11 == 0
print('# omega(N): count, alpha=0, L=0 (b=0), 11|b>0, Z = 11*zero share, Z without L=0 cases')
for w in sorted(T):
    c, z, l0, l11 = T[w]
    print(w, c, z, l0, l11, f'{11 * z / c:.2f}', f'{11 * (z - l0) / max(c - l0, 1):.2f}')
