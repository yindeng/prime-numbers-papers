"""Exp 726 grading of out726.txt against pred726.txt, plus the post hoc table by k = omega + t (log2 of prod c_q)."""
import sys, re
from collections import defaultdict
L = open(sys.argv[1]).read().splitlines(); C = {}
for l in L:
    if l.startswith('#'):
        if 'violations' in l: viol = int(l.split()[-1])
        continue
    s, w, t, c, z, Z, se = l.split(); C[(int(s), w, int(t))] = (int(c), int(z), float(Z), float(se))
ex = {(1, 0): 0.935, (2, 1): 0.771, (3, 0): 0.880, (3, 2): 0.523, (4, 1): 0.729}
def g(s, w, t): return C[(s, str(w), t)]
print('P0 parity violations', viol, 'PASS' if viol == 0 else 'FAIL')
a, b = g(0, 3, 0), g(0, 3, 2); d = a[2] - b[2]; se = (a[3] ** 2 + b[3] ** 2) ** .5
print(f'P1 s=0 omega=3: Z(t=0) {a[2]:.3f} - Z(t=2) {b[2]:.3f} = {d:.3f}, se {se:.3f}, {d/se:.2f} se', 'PASS' if d > 2 * se else 'FAIL')
z = [g(0, 'all', t)[2] for t in (0, 1, 2)]
print('P2 s=0 pooled Z(t=0,1,2)', z, 'PASS' if z[0] > z[1] > z[2] else 'FAIL')
a, b = g(2, 3, 0), g(2, 3, 2)
print(f'P3 s=2 omega=3: Z(t=2) {b[2]:.3f} vs Z(t=0) {a[2]:.3f}', 'PASS' if b[2] > a[2] else 'FAIL')
k = sum(g(0, w, t)[2] > ex[(w, t)] for w, t in ex)
print('P4 growth', [(w, t, ex[(w, t)], g(0, w, t)[2]) for w, t in ex], f'{k}/5', 'PASS' if k >= 4 else 'FAIL')
print('\nPost hoc: s=0 by k = omega + t (prod c_q = 2^k)')
K = defaultdict(lambda: [0, 0])
for (s, w, t), (c, zz, _, _) in C.items():
    if s == 0 and w != 'all': K[int(w) + t][0] += c; K[int(w) + t][1] += zz
for kk in sorted(K):
    c, zz = K[kk]; p = zz / c; cells = [(int(w), t, C[(0, w, t)][0], C[(0, w, t)][2]) for (s, w, t) in C if s == 0 and w != 'all' and int(w) + t == kk]
    print(kk, c, f'{11*p:.3f} ± {11*(p*(1-p)/c)**.5:.3f}', cells)
