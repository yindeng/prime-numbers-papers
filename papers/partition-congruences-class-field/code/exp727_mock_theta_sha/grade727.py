"""Exp 727 grading of out727.txt against pred727.txt, plus post hoc tables."""
import sys, math
from collections import defaultdict, Counter
R = []
for l in open(sys.argv[1]):
    if l[0] == '#': continue
    N, w, t, k, s, b, dev, a, x, y = l.split()
    R.append(dict(N=int(N), w=int(w), t=int(t), k=int(k), s=int(s), b=int(b), dev=float(dev), lhs=int(x), rhs=int(y)))
print('N count', len(R), 'range', R[0]['N'], R[-1]['N'])
nz = [r for r in R if r['b']]
for r in nz: r['m'] = r['b'] // 2 ** ((r['k'] - 1) // 2) if r['b'] % 2 ** ((r['k'] - 1) // 2) == 0 else None
e1 = sum(r['dev'] >= 1e-3 for r in R); e2 = sum(r['m'] is None for r in nz)
print(f'P1 dev >= 1e-3: {e1}; b not divisible by 2^((k-1)/2): {e2} of {len(nz)}', 'PASS' if e1 == e2 == 0 else 'FAIL')
s0 = [r for r in nz if r['s'] == 0]; e = sum(1 for r in s0 if r['m'] is None or r['m'] % 2 == 0)
print(f'P2 m even at s = 0: {e} of {len(s0)}', 'PASS' if e == 0 else 'FAIL')
z = [r for r in R if r['b'] == 0]; e = sum(r['s'] < 2 for r in z)
print(f'P3 b = 0 with s < 2: {e} of {len(z)}', 'PASS' if e == 0 else 'FAIL')
e = sum(r['lhs'] != r['rhs'] for r in R)
print(f'P4 N*alpha^2 != b^2 mod 11: {e} of {len(R)}', 'PASS' if e == 0 else 'FAIL')
ml = {}
for k in (1, 3, 5):
    v = [math.log2(r['m']) for r in nz if r['k'] == k and r['m']]; ml[k] = sum(v) / len(v); print(f'   k={k}: {len(v)} N, mean log2 m {ml[k]:.3f}')
print('P5 mean log2 m decreasing over k = 1, 3, 5', 'PASS' if ml[1] > ml[3] > ml[5] else 'FAIL')
c = sum(1 for r in nz if r['m'] and r['m'] % 11 == 0)
print(f'P6 share 11 | m: {c}/{len(nz)} = {c/len(nz):.4f} vs 3/281 = {3/281:.4f}', 'PASS' if c / len(nz) > 3 / 281 else 'FAIL')
print('\nPost hoc')
print('b = 0 by s:', Counter(r['s'] for r in z), ' all N by s:', Counter(r['s'] for r in R))
print('mean log2 b by k (b != 0):', {k: round(sum(math.log2(r['b']) for r in nz if r['k'] == k) / max(1, sum(r['k'] == k for r in nz)), 3) for k in (1, 3, 5, 7)})
print('m even by s:', {s: f"{sum(1 for r in nz if r['s']==s and r['m']%2==0)}/{sum(1 for r in nz if r['s']==s)}" for s in (0, 2, 4)})
print('Sha = m^2 (odd part) distribution at s = 0, by k:')
for k in (1, 3, 5, 7):
    C = Counter(r['m'] for r in s0 if r['k'] == k); n = sum(C.values())
    if n: print(' k', k, n, 'share m=1', round(C[1] / n, 3), 'share 11|m', round(sum(v for m, v in C.items() if m % 11 == 0) / n, 4), sorted(C.items())[:12])
print('11 | m by k (s = 0):', {k: f"{sum(1 for r in s0 if r['k']==k and r['m']%11==0)}/{sum(1 for r in s0 if r['k']==k)}" for k in (1, 3, 5, 7)})
h = [r for r in nz if r['N'] > 100000]; print('N > 1e5: share 11|m', sum(1 for r in h if r['m'] % 11 == 0), '/', len(h))
