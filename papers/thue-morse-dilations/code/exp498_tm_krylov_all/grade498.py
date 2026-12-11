"""Exp 498 grader (pred498.txt): python3 grade498.py > grade498_out.txt"""
import re
import numpy as np
from collections import Counter

R = {}
for l in open('kry498_out.txt'):
    if l.startswith('KRY'):
        f = dict(t.split('=', 1) for t in l.split()[1:] if '=' in t and not t.startswith('arnoldi_diff'))
        R[int(f['a'])] = f
E = {}
for l in open('../exp370_tm_dilations/theory370_out.txt'):
    m = re.match(r'RATE a=(\d+) .*eff=([-\d.]+)', l)
    if m: E[int(m.group(1))] = float(m.group(2))
A = sorted(R); print('a computed: %d (%d..%d)' % (len(A), A[0], A[-1]))
print('d agrees across the two primes: %s; S invariant (max err %.1e)' % (
    all(R[a]['d'] == R[a]['d_p2'] for a in A), max(float(R[a]['S_inv_err']) for a in A)))
ratio = np.array([int(R[a]['d']) / a for a in A])
print('D1: median d/a = %.4f <= 0.5: %s' % (np.median(ratio), np.median(ratio) <= 0.5))
diff = {a: float(R[a]['eff*']) - E[a] for a in A if a in E}
ok = sum(abs(x) < 0.01 for x in diff.values())
worst = sorted(diff.items(), key=lambda t: -abs(t[1]))[:8]
print('D2: |eff* - eff_370| < 0.01 for %d of %d (%.1f%%) >= 95%%: %s; worst: %s' % (
    ok, len(diff), 100 * ok / len(diff), ok >= 0.95 * len(diff), ' '.join('%d:%+.4f' % w for w in worst)))
slow = sorted(E, key=lambda a: -E[a])[:50]
ms = np.median([int(R[a]['d']) / a for a in slow])
print('D3: median d/a of the 50 slowest a = %.4f vs all %.4f (above: %s)' % (ms, np.median(ratio), ms > np.median(ratio)))
d4 = [(a, int(R[a]['d']), k + (1 if a == 2 ** k - 1 else 2)) for k in range(2, 10) for a in (2 ** k - 1, 2 ** k + 1) if a in R]
print('D4: d(2^k-1) = k+1, d(2^k+1) = k+2, k = 2..9: %s %s' % (all(x == y for _, x, y in d4), [t for t in d4 if t[1] != t[2]]))
# exploratory
gap = Counter(int(R[a]['dimS']) - int(R[a]['d']) for a in A)
print('EXPLORE dimS - d distribution: %s' % sorted(gap.items()))
exc = [a for a in A if R[a]['d'] != R[a]['dimS']]
print('EXPLORE a with d < dimS (%d): %s' % (len(exc), ' '.join('%d[%s,-%d]' % (a, bin(a)[2:], int(R[a]['dimS']) - int(R[a]['d'])) for a in exc)))
sm = [a for a in A if int(R[a]['d']) <= 2 * a.bit_length() + 2]
print('EXPLORE a with d <= 2*len+2 (small subspaces): %s' % ' '.join('%d[%s]d=%s' % (a, bin(a)[2:], R[a]['d']) for a in sm))
print('EXPLORE max drop/keep among a with dropped eigenvalues: %.1e' % max([float(R[a]['drop/keep']) for a in exc] + [0]))
