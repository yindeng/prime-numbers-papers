"""Exp 232: brute-force check of cnt232 (trial division) for p <= X."""
import subprocess, math, sys
from collections import Counter
X = int(sys.argv[1]) if len(sys.argv) > 1 else 200000
C2 = 0.66016181584686957392781211

def fac(n):
    f = {}; d = 2
    while d * d <= n:
        while n % d == 0: f[d] = f.get(d, 0) + 1; n //= d
        d += 1
    if n > 1: f[n] = f.get(n, 0) + 1
    return f

out = subprocess.run(['./cnt232', 'data', str(X)], capture_output=True, text=True).stdout.split('\n')
P, Pw, M, Mw = Counter(), Counter(), Counter(), Counter()
for m in range(5, X + 3, 2):
    f = fac(m); h = 1.0
    for l in f: h *= (l - 1) / (l - 2)
    w = 2 * C2 * h / math.log(m - 2)
    M[sum(f.values())] += w; Mw[len(f)] += w
    if len(fac(m - 2)) == 1 and fac(m - 2) == {m - 2: 1}:
        P[sum(f.values())] += 1; Pw[len(f)] += 1
bad = rows = 0
for line in out:
    if not line or line[0] == '#': continue
    b, k, mo, mw, bo, bw, po, pw = line.split(); k = int(k); rows += 1
    if int(po) != P[k] or int(pw) != Pw[k] or abs(float(mo) - M[k]) > 1e-4 or abs(float(mw) - Mw[k]) > 1e-4:
        bad += 1; print('MISMATCH', line, P[k], Pw[k], M[k], Mw[k])
print(f'X={X}: {rows} rows, {bad} mismatches; twin count {P[1]}')
