"""Exp 705: check mt705 against the defining series f(q) = sum q^{n^2} / prod_{j<=n} (1 + q^j)^2 for n <= 300, and
om705.py's omega/squarefree sieve against sympy for n in (1000, 3000]. usage: check705.py (runs ./mt705)"""
import os, subprocess, tempfile, sys
from sympy import factorint
M = 301
def mul(a, b):
    c = [0] * M
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b[:M - i]): c[i + j] += x * y
    return c
def inv1p(j):
    c = [0] * M
    for k in range(0, M, j): c[k] = (-1) ** (k // j)
    return c
f = [0] * M; f[0] = 1; den = [1] + [0] * (M - 1); k = 1
while k * k < M:
    den = mul(den, mul(inv1p(k), inv1p(k))); t = [0] * M; t[k * k] = 1; f = [x + y for x, y in zip(f, mul(t, den))]; k += 1
bad = 0
with tempfile.TemporaryDirectory() as d:
    subprocess.run(['./mt705', str(M - 1), d, '5,7,11,13,17,19,23,29,31,251'], check=True)
    for l in (5, 7, 11, 13, 17, 19, 23, 29, 31, 251):
        a = open(f'{d}/a{l}.bin', 'rb').read(); bad += sum(a[i] != f[i] % l for i in range(M))
    print(f"mt705 vs defining series, n <= {M - 1}, 10 moduli: {bad} mismatches; f = {f[:8]} ...")
    subprocess.run(['./mt705', '3000', d, '5'], check=True)
    out = subprocess.run([sys.executable, 'om705.py', d, '1000', '3000', '5'], capture_output=True, text=True).stdout
    import collections
    C = collections.Counter()
    for n in range(1001, 3001):
        fa = factorint(24 * n - 1); r = (1 - 24 * n) % 5
        if r == 0: continue
        e = 1 if r in (1, 4) else -1
        C[(e, max(fa.values()) == 1, min(len(fa), 5))] += 1
    mine = {}
    for line in out.splitlines()[1:]:
        import re; m = re.match(r"l=\s*\d+ e=([+-]1) (\w+)\s+omega=(\d) count\s+(\d+)", line)
        mine[(int(m[1]), m[2] == 'sqf', int(m[3]))] = int(m[4])
    print("om705 counts vs sympy factorint, n in (1000, 3000]:", 'identical' if mine == {k: v for k, v in C.items() if v >= 2} else f'DIFFERENT {mine} {C}')
