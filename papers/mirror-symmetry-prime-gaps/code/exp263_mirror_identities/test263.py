"""exp263: brute-force check of tri263 output (sympy primes) at small x, several thread counts."""
import os, subprocess, sys
from collections import Counter, defaultdict
from sympy import primerange
HERE = os.path.dirname(os.path.abspath(__file__))
subprocess.run(['gcc', '-O3', '-march=native', '-o', os.path.join(HERE, 'tri263'), os.path.join(HERE, 'tri263.c'), '-lpthread', '-lm'], check=True)
xs = [100000, 2000003]
P = list(primerange(17, xs[-1] + 2000))
def brute(x):
    H, T = Counter(), defaultdict(lambda: [0]*7)
    for i in range(len(P) - 2):
        p, p2, p3 = P[i], P[i+1], P[i+2]
        if p >= x: break
        g1, g2 = p2 - p, p3 - p2
        for q in [3,4,5,7,8,9,11,12,15,24]: H[(q, p % q, p2 % q, g1)] += 1
        for q in [3,4,5,7,8,9,11,12]:
            s = T[(q, p % q, p2 % q, p3 % q)]
            for j, v in enumerate([1, g1, g2, g1*g1, g2*g2, g1*g2, (g1*g2)**2]): s[j] += v
    return H, T
ok = True
for nt in [1, 3]:
    out = subprocess.run([os.path.join(HERE, 'tri263'), str(nt)] + [str(x) for x in xs], capture_output=True, text=True, check=True).stdout
    got = defaultdict(dict)
    for l in out.splitlines():
        f = l.split()
        if f[0] == 'H': got[int(f[1])][('H',) + tuple(map(int, f[2:6]))] = int(f[6])
        if f[0] == 'T': got[int(f[1])][('T',) + tuple(map(int, f[2:6]))] = list(map(int, f[6:]))
    for x in xs:
        H, T = brute(x)
        exp = {('H',) + k: v for k, v in H.items()}; exp.update({('T',) + k: v for k, v in T.items()})
        if exp != got[x]: ok = False; print('MISMATCH', nt, x, len(exp), len(got[x]))
print('PASS' if ok else 'FAIL'); sys.exit(0 if ok else 1)
