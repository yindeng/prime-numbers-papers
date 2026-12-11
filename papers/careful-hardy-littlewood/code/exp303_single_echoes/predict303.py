"""Exp 303: lambda-free predictions for S_a = sum_{n in W, Omega(n)=a} lambda(floor(n^{3/2})) on dyadic windows
W_j = [2^j, 2^{j+1}), j = 10..29.  D_a = sum over squares n = m^2 in W with Omega(n) = a of lambda(m^3) = (-1)^{Omega(m)}
(the single echo; a = 2 Omega(m) is even).  V_a = N_a + 2 P_a from lib echo (pair echoes).  Also Z0 = sqrt(sum D^2/V),
the expected matched-filter z.  Usage: python3 predict303.py > predict303.txt"""
import os, subprocess, sys, math
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '../../lib'))
from primelab import provenance_line
ECHO = os.path.join(HERE, '../../lib/primelab/echo')
M = 1 << 15
om = [0] * (M + 1); rest = list(range(M + 1))
for p in range(2, M + 1):
    if rest[p] == p and om[p] == 0 and all(p % q for q in range(2, int(p ** .5) + 1)):
        q = p
        while q <= M:
            for k in range(q, M + 1, q): om[k] += 1
            q *= p
print(provenance_line())
z2 = 0
for j in range(10, 30):
    X1, X2 = 1 << j, 1 << (j + 1)
    out = subprocess.run([ECHO, 'predict', '2', str(X1), str(X2)], capture_output=True, text=True, check=True).stdout
    NP = {int(l.split()[1]): (int(l.split()[2]), int(l.split()[3])) for l in out.splitlines() if l.startswith('P ')}
    D = {a: 0 for a in range(1, 9)}
    m = math.isqrt(X1 - 1) + 1
    while m * m < X2:
        a = 2 * om[m]
        if a <= 8: D[a] += (-1) ** om[m]
        m += 1
    for a in range(1, 9):
        N, Pp = NP[a]; V = N + 2 * Pp; z2 += D[a] ** 2 / V
        print(f"W {j} {a} {N} {Pp} {D[a]}")
print(f"# Z0 = sqrt(sum D^2/V) over all windows and classes = {math.sqrt(z2):.3f}")
