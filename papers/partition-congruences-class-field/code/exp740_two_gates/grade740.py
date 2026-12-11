"""Exp 740: grade pred740.txt from tab740.txt. usage: python3 grade740.py > grade740.txt"""
import math
T = {}
for s in open('tab740.txt'):
    if s[0] == '#': continue
    a, r, n, z, _ = s.split(); T[(int(a), int(r))] = (int(n), int(z))
def g(k): return T.get(k, (0, 0))
def pf(b): return 'PASS' if b else 'FAIL'
for k in sorted(T): n, z = T[k]; print(f'T {k[0]} r {k[1]}: {z}/{n} = {z / n:.4f}')
bad = sum(z for (a, r), (n, z) in T.items() if a == 1 or r == 0)
print('P1: vanishing at T = 1 or r = 0:', bad, '->', pf(bad == 0))
(n4, z4), (n16, z16) = g((4, 1)), g((16, 1)); p4, p16 = z4 / n4, z16 / n16
s = math.hypot(math.sqrt(p4 * (1 - p4) / n4), math.sqrt(p16 * (1 - p16) / n16))
print(f'P2: r=1 T16 - T4 = {p16 - p4:.4f} (2 se {2 * s:.4f}) ->', pf(p16 - p4 > 2 * s))
print(f'P3: r=1 T4 {p4:.4f} in [0.24,0.36], T16 {p16:.4f} in [0.48,0.72] ->', pf(0.24 <= p4 <= 0.36 and 0.48 <= p16 <= 0.72))
n2 = sum(g((a, 2))[0] for a in (4, 16)); z2 = sum(g((a, 2))[1] for a in (4, 16))
print(f'P4: r=2, T in {{4,16}}: {z2}/{n2} ->', 'n/a' if n2 < 10 else pf(z2 / n2 >= 0.6))
