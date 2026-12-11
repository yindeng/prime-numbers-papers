"""Exp 745: grade pred745.txt from model745.txt and out745_4.txt, out745_5.txt (pc745 histograms of ln P+/ln n).
Comparators: plain rho(ln f/(a ln n)) and Murphy's alpha shift rho((ln f + alpha)/(a ln n)),
alpha = sum_p ln p (1/(p - 1) - E v_p(f)) (E v_p = r_p/(p - 1) unramified, 1/p ramified), primes <= 1e7.
Run from this directory: python3 grade745.py > grade745.txt"""
import math, numpy as np
h = 1e-4; n = int(14 / h) + 1; r = np.ones(n + 1); m = int(round(1 / h))
for i in range(m + 1, n + 1): r[i] = r[i - 1] - h * (r[i - m] + r[i - 1 - m]) / 2 / (i * h - h / 2)
rho = lambda u: r[int(round(u / h))]
PM = 10 ** 7; s = np.ones(PM + 1, bool); s[:2] = False
for i in range(2, int(PM ** .5) + 1):
    if s[i]: s[i * i::i] = False
def ev(P, p):
    if p == 3 or (P == 4 and p == 2): return 1 / p
    if P == 4: rr = 1 if p % 3 == 2 else (3 if pow(2, (p - 1) // 3, p) == 1 else 0)
    else: rr = 3 if p % 9 in (1, 8) else 0
    return rr / (p - 1)
f = {4: lambda x: x ** 3 + 2, 5: lambda x: x ** 3 - 3 * x + 1}
name = {4: 'n^3+2', 5: 'n^3-3n+1'}
ps = [int(p) for p in np.nonzero(s)[0]]
al = {P: sum(math.log(p) * (1 / (p - 1) - ev(P, p)) for p in ps) for P in (4, 5)}
M = {}
for l in open('model745.txt'):
    t = l.split(); M.setdefault(int(t[0]), []).append((float(t[1]), float(t[2]), float(t[3]), float(t[4])))
zs = {}; closer = 0; cells = 0
for P in (4, 5):
    H = {}
    for l in open(f'out745_{P}.txt'):
        if l[0] == '#': N = int(l.split()[-1]); continue
        b, c = map(int, l.split()); H[b] = c
    print(f'{name[P]}: values {N}, Murphy alpha {al[P]:.5f}'); zs[P] = []
    for lo, hi, a, mod in M[P]:
        ns = np.linspace(lo, hi, 21)
        mur = np.mean([rho((math.log(f[P](x)) + al[P]) / (a * math.log(x))) for x in ns])
        pl = np.mean([rho(math.log(f[P](x)) / (a * math.log(x))) for x in ns])
        k = round(a / 0.0005); c = sum(v for b, v in H.items() if b < k)
        z = (c - N * mod) / math.sqrt(N * mod * (1 - mod)); zs[P].append(z)
        closer += abs(c / N - mod) < abs(c / N - mur); cells += 1
        print(f'  a {a}: model {mod:.6e} | observed {c} ({c / N:.6e}) z {z:+.2f} | Murphy {mur:.5e} plain rho {pl:.5e}')
def pf(b): return 'PASS' if b else 'FAIL'
for i, P in enumerate((4, 5)):
    mz = max(map(abs, zs[P])); print(f'P{i + 1}: {name[P]}, max |z| {mz:.2f} ->', pf(mz <= 3))
print(f'P3: model closer than Murphy alpha in {closer}/{cells} cells ->', pf(closer >= 10))
