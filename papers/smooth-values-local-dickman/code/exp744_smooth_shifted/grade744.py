"""Exp 744: grade pred744.txt from model744.txt and out744.txt (pm744 histograms: M = p - 1, P = p + 1).
Comparators: plain rho(1/a) at the size of p, and Murphy's alpha shift rho((ln p + alpha)/(a ln p)) with
alpha = -ln 2 - sum_{q odd} ln q/(q - 1)^2 (expected valuations of p - 1). usage: python3 grade744.py > grade744.txt"""
import math, numpy as np
h = 1e-4; n = int(14 / h) + 1; r = np.ones(n + 1); m = int(round(1 / h))
for i in range(m + 1, n + 1): r[i] = r[i - 1] - h * (r[i - m] + r[i - 1 - m]) / 2 / (i * h - h / 2)
rho = lambda u: r[int(round(u / h))]
P = 10 ** 7; s = np.ones(P + 1, bool); s[:2] = False
for i in range(2, int(P ** .5) + 1):
    if s[i]: s[i * i::i] = False
al = -math.log(2) - sum(math.log(q) / (q - 1) ** 2 for q in map(int, np.nonzero(s)[0]) if q > 2)
H = {'M': {}, 'P': {}}
for l in open('out744.txt'):
    t = l.split()
    if t[0] == '#': N = int(t[2]); continue
    H[t[0]][int(t[1])] = int(t[2])
M = [(float(l.split()[0]), float(l.split()[1]), float(l.split()[2]), float(l.split()[3])) for l in open('model744.txt')]
print(f'primes {N}, Murphy alpha {al:.5f}')
zs = {'M': [], 'P': []}; closer = 0
for lo, hi, a, mod in M:
    ps = np.linspace(lo, hi, 21)
    mur = np.mean([rho((math.log(p) + al) / (a * math.log(p))) for p in ps]); pl = np.mean([rho(1 / a) for p in ps])
    k = round(a / 0.0005); line = f'a {a}: model {mod:.6e}'
    for sg in ('M', 'P'):
        c = sum(v for b, v in H[sg].items() if b < k); z = (c - N * mod) / math.sqrt(N * mod * (1 - mod)); zs[sg].append(z)
        closer += abs(c / N - mod) < abs(c / N - mur)
        line += f' | p{"-" if sg == "M" else "+"}1 {c} ({c / N:.6e}) z {z:+.2f}'
    print(line + f' | Murphy {mur:.5e} plain rho {pl:.5e}')
def pf(b): return 'PASS' if b else 'FAIL'
print('P1: p - 1, max |z|', f'{max(map(abs, zs["M"])):.2f}', '->', pf(max(map(abs, zs['M'])) <= 3))
print('P2: p + 1, max |z|', f'{max(map(abs, zs["P"])):.2f}', '->', pf(max(map(abs, zs['P'])) <= 3))
print(f'P3: model closer than Murphy alpha in {closer}/{2 * len(M)} cells ->', pf(closer == 2 * len(M)))
