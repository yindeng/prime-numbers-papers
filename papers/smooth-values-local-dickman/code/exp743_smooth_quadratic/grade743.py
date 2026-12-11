"""Exp 743: grade pred743.txt. Reads model743.txt (lines 'POLY NLO NHI a P_model') and the sieve histograms
out743_1.txt (n^2+1) and out743_3.txt (n^2+n+1) (H lines of lpf658/lpf685: a = ln P+/ln n bins of width 0.0005).
Comparators: Murphy's alpha shift rho((ln f + alpha)/(a ln n)) and plain rho(ln f/(a ln n)), averaged over n.
usage: python3 grade743.py > grade743.txt"""
import math, numpy as np
def rho_tab(umax=12, h=1e-4):
    n = int(umax / h) + 1; r = np.ones(n + 1); m = int(round(1 / h))
    for i in range(m + 1, n + 1): r[i] = r[i - 1] - h * (r[i - m] + r[i - 1 - m]) / 2 / (i * h - h / 2)
    return lambda u: r[int(round(u / h))]
rho = rho_tab()
def alpha(poly, P=10 ** 7):
    s = np.ones(P + 1, bool); s[:2] = False
    for i in range(2, int(P ** .5) + 1):
        if s[i]: s[i * i::i] = False
    a = 0.0
    for p in np.nonzero(s)[0]:
        p = int(p); lp = math.log(p)
        if poly == 1: Ef = 0.5 if p == 2 else (2 / (p - 1) if p % 4 == 1 else 0)
        else: Ef = 1 / 3 if p == 3 else (2 / (p - 1) if p % 3 == 1 else 0)
        a += lp * (1 / (p - 1) - Ef)
    return a
M = {}
for s in open('model743.txt'):
    p, lo, hi, a, m = s.split(); M[(int(p), float(a))] = (float(lo), float(hi), float(m))
res = {}
for poly in (1, 3):
    H = {}
    for s in open(f'out743_{poly}.txt'):
        t = s.split()
        if t[0] == 'H': H[int(t[1])] = int(t[2])
    N = sum(H.values()); al = alpha(poly)
    f = (lambda n: n * n + 1) if poly == 1 else (lambda n: n * n + n + 1)
    print(f'poly {poly}: n count {N}, Murphy alpha {al:.5f}')
    for a in (0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0):
        lo, hi, m = M[(poly, a)]; k = round(a / 0.0005); c = sum(v for b, v in H.items() if b < k)
        ns = np.linspace(lo, hi, 41)
        mur = np.mean([rho((math.log(f(n)) + al) / (a * math.log(n))) for n in ns])
        pl = np.mean([rho(math.log(f(n)) / (a * math.log(n))) for n in ns])
        z = (c - N * m) / math.sqrt(N * m); res[(poly, a)] = (z, abs(c / N - m) < abs(c / N - mur))
        print(f'  a {a}: count {c}, obs {c / N:.6e}, model {m:.6e}, z {z:+.2f}; Murphy {mur:.6e} (obs/M {c / N / mur:.3f}); plain rho {pl:.4e} (obs/rho {c / N / pl:.3f})')
def pf(b): return 'PASS' if b else 'FAIL'
for P, poly in (('P1', 1), ('P2', 3)):
    zs = [res[(poly, a)][0] for a in (0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0)]
    print(f'{P}: poly {poly}, max |z| {max(map(abs, zs)):.2f} (<= 3) ->', pf(max(map(abs, zs)) <= 3))
w = sum(v[1] for v in res.values())
print(f'P3: model closer than Murphy alpha in {w}/16 cells ->', pf(w == 16))
