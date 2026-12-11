"""Exp 308: grade pred308.txt.  Reads theory308.txt, half308_1e11.txt, half308_1e10_self.txt.  Usage: python3 grade308.py > grade308_out.txt"""
import math, re
import numpy as np
P = lambda ok: 'PASS' if ok else 'FAIL'
NAMES = ['lambda', 'mod4_3'] + [f'sqrt2_{t / 10:.1f}' for t in range(1, 10)] + ['sqrt3_0.5', 'selfref']
PRED = {}
for l in open('theory308.txt'):
    m = re.match(r'PRED set=(\S+) theta=\S+ X=(\d+) H=\S+ mean=(\S+)', l)
    if m: PRED[(m[1], int(m[2]))] = float(m[3])
def load(path):
    C = {}
    for l in open(path):
        if l.startswith('C '):
            t = l.split(); C[int(t[1])] = list(map(int, t[2:]))
    return C
A = load('half308_1e11.txt'); B = load('half308_1e10_self.txt')
idx = {n: i for i, n in enumerate(NAMES)}
def mean(C, name, x): return C[x][idx[name]] / x
XS = [10 ** 9, 10 ** 10, 10 ** 11]
fails = 0; signs = True; print("D1 the curve: measured / predicted mean (sqrt2 family)")
for t in (1, 2, 3, 4, 6, 7, 8, 9):
    name = f'sqrt2_{t / 10:.1f}'; row = []
    for x in XS:
        m = mean(A, name, x); p = PRED[(name, x)]; q = m / p; bad = not (0.7 <= q <= 1.3); fails += bad
        signs &= (m > 0) == (t < 5); row.append(f"{x:.0e}: {m:+.4e} / {p:+.4e} = {q:.3f}{'!' if bad else ''}")
    print(f"  theta={t / 10:.1f}: " + '  '.join(row))
print(f"D1 failures {fails} of 24 (<= 3); signs as predicted: {signs} -> {P(fails <= 3 and signs)}")
fails = 0; print("D2 halves at theta = 1/2: |mean| vs 0.02 min(|pred 0.4|, |pred 0.6|)")
for name, C, xs in [('mod4_3', A, XS), ('sqrt2_0.5', A, XS), ('sqrt3_0.5', A, XS), ('selfref', B, XS[:2])]:
    row = []
    for x in xs:
        thr = 0.02 * min(abs(PRED[('sqrt2_0.4', x)]), abs(PRED[('sqrt2_0.6', x)])); m = mean(C, name, x); bad = abs(m) > thr; fails += bad
        row.append(f"{x:.0e}: {m:+.3e} (thr {thr:.2e}; S/sqrt x {C[x][idx[name]] / math.sqrt(x):+.2f}){'!' if bad else ''}")
    print(f"  {name}: " + '  '.join(row))
print(f"D2 failures {fails} of 11 (<= 1) -> {P(fails <= 1)}")
print("D3 envelope growth: slope of log max|S| vs log X")
ok = True
for name, C, Xs, lo, hi in [('lambda', A, [1e8, 1e9, 1e10, 1e11], .35, .65), ('sqrt2_0.5', A, [1e8, 1e9, 1e10, 1e11], .35, .65),
                            ('sqrt3_0.5', A, [1e8, 1e9, 1e10, 1e11], .35, .65), ('selfref', B, [1e8, 1e9, 1e10], .35, .65), ('mod4_3', A, [1e8, 1e9, 1e10, 1e11], -1, .15)]:
    xs = sorted(C); v = np.array([abs(C[x][idx[name]]) for x in xs]); M = [v[np.array(xs) <= X].max() for X in Xs]
    s = np.polyfit(np.log(Xs), np.log(M), 1)[0]; good = lo <= s <= hi; ok &= good
    print(f"  {name}: envelope {[f'{m:.3g}' for m in M]}  slope {s:.3f} in [{lo}, {hi}] -> {'ok' if good else 'OUT'}")
print(f"D3 -> {P(ok)}")
same = all(A[x][0] == B[x][0] for x in B if x in A); lr = [abs(A[x][0]) / math.sqrt(x) for x in XS]
print(f"D4 lambda column identical in both runs: {same}; |L(x)|/sqrt x at 1e9, 1e10, 1e11: {[f'{r:.3f}' for r in lr]} -> {P(same and max(lr) <= 1.5)}")
