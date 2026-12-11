"""Exp 740 post hoc: at 5-rank 1, vanishing share by T and v5(h) (5 || h vs 25 | h).
usage: python3 posthoc740.py > posthoc740.txt (reads out740.txt, h740.txt, out740.txt.rank5)"""
from collections import Counter
h = dict(tuple(map(int, s.split())) for s in open('h740.txt'))
r = dict(tuple(map(int, s.split())) for s in open('out740.txt.rank5'))
C = Counter()
for s in open('out740.txt'):
    if s[0] == '#': continue
    N, w, K, x, d = s.split(); N = int(N)
    if r[N] != 1: continue
    v = 0; m = h[N]
    while m % 5 == 0: m //= 5; v += 1
    C[(2 ** int(K), min(v, 2), int(x) == 0)] += 1
print('# 5-rank 1: T, v5(h) (2 means >= 2), twists, vanishing, share +- se')
for T in (4, 16):
    for v in (1, 2):
        a, n = C[(T, v, True)], C[(T, v, True)] + C[(T, v, False)]
        p = a / n; print(T, v, n, a, f'{p:.4f} +- {(p * (1 - p) / n) ** 0.5:.4f}')
