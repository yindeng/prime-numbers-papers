"""Exp 732 post hoc (not registered): vanishing ratio T=16 / T=4 per data set and pooled per curve, with a
delta-method standard error, against the RMT (sqrt T: 2) and log-normal readings."""
from collections import defaultdict
F = {'37a': ['../exp728_sha_tamagawa/out728_37a.txt', '../exp729_twist_tamagawa_class/out729_37a.txt',
             '../exp731_twist_discretisation/out731_37a.txt', 'out732_37a.txt'],
     '66a': ['../exp728_sha_tamagawa/out728_66a.txt', '../exp729_twist_tamagawa_class/out729_66a.txt',
             '../exp731_twist_discretisation/out731_66a.txt', 'out732_66a.txt']}
def counts(fn, cv):
    c = defaultdict(lambda: [0, 0])
    for l in open(fn):
        if l[0] == '#': continue
        N, w, K, x, d = l.split(); K = int(K); T = 2 ** K if cv == '37a' else 2 ** (K - 1)
        c[T][0] += x == '0'; c[T][1] += 1
    return c
def ratio(a, b):
    p, q = a[0] / a[1], b[0] / b[1]; r = p / q
    se = r * ((1 - p) / (p * a[1]) + (1 - q) / (q * b[1])) ** 0.5; return r, se
for cv, fs in F.items():
    P = defaultdict(lambda: [0, 0])
    for fn in fs:
        c = counts(fn, cv)
        for T in c: P[T][0] += c[T][0]; P[T][1] += c[T][1]
        r, se = ratio(c[16], c[4]); print(cv, fn.split('/')[-1], f'v4 {c[4][0]/c[4][1]:.4f} v16 {c[16][0]/c[16][1]:.4f} ratio {r:.2f} +- {se:.2f}')
    r, se = ratio(P[16], P[4]); print(cv, 'pooled', f'v4 {P[4][0]/P[4][1]:.4f} (n {P[4][1]}) v16 {P[16][0]/P[16][1]:.4f} (n {P[16][1]}) ratio {r:.2f} +- {se:.2f}')
