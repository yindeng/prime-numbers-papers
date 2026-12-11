"""Exp 705: alpha(n) (coefficients of Ramanujan's mock theta f(q)) mod l, by square class e = ((1 - 24n)/l),
squarefreeness of N = 24n - 1 and omega(N) (number of distinct prime factors). Z = l * share of alpha(n) = 0 mod l.
usage: om705.py BINDIR N0 N1 L1,L2,...   (BINDIR: mt705 output for n <= N1)"""
import sys, numpy as np
bdir, N0, N1 = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]); L = [int(x) for x in sys.argv[4].split(',')]
n = np.arange(N0 + 1, N1 + 1, dtype=np.int64); N = 24 * n - 1
rest = N.copy(); om = np.zeros(len(n), np.int8); sqf = np.ones(len(n), bool)
lim = int((24 * N1) ** 0.5) + 2
sv = np.ones(lim + 1, bool); sv[:2] = False
for i in range(2, int(lim ** 0.5) + 1):
    if sv[i]: sv[i * i::i] = False
for q in map(int, np.nonzero(sv)[0]):
    if q < 5: continue
    r = (pow(24, -1, q) - (N0 + 1)) % q            # first index with 24n = 1 mod q
    idx = np.arange(r, len(n), q)
    if not len(idx): continue
    om[idx] += 1
    rest[idx] //= q
    m = rest[idx] % q == 0
    if m.any(): sqf[idx[m]] = False
    while m.any():
        idx = idx[m]; rest[idx] //= q; m = rest[idx] % q == 0
om[rest > 1] += 1
print(f"# om705: alpha(n) mod l, n in ({N0}, {N1}]; Z = l * zero share; omega capped at 5")
for l in L:
    a = np.frombuffer(open(f'{bdir}/a{l}.bin', 'rb').read(), np.uint8)[N0 + 1:N1 + 1]
    r = (1 - 24 * n) % l
    qr = np.zeros(l, np.int8); qr[[x * x % l for x in range(1, l)]] = 1
    e = np.where(r == 0, 0, np.where(qr[r] == 1, 1, -1))
    z = a == 0
    for ee in (-1, 1):
        for s in (True, False):
            for w in range(1, 6):
                sel = (e == ee) & (sqf == s) & (np.minimum(om, 5) == w)
                t = int(sel.sum())
                if t < 2: continue
                k = int(z[sel].sum()); p = k / t
                print(f"l={l:2d} e={ee:+d} {'sqf' if s else 'nonsqf':6s} omega={w} count {t:8d} zeros {k:7d} Z {l*p:.4f} se {l*(p*(1-p)/t)**0.5:.4f}")
