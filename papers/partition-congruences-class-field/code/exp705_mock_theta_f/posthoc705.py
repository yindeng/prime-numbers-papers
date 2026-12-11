"""Exp 705 post hoc (not registered): where the non-square-class zero excess of alpha(n) mod l sits.
(a) Z by the number of distinct prime factors of N = 24n - 1 below 200 (squarefree N), both classes.
(b) For each prime 5 <= q < 120 (q != l) exactly dividing N, class e = -1: Z split by the genus value
    G = (d'/q), d' = -N/q* (q* = +-q = 1 mod 4), i.e. the genus character chi_{q*} at the ramified prime above q;
    with (q*/2), (q*/3), (q*/l) for reference. usage: posthoc705.py BINDIR N0 N1 L1,L2"""
import sys, numpy as np
bdir, N0, N1 = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]); L = [int(x) for x in sys.argv[4].split(',')]
n = np.arange(N0 + 1, N1 + 1, dtype=np.int64); N = 24 * n - 1
def lg(a, p): a %= p; return 0 if a == 0 else (1 if pow(a, (p - 1) // 2, p) == 1 else -1)
primes = [q for q in range(5, 200) if all(q % p for p in range(2, int(q ** .5) + 1))]
nsm = np.zeros(len(n), np.int8); sqf = np.ones(len(n), bool)
for q in primes:
    nsm[np.arange((pow(24, -1, q) - (N0 + 1)) % q, len(n), q)] += 1
    sqf[np.arange((pow(24, -1, q * q) - (N0 + 1)) % (q * q), len(n), q * q)] = False
for q in range(200, int((24 * N1) ** .5) + 1):
    if all(q % p for p in range(2, int(q ** .5) + 1)):
        sqf[np.arange((pow(24, -1, q * q, ) - (N0 + 1)) % (q * q), len(n), q * q)] = False
print(f"# posthoc705: n in ({N0}, {N1}]; Z = l * zero share")
for l in L:
    a = np.frombuffer(open(f'{bdir}/a{l}.bin', 'rb').read(), np.uint8)[N0 + 1:N1 + 1]; z = a == 0
    r = (1 - 24 * n) % l; qr = np.zeros(l, np.int8); qr[[x * x % l for x in range(1, l)]] = 1
    e = np.where(r == 0, 0, np.where(qr[r] == 1, 1, -1))
    for ee in (-1, 1):
        for k in range(5):
            sel = (e == ee) & sqf & (nsm == k); t = int(sel.sum()); p = z[sel].mean()
            print(f"(a) l={l:2d} e={ee:+d} small factors (<200) {k}: count {t:8d} Z {l*p:.4f} se {l*(p*(1-p)/t)**.5:.4f}")
    for q in primes:
        if q == l or q > 120: continue
        qs = q if q % 4 == 1 else -q
        div = (N % q == 0) & (N % (q * q) != 0) & (e == -1)
        dprime = (-N) // qs
        G = np.array([0] + [lg(x, q) for x in range(1, q)])[dprime % q]
        zz = []
        for s in (-1, 1):
            sel = div & (G == s); t = int(sel.sum()); p = z[sel].mean(); zz.append((l * p, l * (p * (1 - p) / t) ** .5, t))
        d = zz[1][0] - zz[0][0]; sd = (zz[0][1] ** 2 + zz[1][1] ** 2) ** .5
        print(f"(b) l={l:2d} q={q:3d} (q*/2)={lg(qs,8) if False else (1 if qs % 8 == 1 else -1):+d} (q*/3)={lg(qs,3):+d} (q*/l)={lg(qs,l):+d}: "
              f"G=-1 Z {zz[0][0]:.3f} ({zz[0][2]}), G=+1 Z {zz[1][0]:.3f} ({zz[1][2]}), diff {d:+.3f} ({d/sd:+.1f} se)")
