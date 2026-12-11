"""Exp 497 (post-review check): census497.py pools 20 blocks per window but does not add the
19 gaps that straddle the internal block edges. This script finds each straddling gap (previous prime < edge <= next
prime, by deterministic Miller-Rabin) and reports how much adding them changes c_V for every recorded window.
Usage: python3 boundary497.py devcensus497_out.txt census497_1e1*_out.txt"""
import sys, re, math
def mr(n):
    if n < 2: return False
    small = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41]
    for p in small:
        if n % p == 0: return n == p
    d, s = n - 1, 0
    while d % 2 == 0: d //= 2; s += 1
    for a in small:                                     # deterministic below 3.3e24
        x = pow(a, d, n)
        if x in (1, n - 1): continue
        for _ in range(s - 1):
            x = x*x % n
            if x == n - 1: break
        else: return False
    return True
def nxt(m):
    while not mr(m): m += 1
    return m
def prv(m):
    m -= 1
    while not mr(m): m -= 1
    return m
def cv(n, s1, s2):
    lam = n/s1; v = lam*lam*(s2/n - (s1/n)**2); return (v - 1 + lam*math.log(1/lam))/lam
for f in sys.argv[1:]:
    for line in open(f):
        if not line.startswith('A='): continue
        d = dict(re.findall(r'(\w+)=([\d.e+-]+)', line)); A, W, n = int(d['A']), int(d['W']), int(d['n'])
        L, v = float(d['L']), float(d['v']); s1 = n*L; s2 = n*(v*L*L + L*L)   # reconstructed pooled sums
        gaps = [nxt(e) - prv(e) for e in (A + W*i//20 for i in range(1, 20))]
        dc = cv(n + len(gaps), s1 + sum(gaps), s2 + sum(g*g for g in gaps)) - cv(n, s1, s2)
        print('A=%.0e gaps=%d sum=%d max=%d recorded c_V=%s shift=%+.2e' % (A, len(gaps), sum(gaps), max(gaps), d['c_V'], dc), flush=True)
