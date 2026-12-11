"""Exp 702 (post hoc, not registered): share of l || h cases (class e = -1, squarefree N = 24n - 1) in which the classes
above 2 and 3 are both l-th powers, by n-range, against the naive limit 1/l^2. Form arithmetic copied from exp 701's
cls701.py (unchanged functions norm, eg, compose, power, prime_form, leg).
usage: share702.py DUMP [DUMP ...]   (dump lines "n h p5 p7 ..." from exp 699's pc699 or exp 701's pc701)"""
import sys, collections
def norm(f, N):
    a, b, c = f
    while True:
        if not (-a < b <= a):
            r = b % (2 * a)
            if r > a: r -= 2 * a
            b = r; c = (b * b + N) // (4 * a)
        if a > c or (a == c and b < 0): a, b, c = c, -b, a; continue
        return (a, b, c)
def eg(x, y):
    r0, r1, s0, s1, t0, t1 = x, y, 1, 0, 0, 1
    while r1: q = r0 // r1; r0, r1, s0, s1, t0, t1 = r1, r0 - q * r1, s1, s0 - q * s1, t1, t0 - q * t1
    return r0, s0, t0
def compose(f, g, N):
    a1, b1, c1 = f; a2, b2, c2 = g
    if a1 > a2: a1, b1, c1, a2, b2, c2 = a2, b2, c2, a1, b1, c1
    s = (b1 + b2) // 2; n = b2 - s
    d, u, v = eg(a2, a1)
    if d == 1: A = -u * n; d1 = 1
    elif s % d == 0: A = -u * n; d1 = d; a1 //= d1; a2 //= d1; s //= d1
    else:
        d1, u1, v1 = eg(s, d)
        if d1 > 1: a1 //= d1; a2 //= d1; s //= d1; d //= d1
        l = -u1 * (u * (c1 % d) + v * (c2 % d)) % d
        A = -u * (n // d) + l * (a1 // d)
    A %= a1; A1 = a1 - A
    if A1 < A: A = -A1
    b3 = b2 + 2 * a2 * A; a3 = a1 * a2
    return norm((a3, b3, (b3 * b3 + N) // (4 * a3)), N)
def power(f, e, N):
    r = None
    while e:
        if e & 1: r = f if r is None else compose(r, f, N)
        e >>= 1
        if e: f = compose(f, f, N)
    return r
def prime_form(p, N):
    for b in range(-p + 1, p + 1):
        if (b * b + N) % (4 * p) == 0: return norm((p, b, (b * b + N) // (4 * p)), N)
def leg(a, l):
    a %= l; return 0 if a == 0 else (1 if pow(a, (l - 1) // 2, l) == 1 else -1)
edges = [2e5, 5e5, 1e6, 2e6, 6e6, 8e6]
C = collections.Counter()
for path in sys.argv[1:]:
    for line in open(path):
        r = list(map(int, line.split())); n, h = r[0], r[1]; N = 24 * n - 1
        b = next(k for k in range(len(edges) - 1) if edges[k] < n <= edges[k + 1]) if edges[0] < n <= edges[-1] else None
        if b is None: continue
        for l in (5, 7, 13):
            if leg(1 - 24 * n, l) != -1 or h % l or h % (l * l) == 0: continue
            I = (1, 1, (1 + N) // 4)
            k = power(prime_form(2, N), h // l, N) == I and power(prime_form(3, N), h // l, N) == I
            C[(l, b, k)] += 1
print("# share of l || h cases (e = -1, squarefree) with both classes above 2, 3 l-th powers; naive limit 1/l^2")
for l in (5, 7, 13):
    print(f"l = {l} (1/l^2 = {1/l**2:.4f}): " + "; ".join(f"n in ({edges[b]:.0e}, {edges[b+1]:.0e}]: {C[(l,b,True)]/(C[(l,b,True)]+C[(l,b,False)]):.4f} of {C[(l,b,True)]+C[(l,b,False)]}" for b in range(len(edges) - 1) if C[(l, b, True)] + C[(l, b, False)]))
