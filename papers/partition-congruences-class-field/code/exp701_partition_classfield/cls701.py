"""Exp 701: split p(n) mod l zeros by whether the classes of the primes above 2 and 3 in Q(sqrt(-N)) are l-th powers.
usage: cls701.py DUMP   (DUMP lines "n h p5 p7 p11 p13" from ./pc701 N0 N1 dump)
For l || h(-N) (l-part cyclic of order l) the class g is an l-th power iff g^(h/l) = 1. Forms: (a, b, c), b^2 - 4ac = -N."""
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
def compose(f, g, N):   # Cohen, A Course in Computational Algebraic Number Theory, Alg. 5.4.7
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
if __name__ == "__main__":
    L = (5, 7, 11, 13); C = collections.Counter(); exc = []
    for line in open(sys.argv[1]):
        r = list(map(int, line.split())); n, h = r[0], r[1]; N = 24 * n - 1
        for i, l in enumerate(L):
            e = leg(1 - 24 * n, l)
            if e == 0: continue
            z = r[2 + i] == 0
            if h % l: C[(l, e, 'l!|h', z)] += 1; continue
            if h % (l * l) == 0: C[(l, e, 'l^2|h', z)] += 1; continue
            I = (1, 1, (1 + N) // 4)
            k = power(prime_form(2, N), h // l, N) == I and power(prime_form(3, N), h // l, N) == I
            cell = 'l||h, 2,3 split' if k else 'l||h, other'
            C[(l, e, cell, z)] += 1
            if k and e == -1 and not z and l != 11: exc.append((l, n, h, r[2 + i]))
    print(f"# cls701 on {sys.argv[1].split('/')[-1]}: Z = l * share of p(n) = 0 mod l; '2,3 split' = classes of the primes above 2 and 3 are l-th powers")
    for l in L:
        for e in (-1, 1):
            for cell in ('l||h, 2,3 split', 'l||h, other', 'l^2|h', 'l!|h'):
                z = C[(l, e, cell, True)]; t = z + C[(l, e, cell, False)]
                if t: s = z / t; print(f"l={l:2d} e={e:+d} {cell:16s} count {t:8d} zeros {z:8d} Z {l*s:.4f} se {l*(s*(1-s)/t)**0.5:.4f}")
    print(f"# exceptions (l = 5, 7, 13, e = -1, 2,3 split, p(n) != 0): {len(exc)}")
    for x in exc[:50]: print("EXC", *x)
