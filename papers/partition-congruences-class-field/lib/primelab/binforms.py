"""Binary quadratic forms of negative discriminant -N (N = 3 mod 4 or as used: b odd, b^2 - 4ac = -N): reduction,
composition (Cohen, A Course in Computational Algebraic Number Theory, Alg. 5.4.7), powers, the reduced prime form above
a split prime, and the Legendre symbol. Moved unchanged from exp 701 `cls701.py` (copy in exp 702 `share702.py`).

Forms are tuples (a, b, c); the identity of discriminant -N (N = 3 mod 4) is (1, 1, (1 + N) // 4).
"""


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


def _primes(n):
    s = bytearray([1]) * (n + 1); s[0:2] = b'\x00\x00'
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]: s[i * i::i] = bytearray(len(s[i * i::i]))
    return [i for i in range(n + 1) if s[i]]


def split_rank(N, h, l, pmax=400):
    """For l | h = h(-N): (r, s), r = the l-rank of Cl, s = the rank of the image of the classes above 2 and 3 in
    S/S^l (S = the l-Sylow subgroup). Exp 701's rule: some unramified Z/l-extension has 2 and 3 split completely iff
    s < r. S is the closure of the l-parts f^m (m = h / l^v) of prime forms of norm < pmax; returns None if they do
    not generate S. Wraps the method of exp 701 `posthoc701b.py` (same steps) as a function; 2 and 3 must split."""
    I = (1, 1, (1 + N) // 4)
    v = 0; m = h
    while m % l == 0: m //= l; v += 1
    S = {I}
    for p in _primes(pmax):
        f = prime_form(p, N)
        if f is None: continue
        g = power(f, m, N); new = set()
        for x in list(S):
            y = compose(x, g, N)
            while y not in S and y not in new: new.add(y); y = compose(y, g, N)
        S |= new
        if len(S) == l ** v: break
    if len(S) != l ** v: return None
    Sl = {power(x, l, N) for x in S}
    rk = 0; q = len(S) // len(Sl)
    while q > 1: q //= l; rk += 1
    x2 = power(prime_form(2, N), m, N); x3 = power(prime_form(3, N), m, N)
    if x2 in Sl:
        s = 0 if x3 in Sl else 1
    else:
        inside = x3 in Sl or any(compose(power(x2, k, N), y, N) == x3 for k in range(1, l) for y in Sl)
        s = 1 if inside else 2
    return rk, s
