"""Exp 124: the two-variable singular series for z^Omega(n) w^Omega(n+h).

For a prime p and n uniform in Z_p, let a = v_p(n), b = v_p(n+h), e = v_p(h).
  e = 0:  P(a=k, b=0) = P(a=0, b=k) = (1-1/p) p^-k (k >= 1),  P(0,0) = 1 - 2/p.
  e >= 1: for k < e, a = b = k with probability (1-1/p) p^-k; on p^e | n the pair
          (a-e, b-e) has the e = 0 law (n = p^e m, n+h = p^e (m + h/p^e)).
Single factor: E_p[z^a] = (1-1/p)/(1-z/p), needs |z| < p.
  S_{z,w}(h) = prod_p E_p[z^a w^b] / (E_p[z^a] E_p[w^b]),
and r_p = 1 - (z-1)(w-1)/p^2 + O(p^-3) for p not dividing h.
"""
import numpy as np


def primes_upto(n):
    s = np.ones(n + 1, bool); s[:2] = False
    for i in range(2, int(n ** .5) + 1):
        if s[i]:
            s[i * i::i] = False
    return np.nonzero(s)[0]


def E0(p, z, w):
    return 1 - 2 / p + (1 - 1 / p) * (z / (p - z) + w / (p - w))


def E1(p, z):
    return (1 - 1 / p) / (1 - z / p)


def local_ratio(p, z, w, h):
    e = 0
    while h % p == 0:
        h //= p; e += 1
    zw = z * w
    joint = sum((1 - 1 / p) * p ** -k * zw ** k for k in range(e)) + (zw / p) ** e * E0(p, z, w)
    return joint / (E1(p, z) * E1(p, w))


_P = None


def singular(z, w, h, P=10 ** 6):
    """S_{z,w}(h); primes up to P exactly, the tail by exp(-(z-1)(w-1) sum_{p>P} p^-2)."""
    global _P
    if _P is None or _P[-1] < P - 100:
        _P = primes_upto(P)
    ps = _P[_P <= P].astype(float)
    z = complex(z); w = complex(w)
    if abs(z) >= 2 or abs(w) >= 2:
        raise ValueError('need |z|, |w| < 2 (p = 2 factor)')
    # vectorised e = 0 part, then fix the primes dividing h
    r = E0(ps, z, w) / (E1(ps, z) * E1(ps, w))
    for i, p in enumerate(ps):
        if p > h:
            break
        if h % int(p) == 0:
            r[i] = local_ratio(int(p), z, w, h)
    tail = 1 / (P * np.log(P))  # sum_{p>P} p^-2 ~ 1/(P log P)
    return complex(np.prod(r) * np.exp(-(z - 1) * (w - 1) * tail))


if __name__ == '__main__':
    # self-checks: w = 1 gives 1 exactly; symmetry; brute-force local law at p = 3, h = 9
    for h in (1, 2, 6, 30):
        assert abs(singular(0.7 + 0.3j, 1, h) - 1) < 1e-12
        assert abs(singular(0.4, 1.3, h) - singular(1.3, 0.4, h)) < 1e-12
    p, h, z, w = 3, 9, 0.6 + 0.2j, 1.4
    M = p ** 12
    n = np.arange(1, M + 1)

    def v(x):
        c = np.zeros_like(x)
        while True:
            m = (x % p == 0)
            if not m.any():
                return c
            c[m] += 1; x = np.where(m, x // p, x)
    a, b = v(n.copy()), v(n + h)
    joint = np.mean(z ** a.astype(float) * w ** b.astype(float))
    single = np.mean(z ** a.astype(float)) * np.mean(w ** a.astype(float))
    print('local law check', joint / single, local_ratio(p, z, w, h))
    for h in (1, 2, 6, 30):
        print(h, [np.round(singular(z, w, h), 5) for z, w in [(0.5, 0.5), (1.5, 1.5), (0.5, 1.5), (-1, -1), (1j, 1j), (1j, -1j)]])
