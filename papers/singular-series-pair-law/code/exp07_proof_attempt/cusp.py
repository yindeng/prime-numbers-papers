"""Cusp polynomials: 2 Res_{s=0} Z_{h0}(s) H^s / (s(s+1)) as a polynomial in L = ln H.

Z_{h0}(s) = zeta(s) prod_p L_p(s),   L_p(s) = 1 + (g_p - 1)(p^{1-s} - 1)/(p - 1),   g_p = gamma_p(h0)
          = zeta(s) zeta(1+s)^m E(s),  m = |D n (D+h0)|.
Everything is done with truncated power series in s; the product over primes is taken exactly for
p <= P1 and from the large-p expansion beyond.
"""
import numpy as np, sympy as sp
from functools import lru_cache
from mpmath import mp, mpf, zeta, stieltjes, taylor, gammainc, log, factorial

mp.dps = 30
J = 8                      # series order kept
P1 = 10**8


@lru_cache(None)
def primes_upto(n):
    s = np.ones(n + 1, dtype=bool); s[:2] = False
    for i in range(2, int(n**0.5) + 1):
        if s[i]:
            s[i * i::i] = False
    return np.nonzero(s)[0].astype(np.int64)


def nu(p, S):
    return len({x % p for x in S})


def gamma_p(p, D, h0):
    k = len(D)
    E = list(D) + [d + h0 for d in D]
    return (1 - mpf(nu(p, E)) / p) / (1 - mpf(nu(p, D)) / p) ** 2


def mult(D, h0):
    return len(set(D) & {d + h0 for d in D})


# ---- truncated series helpers (lists of mpf, index = power of s) ----
def smul(a, b):
    c = [mpf(0)] * (J + 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b[: J + 1 - i]):
                c[i + j] += x * y
    return c


def spow(a, n):
    r = [mpf(1)] + [mpf(0)] * J
    for _ in range(n):
        r = smul(r, a)
    return r


def sexp(a):               # a[0] may be nonzero
    r = [mpf(1)] + [mpf(0)] * J
    term = [mpf(1)] + [mpf(0)] * J
    b = [mpf(0)] + list(a[1:])
    for n in range(1, J + 1):
        term = [x / n for x in smul(term, b)]
        r = [x + y for x, y in zip(r, term)]
    return [x * mp.e ** a[0] for x in r]


def np_log_series(c):
    """log of series with array coefficients c[j] (shape (J+1, n)), c[0] != 0."""
    c0 = c[0]
    b = c / c0                       # b[0] = 1
    out = np.zeros_like(c)
    out[0] = np.log(c0)
    # log(1+y): l_n = b_n - (1/n) sum_{j=1}^{n-1} j l_j b_{n-j}
    for n in range(1, J + 1):
        acc = b[n].copy()
        for j in range(1, n):
            acc -= (j / n) * out[j] * b[n - j]
        out[n] = acc
    return out


@lru_cache(None)
def tail_coeffs(k, m):
    """Large-p expansion of l_p(s) = log L_p(s) + m log(1 - p^{-1-s}) as sum c[n,i] x^n u^i (x=1/p, u=p^-s)."""
    x, u = sp.symbols("x u")
    g = (1 - (2 * k - m) * x) / (1 - k * x) ** 2
    Lp = 1 + (g - 1) * (u / x - 1) / (1 / x - 1)
    ell = sp.log(Lp) + m * sp.log(1 - x * u)
    ser = sp.expand(sp.series(ell, x, 0, 5).removeO())
    poly = sp.Poly(ser, x, u)
    return {(int(n), int(i)): sp.Rational(c) for (n, i), c in poly.terms()}


def logE_series(D, h0):
    """Taylor coefficients of log E(s) (and the list of primes with g_p = 0)."""
    k, m = len(D), mult(D, h0)
    ps = primes_upto(P1)
    tot = [mpf(0)] * (J + 1)
    zeros = []
    # small primes exactly, in mpmath
    small = [int(p) for p in ps if p < 128]
    for p in small:
        g = gamma_p(p, D, h0)
        lp = log(mpf(p))
        u = [(-lp) ** j / factorial(j) for j in range(J + 1)]          # p^{-s}
        if g == 0:
            zeros.append(p)
            # L_p(s)/s = (1-u)/s * p/(p-1)
            ser = [-(u[j + 1]) * p / (p - 1) for j in range(J)] + [mpf(0)]
        else:
            ser = [(g - 1) * (p * u[j]) / (p - 1) for j in range(J + 1)]
            ser[0] += 1 - (g - 1) / (p - 1)
        lg = mp_log(ser)
        fac = mp_log([1 - u[0] / p] + [-u[j] / p for j in range(1, J + 1)])
        tot = [a + b + m * c for a, b, c in zip(tot, lg, fac)]
    # large primes in numpy
    p = ps[ps >= 128].astype(np.float64)
    lp = np.log(p)
    g = (1 - (2 * k - m) / p) / (1 - k / p) ** 2
    u = np.empty((J + 1, p.size)); u[0] = 1.0
    for j in range(1, J + 1):
        u[j] = u[j - 1] * (-lp) / j
    ser = (g - 1) * p / (p - 1) * u
    ser[0] += 1 - (g - 1) / (p - 1)
    lg = np_log_series(ser)
    f = -u / p; f[0] += 1.0
    lf = np_log_series(f)
    big = (lg + m * lf)
    for j in range(J + 1):
        tot[j] += mpf(float(np.sum(np.sort(big[j]))))   # sorted sum for accuracy
    # tail p > P1 from the expansion:  sum_p (ln p)^j p^-n  ~  Gamma(j,(n-1) ln P1)/(n-1)^j
    LP = log(mpf(P1))
    for (n, i), c in tail_coeffs(k, m).items():
        cc = mpf(c.p) / c.q
        for j in range(J + 1):
            if i == 0 and j > 0:
                continue
            w = (mpf(-i) ** j / factorial(j)) if j > 0 else mpf(1)
            tot[j] += cc * w * gammainc(j, (n - 1) * LP) / mpf(n - 1) ** j
    return tot, zeros


def mp_log(a):
    a0 = a[0]
    b = [x / a0 for x in a]
    out = [log(a0)] + [mpf(0)] * J
    for n in range(1, J + 1):
        acc = b[n]
        for j in range(1, n):
            acc -= mpf(j) / n * out[j] * b[n - j]
        out[n] = acc
    return out


@lru_cache(None)
def cusp_poly(D, h0):
    """Coefficients a_j with 2 Res_{s=0} Z_{h0}(s) H^s/(s(s+1)) = sum_j a_j L^j,  L = ln H."""
    m = mult(D, h0)
    lE, zeros = logE_series(D, h0)
    order = m - len(zeros)                   # pole order of zeta(1+s)^m E(s) at 0
    E = sexp(lE)                              # E(s)/s^{len(zeros)} analytic part
    zs = [mpf(x) for x in taylor(zeta, 0, J)]
    st = [mpf(1)] + [(-1) ** n * stieltjes(n) / factorial(n) for n in range(J)]   # s zeta(1+s)
    inv = [mpf(-1) ** n for n in range(J + 1)]                                        # 1/(1+s)
    A = smul(smul(zs, spow(st, m)), smul(E, inv))      # A(s);  integrand = A(s) e^{Ls} / s^{order+1}
    if order < 0:
        return [mpf(0)]
    # residue = coefficient of s^order in A(s) e^{Ls} = sum_j A[order-j] L^j / j!
    return [2 * A[order - j] / factorial(j) for j in range(order + 1)]


def cusp_value(D, h0, H):
    L = log(mpf(H))
    return sum(a * L**j for j, a in enumerate(cusp_poly(tuple(D), h0)))


def all_polys(D):
    D = tuple(D)
    return {h0: cusp_poly(D, h0) for h0 in sorted({a - b for a in D for b in D})}


def total_poly(D):
    """F_doc(H) ~ sum_j b_j L^j (sum of the cusp polynomials)."""
    ps = all_polys(D)
    n = max(len(v) for v in ps.values())
    return [sum(v[j] for v in ps.values() if j < len(v)) for j in range(n)]


def singular(D):
    """S(D) by direct product with tail."""
    k = len(D)
    ps = primes_upto(P1)
    tot = mpf(0)
    for p in [int(q) for q in ps if q < 128]:
        tot += log(1 - mpf(nu(p, D)) / p) - k * log(1 - mpf(1) / p)
    p = ps[ps >= 128].astype(np.float64)
    tot += mpf(float(np.sum(np.log1p(-k / p) - k * np.log1p(-1 / p))))
    LP = log(mpf(P1))
    # log(1-kx) - k log(1-x) = -(k^2-k)/2 x^2 - (k^3-k)/3 x^3 ...
    tot += -mpf(k * k - k) / 2 * gammainc(0, LP) - mpf(k**3 - k) / 3 * gammainc(0, 2 * LP)
    return mp.e ** tot


# ---- disk cache -------------------------------------------------------------
import json, os
_CACHE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "cusp_cache.json")


def polys(D):
    """{h0: [a_0, a_1, ...]} and S(D), cached on disk."""
    D = tuple(D)
    db = json.load(open(_CACHE)) if os.path.exists(_CACHE) else {}
    key = ",".join(map(str, D))
    if key not in db:
        ap = all_polys(D)
        db = json.load(open(_CACHE)) if os.path.exists(_CACHE) else {}
        db[key] = {"S": mp.nstr(singular(D), 25), "polys": {str(h): [mp.nstr(x, 25) for x in p] for h, p in ap.items()}}
        json.dump(db, open(_CACHE, "w"), indent=1)
    e = db[key]
    return mpf(e["S"]), {int(h): [mpf(x) for x in p] for h, p in e["polys"].items()}
