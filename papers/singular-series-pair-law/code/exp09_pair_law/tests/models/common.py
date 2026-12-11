"""Common helpers for the tests of models.tex (Section "The cusp models and the reduction ...").

Objects (D = {0,d}, d even):
  nu_p(S)        number of residue classes mod p occupied by S
  gamma_p(h)     (1 - nu_p(D u (D+h))/p) / (1 - nu_p(D)/p)^2
  s_D(h)         prod_p gamma_p(h)                         (h not in {0,+-d})
  M^D_x(h)       prod_p ( gamma_p(x) if p | h-x else (p-gamma_p(x))/(p-1) )
"""
from fractions import Fraction as Fr
from functools import lru_cache
import numpy as np
import mpmath as mp

mp.mp.dps = 30


@lru_cache(None)
def primes_upto(n):
    n = int(n)
    s = np.ones(n + 1, dtype=bool)
    s[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = False
    return np.nonzero(s)[0].astype(np.int64)


def nu(p, S):
    return len({x % p for x in S})


def gamma_nu(p, d, h):
    """gamma_p(h) from the definition (exact rational)."""
    D = [0, d]
    E = D + [h, h + d]
    return (1 - Fr(nu(p, E), p)) / (1 - Fr(nu(p, D), p)) ** 2


def gamma_formula(p, d, h):
    """gamma_p(h) from Lemma md:lem:local (i)-(iii)."""
    if p == 2:
        return Fr(2) if h % 2 == 0 else Fr(0)
    if d % p == 0:
        return Fr(p, p - 1) if h % p == 0 else Fr(p * (p - 2), (p - 1) ** 2)
    if h % p == 0:
        return Fr(p, p - 2)
    if (h - d) % p == 0 or (h + d) % p == 0:
        return Fr(p * (p - 3), (p - 2) ** 2)
    return Fr(p * (p - 4), (p - 2) ** 2)


def g_reduced(p, delta, h):
    """g_p(h) of setup.tex, eqs. (rs:local), (rs:gp): odd p, shift delta."""
    assert p % 2 == 1
    if delta % p:
        G, a, b = Fr(p * (p - 4), (p - 2) ** 2), Fr(2, p - 4), Fr(1, p - 4)
    else:
        G, a, b = Fr(p * (p - 2), (p - 1) ** 2), Fr(1, p - 2), Fr(0)
    return G * (1 + a * (h % p == 0) + b * (((h - delta) % p == 0) + ((h + delta) % p == 0)))


def gcusp(p, d, x):
    """gamma_p(x) for a cusp x in {0, d, -d} as a float (closed form of Lemma md:lem:local)."""
    return float(gamma_formula(p, d, x))


def m_of(x):
    return 2 if x == 0 else 1


# ---------------------------------------------------------------------------------------------
# constants
# ---------------------------------------------------------------------------------------------
P1 = 10 ** 8          # Euler products/sums are taken exactly over p <= P1, the tail by an integral


def _E1(z):
    return mp.e1(z)


@lru_cache(None)
def C2():
    """twin prime constant prod_{p>=3} (1 - 1/(p-1)^2)."""
    q = primes_upto(P1)[1:].astype(np.float64)
    lg = mp.mpf(float(np.sum(np.log1p(-1.0 / (q - 1) ** 2))))
    lg += -_E1(mp.log(P1))            # sum_{p>P1} -1/p^2 ~ -int dt/(t^2 ln t)
    return mp.e ** lg


def oddprimes_dividing(d):
    return [int(p) for p in primes_upto(max(3, abs(d))) if p > 2 and d % p == 0]


def singular_pair(d):
    S = 2 * C2()
    for p in oddprimes_dividing(d):
        S *= mp.mpf(p - 1) / (p - 2)
    return S


@lru_cache(None)
def Pi_d(d):
    """prod_{p>=5, p !| d} (1 - 1/(p-2)^2)."""
    q = primes_upto(P1).astype(np.int64)
    q = q[(q >= 5) & (d % q != 0)].astype(np.float64)
    lg = mp.mpf(float(np.sum(np.log1p(-1.0 / (q - 2) ** 2)))) - _E1(mp.log(P1))
    return mp.e ** lg


@lru_cache(None)
def lam_d(d):
    """sum_{p>=5, p !| d} ln p / ((p-1)(p-3))."""
    q = primes_upto(P1).astype(np.int64)
    q = q[(q >= 5) & (d % q != 0)].astype(np.float64)
    return mp.mpf(float(np.sum(np.log(q) / ((q - 1) * (q - 3))))) + 1 / mp.mpf(P1)   # int dt/t^2


def e1_d(d):
    ps = [2] + oddprimes_dividing(d)
    return sum(mp.log(p) / (p - 1) for p in ps)


@lru_cache(None)
def f_d(d):
    """sum_{p|d} (p+2) ln^2 p / (2(p-1)^2) + 3 sum_{p !| d} ln^2 p/(p-1)^2."""
    ps = [2] + oddprimes_dividing(d)
    a = sum((p + 2) * mp.log(p) ** 2 / (2 * mp.mpf(p - 1) ** 2) for p in ps)
    q = primes_upto(P1).astype(np.int64)
    q = q[d % q != 0].astype(np.float64)
    b = mp.mpf(float(np.sum(np.log(q) ** 2 / (q - 1) ** 2)))
    b += (mp.log(P1) + 1) / P1        # int_P^oo ln t / t^2 dt
    return a + 3 * b


def closed_forms(d):
    """Coefficients of Proposition md:prop:poly.

    Returns dict with S, and (c, K) such that -S*Q(L) = [L^2/2] + c L + K for Q_0, Q_d, Q_D."""
    g = mp.euler
    g1 = mp.stieltjes(1)
    l2p = mp.log(2 * mp.pi)
    z2 = mp.diff(mp.zeta, 0, 2)
    S = singular_pair(d)
    e1 = e1_d(d)
    f = f_d(d)
    xs = [l2p, 2 * g, -1, e1]
    e2 = sum(xs[i] * xs[j] for i in range(4) for j in range(i + 1, 4))
    c0 = 2 * g + l2p - 1 + e1
    K0 = 1 - z2 + g * g - 2 * g1 - f + e1 * e1 / 2 + e2
    Pi = Pi_d(d)
    if d % 3:
        c1, K1 = mp.mpf(0), S * Pi * mp.log(3)
    else:
        c1, K1 = S * Pi, S * Pi * (g + l2p - 1 + lam_d(d))
    return dict(S=S, c0=c0, K0=K0, c1=c1, K1=K1, cD=c0 + 2 * c1, KD=K0 + 2 * K1, Pi=Pi)


def Q_cusp(d, x, L):
    """Q_x(L) from the closed forms."""
    cf = closed_forms(d)
    if x == 0:
        return -(L * L / 2 + cf["c0"] * L + cf["K0"]) / cf["S"]
    return -(cf["c1"] * L + cf["K1"]) / cf["S"]


# ---------------------------------------------------------------------------------------------
# the model values a_x(n) = M^D_x(x+n), 1 <= n <= N, by a sieve (double precision)
# ---------------------------------------------------------------------------------------------
def model_values(d, x, N):
    """array A[0..N] with A[n] = M^D_x(x+n) (A[0] is meaningless).

    M = prod_{p|n} g_p * prod_{p !| n} gbar_p over ALL primes; primes p > N never divide n <= N and
    contribute the tail prod_{p>N} gbar_p, which is computed over N < p <= P1 and by an integral beyond."""
    N = int(N)
    ps = primes_upto(P1)
    m = m_of(x)
    logs = np.zeros(N + 1)
    alive = np.ones(N + 1, dtype=bool)
    const = 0.0
    small = ps[ps <= N]
    for p in small:
        p = int(p)
        g = gcusp(p, d, x)
        gb = (p - g) / (p - 1)
        if gb == 0.0:                       # model vanishes unless p | n
            mask = np.ones(N + 1, dtype=bool); mask[::p] = False
            alive[mask] = False
            logs[::p] += np.log(g)
        elif g == 0.0:                      # model vanishes if p | n
            alive[::p] = False
            const += np.log(gb)
        else:
            const += np.log(gb)
            logs[::p] += np.log(g) - np.log(gb)
    q = ps[ps > N].astype(np.float64)
    if x == 0:
        gq = q / (q - 2)
    else:
        gq = q * (q - 3) / (q - 2) ** 2
    # primes dividing d beyond N: none as long as N >= d
    assert N >= abs(d)
    tail = float(np.sum(np.log1p(-(gq - 1) / (q - 1)))) - m * float(mp.e1(mp.log(P1)))
    A = np.exp(logs + const + tail)
    A[~alive] = 0.0
    A[0] = np.nan
    return A


def model_values_bruteforce(d, x, n, y=10 ** 5):
    """M^D_x(x+n) truncated at primes <= y, straight from the definition (float)."""
    val = 1.0
    for p in primes_upto(y):
        p = int(p)
        g = float(gamma_nu(p, d, x))
        val *= g if n % p == 0 else (p - g) / (p - 1)
    return val


def T_direct(A, x, H):
    """T_x(H) = sum_{|h|<H, h != x} w_H(h) (M^D_x(h) - 1), with A = model_values(d, x, N), N >= H+|x|."""
    N = len(A) - 1
    n = np.arange(1, N + 1, dtype=np.float64)
    b = A[1:] - 1.0
    wp = np.maximum(0.0, 1.0 - np.abs(x + n) / H)
    wm = np.maximum(0.0, 1.0 - np.abs(x - n) / H)
    assert N >= H + abs(x) - 1
    return float(np.sum((wp + wm) * b))
