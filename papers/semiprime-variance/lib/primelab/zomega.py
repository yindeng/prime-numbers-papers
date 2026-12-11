"""Two-dial singular series for z^Omega(n) w^Omega(n+h) and its size-shift 1/log x correction.

Moved from exp124 (`sing124.py`: E0, E1, local_ratio, singular; `corr124.py`: c_corr, corrected). Logic unchanged;
only the imports changed (primes from primelab.sieve).

For a prime p and n uniform in Z_p, a = v_p(n), b = v_p(n+h), e = v_p(h):
  e = 0: P(a=k, b=0) = P(a=0, b=k) = (1-1/p) p^-k (k >= 1), P(0,0) = 1 - 2/p;
  e >= 1: a = b = k < e with probability (1-1/p) p^-k; on p^e | n, (a-e, b-e) has the e = 0 law.
  S_{z,w}(h) = prod_p E_p[z^a w^b] / (E_p[z^a] E_p[w^b]);  r_p = 1 - (z-1)(w-1)/(p-1)^2 for p not dividing h.
Size shift: R = S (1 + c/L), c = -sum_p log p [(z-1) z d_z log r_p + (w-1) w d_w log r_p], L = log x.
"""
import numpy as np
from .sieve import primes_upto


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


def c_corr(z, w, h, P=10 ** 6, eps=1e-6):
    z, w = complex(z), complex(w)
    tot = 0
    for p in primes_upto(P):
        p = int(p)
        r = lambda zz, ww: local_ratio(p, zz, ww, h) if (h % p == 0) else 1 - (zz - 1) * (ww - 1) / (p - 1) ** 2
        # d log r = dr / r (2026-10-28 fix: differencing np.log jumped by 2 pi i where r is real negative)
        r0 = r(z, w)
        dz = (r(z + eps, w) - r(z - eps, w)) / (2 * eps * r0)
        dw = (r(z, w + eps) - r(z, w - eps)) / (2 * eps * r0)
        tot -= np.log(p) * ((z - 1) * z * dz + (w - 1) * w * dw)
    return tot


_PR = {}


def _primes(P):
    if P not in _PR:
        _PR[P] = primes_upto(P).astype(np.int64)
    return _PR[P]


def corrected(z, w, h, L, P=10 ** 5, eps=1e-6):
    """S_{z,w}(h) * (1 + c/L), computed as S + (S c)/L with S c = sum_p D_p prod_{q != p} r_q,
    which stays analytic where some r_p vanishes (e.g. r_2 at z = w = 0, h odd)."""
    z, w = complex(z), complex(w)
    ps = _primes(P)

    def r(zz, ww):
        out = 1 - (zz - 1) * (ww - 1) / (ps - 1.0) ** 2
        for i, p in enumerate(ps):
            if p > h:
                break
            if h % p == 0:
                out[i] = local_ratio(int(p), zz, ww, h)
        return out
    r0 = r(z, w)
    drz = (r(z + eps, w) - r(z - eps, w)) / (2 * eps)
    drw = (r(z, w + eps) - r(z, w - eps)) / (2 * eps)
    D = -np.log(ps) * ((z - 1) * z * drz + (w - 1) * w * drw)
    pre = np.concatenate([[1], np.cumprod(r0)[:-1]])
    suf = np.concatenate([np.cumprod(r0[::-1])[::-1][1:], [1]])
    tail = singular(z, w, h) / np.prod(r0) if abs(np.prod(r0)) > 1e-300 else 1.0  # primes > P
    Sc = np.sum(D * pre * suf) * tail
    return singular(z, w, h) + Sc / L
