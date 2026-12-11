"""Exp 124 (post hoc): size-shift correction to the two-dial prediction.
Conditioning on v_p(n)=a, v_p(n+h)=b leaves cofactors of size x/p^a, x/p^b, whose
Selberg-Delange weight is (1 - (z-1) a log p / L)(1 - (w-1) b log p / L) to first order. Then
  R = S_{z,w}(h) (1 + c/L),  c = -sum_p log p [ (z-1) z d_z log r_p + (w-1) w d_w log r_p ].
"""
import numpy as np
from sing124 import local_ratio, primes_upto


def c_corr(z, w, h, P=10 ** 6, eps=1e-6):
    z, w = complex(z), complex(w)
    tot = 0
    for p in primes_upto(P):
        p = int(p)
        lr = lambda zz, ww: np.log(local_ratio(p, zz, ww, h)) if (h % p == 0) else np.log(1 - (zz - 1) * (ww - 1) / (p - 1) ** 2)
        dz = (lr(z + eps, w) - lr(z - eps, w)) / (2 * eps)
        dw = (lr(z, w + eps) - lr(z, w - eps)) / (2 * eps)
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
    from sing124 import singular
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
