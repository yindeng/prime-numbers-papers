"""lib selmer66: moved unchanged from exp724 sel724.py (2026-12-06, exp725); only this docstring and the imports are new.
2-isogeny Selmer bound for quadratic twists of the curve 66a (LMFDB 66.2.a.a), in the model y^2 = x(x^2 + 13x - 32).
sbound(D, fac=None): s = dim Sel^phi + dim Sel^phihat - 2 for y^2 = x(x^2 + 13Dx - 32D^2), an upper bound for the rank
of the twist by D (fac: the prime factors of |D| if known). Local conditions: real place by sign; odd p | D other than
3, 11 by an exact rule mod p (loc_odd); p = 2, 3, 11 by a finite p-adic search (loc_solv)."""
import itertools, math
from sympy import factorint
from sympy.ntheory import sqrt_mod
def is_sq_Qp(x, p):
    # x nonzero integer: is it a square in Q_p?
    if x == 0: return True
    v = 0
    while x % p == 0: x //= p; v += 1
    if v % 2: return False
    if p == 2: return x % 8 == 1
    return pow(x % p, (p - 1) // 2, p) == 1
def loc_solv(d, A, B, p, K=None):
    # d u^4 + A u^2 v^2 + (B/d) v^4 = w^2 solvable in Q_p (u, v not both 0)
    e = B // d
    if K is None: K = 6 if p > 2 else 9
    M = p ** K
    rng = range(M) if M <= 4096 else None
    # search primitive (u, v) mod p^K; accept if RHS is square in Q_p with valuation < K - 3 (stable)
    pts = [(1, v) for v in range(min(M, 3000))] + [(u, 1) for u in range(0, min(M, 3000), p)]
    for u, v in pts:
        r = d * u ** 4 + A * u * u * v * v + e * v ** 4
        if r == 0: return True
        x = r; vv = 0
        while x % p == 0: x //= p; vv += 1
        if vv <= K - (4 if p == 2 else 2) and is_sq_Qp(r, p): return True
    return False
def real_solv(d, A, B):
    e = B // d
    if d > 0: return True
    # d<0: need some t=u/v with d t^4 + A t^2 + e >= 0 ... check e>0 or discriminant
    if e > 0: return True
    disc = A * A - 4 * d * e
    return disc >= 0 and A > 0  # max of d s^2 + A s + e over s>=0 positive
def leg(x, p): x %= p; return 0 if x == 0 else (1 if pow(x, (p - 1) // 2, p) == 1 else -1)
def loc_odd(d, A, B, p):
    e = B // d
    if d % p:
        return leg(d, p) == 1 or leg(e // (p * p), p) == 1
    dp, ap, ep = d // p, A // p, e // p
    disc = (ap * ap - 4 * dp * ep) % p
    if disc == 0 or leg(disc, p) != 1: return False
    s = sqrt_mod(disc, p); inv = pow(2 * dp, -1, p)
    return any(leg((-ap + t) * inv, p) == 1 for t in (s, -s))
def sel_dim(A, B, ps, smallbad):
    cnt = 0
    for sgn in (1, -1):
        for k in range(len(ps) + 1):
            for c in itertools.combinations(ps, k):
                d = sgn * math.prod(c)
                if B % d or not real_solv(d, A, B): continue
                ok = True
                for p in ps:
                    if p in smallbad: ok = loc_solv(d, A, B, p)
                    else: ok = loc_odd(d, A, B, p)
                    if not ok: break
                if ok: cnt += 1
    return int(math.log2(cnt))
def sbound(D, fac=None):
    fac = fac or list(factorint(abs(D)).keys())
    ps = sorted(set(fac) | {2, 3, 11})
    small = {2, 3, 11}
    A, B = 13 * D, -32 * D * D
    return sel_dim(A, B, ps, small) + sel_dim(-2 * A, A * A - 4 * B, ps, small) - 2
