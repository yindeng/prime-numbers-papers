"""Exp 724: zeros of alpha(n) mod 11 (Ramanujan's f(q)) by the 2-isogeny Selmer bound s(N) of E_{-N}, the twist of
66a (y^2 = x(x^2 + 13x - 32)) by -N, N = 24n - 1 (see pred724.txt).
s(N) = dim Sel^phi + dim Sel^phihat - 2 for y^2 = x(x^2 + 13Dx - 32D^2), D = -N, and its 2-isogenous curve.
Local conditions: real place; odd p | D (p != 3, 11) by an exact rule mod p (loc_odd); p = 2, 3, 11 by a p-adic search.
usage: python3 sel724.py ALPHA11_BIN NMIN NMAX SAMPLES SEED
Samples n uniformly in [NMIN, NMAX] (with replacement) until SAMPLES squarefree N with (-N|11) = -1 are found; prints
counts and alpha = 0 counts by (s, omega(N))."""
import itertools, math, sys, os, random
import numpy as np
from sympy import factorint
from sympy.ntheory import sqrt_mod
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'lib'))
import primelab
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
def main():
    a = np.fromfile(sys.argv[1], np.uint8); n0, n1, M, seed = int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
    print(primelab.provenance_line())
    print('# sample', n0, n1, M, seed)
    rng = random.Random(seed); out = {}
    done = 0
    while done < M:
        n = rng.randint(n0, n1); N = 24 * n - 1
        if N % 11 == 0 or pow(-N % 11, 5, 11) != 10: continue
        f = factorint(N)
        if max(f.values()) > 1: continue
        s = sbound(-N, list(f)); w = len(f)
        k = (s, w); z = out.setdefault(k, [0, 0]); z[0] += 1; z[1] += int(a[n]) == 0; done += 1
    print('# s omega count zeros Z')
    for k in sorted(out): print(k[0], k[1], out[k][0], out[k][1], f'{11*out[k][1]/out[k][0]:.3f}')
    
if __name__ == '__main__':
    main()
