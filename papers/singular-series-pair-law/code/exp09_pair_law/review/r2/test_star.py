"""Brute-force check of local factors, Prop rs:prop:exp, Lemma rs:lem:m, identity (**), Lemma rs:lem:avg.
Exact rationals.  Usage: python3 test_star.py"""
import sys
from fractions import Fraction as Fr
from core import *

def run(delta, y, H, verbose=False):
    P = odd_primes_upto(y)
    # --- (a) local factors: definition vs (rs:local)/(rs:gp)
    for p in P:
        G, a, b = local_paper(p, delta)
        for h in range(-2*p, 2*p+1):
            gp = G*(1 + a*(h % p == 0) + b*((h-delta) % p == 0) + b*((h+delta) % p == 0))
            assert gp == g_from_def(p, h, delta), (p, h, delta)
        assert sum(g_from_def(p, c, delta) for c in range(p)) == p
    g = lambda p, h: g_from_def(p, h, delta)
    gbar = lambda p, x: (p - g(p, x)) / (p - 1)
    def s(h):
        r = Fr(1)
        for p in P: r *= g(p, h)
        return r
    def M(x, h):
        r = Fr(1)
        for p in P: r *= g(p, x) if (h - x) % p == 0 else gbar(p, x)
        return r
    Delta = [0, delta, -delta]
    # --- direct R^{(y)}(H)
    Hc = int(H) + 2
    R_direct = Fr(0)
    for h in range(-Hc, Hc+1):
        wh = w(h, H)
        if wh == 0: continue
        R_direct += wh * (s(h) - 1 - sum(M(x, h) - 1 for x in Delta))
    # --- RHS of (**)
    C = Fr(1); 
    loc = {p: local_paper(p, delta) for p in P}
    for p in P: C *= loc[p][0]
    def a_(e):
        r = Fr(1)
        for p in factor_in(e, P): r *= loc[p][1]
        return r
    def b_(e):
        r = Fr(1)
        for p in factor_in(e, P): r *= loc[p][2]
        return r
    E01 = E(0, 1, H)
    th = H - (H.numerator // H.denominator)
    assert E01 == th*(1-th)/H
    total = Fr(0)
    Ecache = {}
    def Ec(x, n):
        k = (x % n, n)
        if k not in Ecache: Ecache[k] = E(x % n, n, H)
        return Ecache[k]
    nT = 0
    for (e1, e2, e3) in triples(P, delta):
        Q = e1*e2*e3
        if Q == 1: continue
        nT += 1
        alpha = a_(e1)*b_(e2)*b_(e3)
        e1d = gcd(e1, delta); e1s = e1 // e1d
        c, _ = crt([(0, e1), (delta % e2, e2), (-delta % e3, e3)])
        data = {'0': (e1, e2*e3, 0), '+': (e1d*e2, e1s*e3, delta), '-': (e1d*e3, e1s*e2, -delta)}
        A = {}
        for k, (n, r, x) in data.items():
            assert n*r == Q and gcd(n, r) == 1
            fs = divisors_sqfree(factor_in(r, P))
            A[k] = sum(mu_sqfree(f, P)*Ec(x, n*f) for f in fs) / phi_sqfree(r, P)
            # Lemma avg (ii): mean of E(c';Q) over classes c'=x mod n, (c'-x, r)=1
            if Q <= 2000:
                cls = [cp for cp in range(Q) if (cp - x) % n == 0 and gcd(cp - x, r) == 1]
                assert len(cls) == phi_sqfree(r, P)
                assert sum(Ec(cp, Q) for cp in cls) / len(cls) == A[k], (e1, e2, e3, k)
                assert (c in cls)
                # (iv): x = c mod Q iff r = 1
                assert ((x - c) % Q == 0) == (r == 1)
                if r == 1: assert A[k] == Ec(c, Q)
        total += alpha*(Ec(c, Q) - A['0'] - A['+'] - A['-'])
    R_star = 2*(1 - C)*E01 + C*total
    ok = (R_direct == R_star)
    if verbose or not ok:
        print(f"delta={delta} y={y} H={H} |T|-1={nT}  R_direct={float(R_direct):+.12f}  R_star={float(R_star):+.12f}  exact_equal={ok}")
    return ok

if __name__ == "__main__":
    allok = True
    Hs = [Fr(1), Fr(3, 2), Fr(7, 3), Fr(5), Fr(43, 4), Fr(37, 2), Fr(100, 3), Fr(60), Fr(2001, 17)]
    for delta in (1, 2, 3, 15, 5, 21, 35, 105):
        for y in (3, 5, 7, 11, 13):
            for H in Hs:
                allok &= run(delta, y, H, verbose=(y == 13 and H in (Fr(43, 4), Fr(60))))
    print("ALL (**) CHECKS EXACT:", allok)
