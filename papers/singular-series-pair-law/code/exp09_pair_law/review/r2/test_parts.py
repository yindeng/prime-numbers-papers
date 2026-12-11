"""Separate exact checks of (rs:sexp), (rs:Mexp), (rs:meanone), (rs:m0),(rs:m1), (rs:ws),(rs:wM), (rs:classavg) individually."""
from fractions import Fraction as Fr
from core import *

def run(delta, y, H):
    P = odd_primes_upto(y)
    g = lambda p, h: g_from_def(p, h, delta)
    gb = lambda p, x: (p - g(p, x))/(p-1)
    loc = {p: local_paper(p, delta) for p in P}
    C = Fr(1)
    for p in P: C *= loc[p][0]
    Es = divisors_sqfree(P)
    def m_def(e, x):
        r = Fr(1)
        for p in P: r *= (g(p, x) - gb(p, x)) if e % p == 0 else gb(p, x)
        return r
    def m0_formula(e):
        r = C
        for p in P:
            G, a, b = loc[p]; bt = b/(p-1)
            r *= (a - 2*bt) if e % p == 0 else (1 + 2*bt)
        return r
    def m1_formula(e):
        r = C
        for p in P:
            G, a, b = loc[p]; at = a/(p-1); bt = b/(p-1)
            if delta % p == 0: r *= a if e % p == 0 else 1
            else: r *= (b - at - bt) if e % p == 0 else (1 + at + bt)
        return r
    for e in Es:
        assert m_def(e, 0) == m0_formula(e) and m_def(e, delta) == m1_formula(e) == m_def(e, -delta)
    assert sum(m_def(e, 0)/e for e in Es) == 1 and sum(m_def(e, delta)/e for e in Es) == 1
    def al(t):
        r = Fr(1)
        for p in factor_in(t[0], P): r *= loc[p][1]
        for p in factor_in(t[1]*t[2], P): r *= loc[p][2]
        return r
    T = list(triples(P, delta))
    assert C*sum(al(t)/(t[0]*t[1]*t[2]) for t in T) == 1
    # pointwise expansions
    for h in range(-40, 41):
        s = Fr(1)
        for p in P: s *= g(p, h)
        assert s == C*sum(al(t) for t in T if h % t[0] == 0 and (h-delta) % t[1] == 0 and (h+delta) % t[2] == 0)
        for x in (0, delta, -delta):
            M = Fr(1)
            for p in P: M *= g(p, x) if (h-x) % p == 0 else gb(p, x)
            assert M == sum(m_def(e, x) for e in Es if (h-x) % e == 0)
    # (rs:classavg) individually
    def A(n, r, x):
        return sum(mu_sqfree(f, P)*E(x % (n*f), n*f, H) for f in divisors_sqfree(factor_in(r, P)))/phi_sqfree(r, P)
    S0 = Sp = Sm = Fr(0)
    for t in T:
        e1, e2, e3 = t; d = gcd(e1, delta); s_ = e1//d
        S0 += al(t)*A(e1, e2*e3, 0); Sp += al(t)*A(d*e2, s_*e3, delta); Sm += al(t)*A(d*e3, s_*e2, -delta)
    assert sum(m_def(e, 0)*E(0, e, H) for e in Es) == C*S0
    assert sum(m_def(e, delta)*E(delta % e, e, H) for e in Es) == C*Sp
    assert sum(m_def(e, delta)*E(-delta % e, e, H) for e in Es) == C*Sm
    return True

ok = all(run(d, y, H) for d in (1, 2, 3, 15, 35) for y in (5, 7, 11) for H in (Fr(7, 2), Fr(20), Fr(101, 3)))
print("all part-identities exact:", ok)
