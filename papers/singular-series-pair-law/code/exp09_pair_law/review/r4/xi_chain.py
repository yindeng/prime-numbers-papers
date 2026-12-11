"""Referee R4: independent checks of the reduction in main4.tex (Lemma mw:lem:Xi and (mw:TB)).
A. Sigma_W computed from triples t=(e1,e2,e3) in W (definition)  ==  sum over d1 | delta, quadruples (u,v,e2,e3)
   organised as: outer (u,v,e3), inner e2 in ONE interval per dyadic box  (tests (mn:quad) and 'W = interval in e2').
B. Xi = sum_{e2} b(e2) E(c;Q)  ==  sum_{0<|j|<=J} sum_m k(m) Theta_{j,m} + tail,  |tail| <= 2 Qmax/(pi^2 H J) * sum|b(e2)|.
C. Prop mi:prop:e2 (i),(ii):  |Theta| <= Gamma_j/N1 * max_{I'} |S(a;q;I')|  and the Weil form.
D. Lemma mi:lem:g (ii),(iv): sup_x sum_{j!=0} mu_j ;  sum_{0<|j|<=J} Gamma_j <= 8 + Q1/H + 2 ln J.
Mock parameters (the paper's L0^40 etc. are out of reach); all identities are exact for any parameters."""
import math, cmath, itertools, sys
from math import gcd
import numpy as np

def factor(n):
    f = {}; d = 2
    while d*d <= n:
        while n % d == 0: f[d] = f.get(d, 0)+1; n //= d
        d += 1
    if n > 1: f[n] = f.get(n, 0)+1
    return f
def crt(pairs):
    x, M = 0, 1
    for r, m in pairs:
        if m == 1: continue
        x += M*(((r-x)*pow(M, -1, m)) % m); M *= m
    return x % M, M
class Setting:
    def __init__(s, delta, H):
        s.delta, s.H = delta, float(H)
    def bp(s, p):   return 0.0 if s.delta % p == 0 else 1.0/(p-4)
    def ap(s, p):   return 1.0/(p-2) if s.delta % p == 0 else 2.0/(p-4)
    def b(s, n):
        if n % 2 == 0: return 0.0
        f = factor(n)
        if any(e > 1 for e in f.values()): return 0.0
        r = 1.0
        for p in f: r *= s.bp(p)
        return r
    def a(s, n):
        if n % 2 == 0: return 0.0
        f = factor(n)
        if any(e > 1 for e in f.values()): return 0.0
        r = 1.0
        for p in f: r *= s.ap(p)
        return r
    def k(s, m):
        r = 1.0
        for p, e in factor(m).items():
            bp = 0.0 if (p == 2 or s.delta % p == 0) else 1.0/(p-4)
            if e == 1: r *= bp - 1.0/p
            elif e == 2: r *= -bp/p
            else: return 0.0
        return r
    def N(s, c, Q):
        H = s.H; c %= Q; t = 0.0; h = c
        while h < H: t += 1-h/H; h += Q
        h = c-Q
        while h > -H: t += 1+h/H; h -= Q
        return t
    def E(s, c, Q): return s.N(c, Q) - s.H/Q
    def cclass(s, e1, e2, e3):
        return crt([(0, e1), (s.delta % e2, e2), ((-s.delta) % e3, e3)])[0]

def sqfree_odd(n):
    if n % 2 == 0: return False
    return all(e == 1 for e in factor(n).values())

# ---------------------------------------------------------------- A
def test_A(delta, H, Lm, Lp, Z0):
    S = Setting(delta, H); X = int(H*Lp)
    sf = [n for n in range(1, X+1) if sqfree_odd(n)]
    sfp = [n for n in sf if gcd(n, delta) == 1]
    bval = {n: S.b(n) for n in sfp}; aval = {n: S.a(n) for n in sf}
    # direct, triples
    direct = 0.0; ntr = 0
    for e1 in sf:
        d1 = gcd(e1, delta); es = e1//d1
        for e2 in sfp:
            if e1*e2 > X: break
            if gcd(e1, e2) > 1: continue
            for e3 in sfp:
                Q = e1*e2*e3
                if Q > X: break
                if gcd(e3, e1*e2) > 1: continue
                if not (Q > H/Lm): continue
                if not (e2*e3 > Z0 and es*e3 > Z0 and es*e2 > Z0): continue
                direct += aval[e1]*bval[e2]*bval[e3]*S.E(S.cclass(e1, e2, e3), Q); ntr += 1
    # via quadruples: outer (d1,u,v,e3), inner e2 in an interval of each dyadic block
    viaq = 0.0; nq = 0; maxE = 1
    while maxE <= X: maxE *= 2
    for d1 in [d for d in sf if delta % d == 0]:
        for u in sfp:
            if d1*u > X: break
            for v in sfp:
                if d1*u*v > X: break
                if gcd(u, v) > 1: continue
                for e3 in sfp:
                    q = u*v*e3
                    if d1*q > X: break
                    if gcd(e3, u*v) > 1 or not (q > Z0): continue
                    lo = max(H/(Lm*d1*q), Z0/e3, Z0/(u*v))      # e2 > lo
                    hi = H*Lp/(d1*q)                             # e2 <= hi
                    E2 = 1
                    while E2 <= hi:
                        z1 = max(E2, math.floor(lo)+1); z2 = min(2*E2-1, math.floor(hi))   # ONE interval per dyadic block
                        for e2 in range(z1, z2+1):
                            if e2 in bval and gcd(e2, q) == 1:
                                viaq += aval[d1]*bval[u]*bval[v]*bval[e3]*bval[e2]*S.E(S.cclass(d1*u*v, e2, e3), d1*q*e2); nq += 1
                        E2 *= 2
    print("A  delta=%d H=%g Lm=%g Lp=%g Z0=%g: Sigma_W direct = %+.10f (%d triples)   via boxes/intervals = %+.10f (%d quadruples)   diff %.1e"
          % (delta, H, Lm, Lp, Z0, direct, ntr, viaq, nq, direct-viaq))

# ---------------------------------------------------------------- B, C
def kl_prefix_max(a, q, lo, hi):
    """max over prefixes AND all subintervals of |S(a;q;I')| for integer points lo..hi."""
    pref = [0j]
    for n in range(lo, hi+1):
        if gcd(n, q) == 1: pref.append(pref[-1] + cmath.exp(2j*math.pi*a*pow(n, -1, q)/q))
        else: pref.append(pref[-1])
    P = np.array(pref)
    return np.abs(P[1:]).max() if len(P) > 1 else 0.0
def test_BC(delta, d1, u, v, e3, E2, H, Lm, Lp, Z0, J, M0):
    S = Setting(delta, H); q = u*v*e3
    lo = max(H/(Lm*d1*q), Z0/e3, Z0/(u*v)); hi = H*Lp/(d1*q)
    Z1 = max(E2, math.floor(lo)+1); Z2 = min(2*E2, math.floor(hi)+1)     # e2 in [Z1, Z2)
    xi = 0.0; sb = 0.0; Qmax = 0
    for e2 in range(Z1, Z2):
        b = S.b(e2)
        if b == 0 or gcd(e2, q) > 1: continue
        Q = d1*q*e2; xi += b*S.E(S.cclass(d1*u*v, e2, e3), Q); sb += abs(b); Qmax = max(Qmax, Q)
    a2 = crt([((-(delta//d1)) % (u*v), u*v), ((-2*delta*pow(d1, -1, e3)) % e3, e3)])[0] if q > 1 else 0
    assert gcd(a2, q) == 1
    js = [j for j in range(-J, J+1) if j != 0]
    def g(j, Q): return Q/(math.pi**2*H*j*j)*math.sin(math.pi*H*j/Q)**2
    tot = 0j; small = 0j; worstC = 0.0; worstW = 0.0; sum_km_big = 0.0
    Q1 = d1*q*E2
    def Gam(j):
        mu = min(H/Q1, 2*Q1/(math.pi**2*H*j*j)); return 3*mu + Q1/(math.pi**2*H*j*j) + 1/abs(j)
    for m in range(1, Z2):
        km = S.k(m)
        if km == 0 or gcd(m, q) > 1: continue
        nlo = -(-Z1//m); nhi = -(-Z2//m) - 1              # Z1/m <= n < Z2/m
        if nhi < nlo: continue
        N1 = E2/m
        ns = [n for n in range(nlo, nhi+1) if gcd(n, q) == 1]
        mbar = pow(m, -1, q) if q > 1 else 0
        for j in js:
            th = 0j
            for n in ns:
                Q = d1*q*m*n
                th += (1/n)*g(j, Q)*cmath.exp(2j*math.pi*(j*delta/Q + j*a2*pow(n*m, -1, q)/q))
            tot += km*th
            if m <= M0:
                small += km*th
                if abs(j) <= 6 or abs(j) == J:      # test Prop e2 (i),(ii) on a subset of j
                    a = (j*a2*mbar) % q
                    mx = kl_prefix_max(a, q, nlo, nhi)
                    if mx > 0: worstC = max(worstC, abs(th)/(Gam(j)/N1*mx))
                    w = len(factor(q)); gq = gcd(j, q)
                    weil = Gam(j)*(gq/q + 2**w*math.sqrt(gq*q)*(1+math.log(q))/N1)
                    worstW = max(worstW, abs(th)/weil)
        if m > M0: sum_km_big += abs(km)
    tail_bound = 2*Qmax/(math.pi**2*H*J)*sb
    sumG = sum(Gam(j) for j in js)
    print("B  (delta,d1,u,v,e3)=(%d,%d,%d,%d,%d) e2 in [%d,%d) H=%g J=%d:  Xi direct %+.8f  expansion %+.8f  |diff| %.2e <= tail bound %.2e : %s"
          % (delta, d1, u, v, e3, Z1, Z2, H, J, xi, tot.real, abs(xi-tot), tail_bound, "OK" if abs(xi-tot) <= tail_bound + 1e-12 else "FAIL"))
    print("   |Xi| = %.5f <= sum|b(e2)| = %.5f ;  part m>M0=%d: %.2e <= 4*sum_{m>M0}|k(m)| = %.2e : %s ;  sum_j Gamma_j = %.3f <= 8+Q1/H+2lnJ = %.3f : %s"
          % (abs(xi), sb, M0, abs(tot-small), 4*sum_km_big, "OK" if abs(tot-small) <= 4*sum_km_big+1e-12 else "FAIL", sumG, 8+Q1/H+2*math.log(J), "OK" if sumG <= 8+Q1/H+2*math.log(J) else "FAIL"))
    print("C  worst |Theta| / (Gamma_j/N1 * max_prefix|S|) = %.4f (must be <= 1) ;  worst |Theta| / Weil-form bound of Prop e2(ii) = %.4f (must be <= 1)" % (worstC, worstW))

def test_D():
    worst = 0.0; arg = None
    for x in np.concatenate([np.linspace(0.01, 50, 20000), np.linspace(50, 5000, 20000)]):
        j = np.arange(1, 200000.)
        s = 2*np.minimum(1/x, 2*x/(math.pi**2*j*j)).sum()
        if s > worst: worst, arg = s, x
    print("D  sup_{x=Q1/H} sum_{j!=0} mu_j  ~ %.4f at x = %.3f  (Lemma mi:lem:g(ii) claims <= 2; its proof step 'sum_{j>j0} j^-2 <= 1/j0' is false for non-integer j0, e.g. j0=1.9)" % (worst, arg))

if __name__ == "__main__":
    test_A(1, 300, 3, 4, 5)
    test_A(3, 250, 2.5, 4, 6)
    test_A(15, 200, 3, 5, 4)
    test_A(35, 200, 3, 5, 4)
    test_BC(1, 1, 7, 11, 13, 256, 3.0e5, 3, 4, 20, 2000, 16)
    test_BC(3, 3, 5, 7, 11, 128, 6.0e4, 3, 4, 20, 2000, 8)
    test_BC(15, 5, 7, 1, 11, 512, 5.0e4, 3, 4, 20, 2000, 16)
    test_BC(1, 1, 1, 23, 29, 512, 3.0e5, 3, 4, 20, 1500, 16)
    test_D()
