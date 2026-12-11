"""(1) S_1 of (C1) with y = infinity-equivalent (y >= H/Lm), larger H, floats.
   (2) growth of the majorant sums of Lemma ez:lem:major and of the triple sum in (C2)."""
import math, sys
import numpy as np

def S1_scan(H, delta, Lms=(1, 2, 4, 8, 16)):
    X = int(H)                       # Q <= H/Lm <= H
    # smallest odd prime factor sieve
    spf = np.zeros(X+1, dtype=np.int64)
    for p in range(3, X+1, 2):
        if spf[p] == 0:
            spf[p::p][spf[p::p] == 0] = p
    def pf(n):
        out = []
        while n > 1:
            p = int(spf[n]); 
            if p == 0 or (n // p) % p == 0: return None
            out.append(p); n //= p
        return out
    def w(h): return max(0.0, 1 - abs(h)/H)
    def N(x, n):
        k0 = math.floor((-H - x)/n); k1 = math.ceil((H - x)/n)
        return math.fsum(w(x + k*n) for k in range(k0, k1+1))
    E0 = [0.0]*(X+1); Ed = [0.0]*(X+1)
    for n in range(1, X+1):
        E0[n] = N(0, n) - H/n; Ed[n] = N(delta, n) - H/n
    acc = {L: 0.0 for L in Lms}; maj = {L: 0.0 for L in Lms}
    for Q in range(3, X+1, 2):
        P = pf(Q)
        if P is None: continue
        W4 = 1.0
        for p in P: W4 *= 4*p/abs(p-4)
        SQ = 0.0
        opts = [(1,) if delta % p == 0 else (1, 2, 3) for p in P]
        # enumerate assignments
        def rec(i, e, al):
            nonlocal SQ
            if i == len(P):
                e1, e2, e3 = e[1], e[2], e[3]
                e1d = math.gcd(e1, delta); e1s = e1//e1d
                # c via CRT
                c = 0; m = 1
                for r, n in ((0, e1), (delta, e2), (-delta, e3)):
                    if n > 1:
                        t = ((r - c)*pow(m, -1, n)) % n; c += m*t; m *= n
                Ec = N(c, Q) - H/Q
                tot = abs(Ec)
                for n_, r_, tab in ((e1, e2*e3, E0), (e1d*e2, e1s*e3, Ed), (e1d*e3, e1s*e2, Ed)):
                    rp = [p for p in P if r_ % p == 0]
                    s = 0.0; ph = 1
                    for p in rp: ph *= p-1
                    for mask in range(1 << len(rp)):
                        f = 1; sg = 1
                        for j, p in enumerate(rp):
                            if mask >> j & 1: f *= p; sg = -sg
                        s += sg*tab[n_*f]
                    tot += abs(s/ph)
                SQ += abs(al)*tot
                return
            p = P[i]
            for o in opts[i]:
                e2_ = list(e); e2_[o] *= p
                coef = (1/(p-2)) if delta % p == 0 else ((2/(p-4)) if o == 1 else (1/(p-4)))
                rec(i+1, e2_, al*coef)
        rec(0, [1, 1, 1, 1], 1.0)
        for L in Lms:
            if Q <= H/L: acc[L] += SQ; maj[L] += W4/H
    L0 = math.log(H)
    for L in Lms:
        print(f"  H={H} delta={delta} Lm={L:2d}: S1={acc[L]:.4f}  majorant (1/H)sum W4={maj[L]:.3f}  S1*Lm/L0^3={acc[L]*L/L0**3:.5f}  maj*Lm/L0^3={maj[L]*L/L0**3:.4f}")

def growth(X, delta=1):
    # multiplicative majorants by sieve over odd primes
    lamv = lambda p: p/abs(p-4)
    W4 = np.ones(X+1); G1 = np.ones(X+1); G2 = np.ones(X+1); F8 = np.ones(X+1)
    comp = np.zeros(X+1, dtype=bool)
    for p in range(3, X+1, 2):
        if not comp[p]:
            comp[p*p::p] = True if p*p <= X else False
            l = lamv(p)
            W4[p::p] *= 4*l; G1[p::p] *= 1+2*l; G2[p::p] *= 1+l; F8[p::p] *= 8*l*p/(p-1)
    for x in [10**k for k in range(2, int(round(math.log10(X)))+1)]:
        L = math.log(3*x); n = np.arange(1, x+1)
        s4 = W4[1:x+1].sum(); g1 = (G1[1:x+1]**2).sum(); g2 = (G2[1:x+1]**4).sum(); f8 = (F8[1:x+1]/n).sum()
        h = np.arange(delta+1, x-delta)          # h>delta, |h|<x ; symmetric part doubled approx
        trip = 2*(G1[h]*G2[h-delta]*G2[h+delta]).sum()
        l0 = math.log(x)
        print(f"  x={x:>8d}: sumW4/(x L^3)={s4/(x*L**3):.4f}  sumG1^2/(x L^8)={g1/(x*L**8):.3e}  sumG2^4/(x L^15)={g2/(x*L**15):.3e}  "
              f"sumF8/n/L^8={f8/L**8:.3e} | triple/(x lnx^4)={trip/(x*l0**4):.4f}  triple/(x lnx^11.5)={trip/(x*l0**11.5):.3e}")

if __name__ == "__main__":
    print("(C1) with all primes (y>=H):")
    for H in (300.0, 1000.0, 3000.5):
        S1_scan(H, 1)
    S1_scan(1000.0, 15)
    print("growth of majorants (should be bounded in x):")
    growth(10**6, 1)
    growth(10**6, 15)
