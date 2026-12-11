"""Small-scale checks of easy.tex: Lemma weights, Lemma bars, (C1), (C2)(a),(b),(ez:C2explicit),
(C3)(i),(ii),(iii) explicit forms, and the decomposition (ez:final)/(ez:Err).  Exact rationals for E, A; floats for majorants."""
import sys, math
from fractions import Fraction as Fr
from core import *

def lam(p): return Fr(p, abs(p-4))
def pi_(p): return Fr(p, p-1)

def run(delta, y, H, Lm, Lp, Z0, tag=""):
    P = odd_primes_upto(y)
    loc = {p: local_paper(p, delta) for p in P}
    C = Fr(1)
    for p in P: C *= loc[p][0]
    fac = lambda n: factor_in(n, P)
    def prod(n, f):
        r = Fr(1)
        for p in fac(n): r *= f(p)
        return r
    a_ = lambda e: prod(e, lambda p: loc[p][1]); b_ = lambda e: prod(e, lambda p: loc[p][2])
    Wk = lambda k, n: prod(n, lambda p: k*lam(p))
    Fk = lambda k, n: prod(n, lambda p: k*lam(p)*pi_(p))
    psi = lambda n: prod(n, pi_)
    Ecache = {}
    def Ec(x, n):
        k = (x % n, n)
        if k not in Ecache: Ecache[k] = E(x % n, n, H)
        return Ecache[k]
    # weights (i),(iv)
    for p in P:
        G, a, b = loc[p]
        assert p*abs(a) <= 2*lam(p) <= 10 and p*abs(b) <= lam(p) <= 5
        assert lam(p) <= 1 + Fr(20, p) and pi_(p) <= 1 + Fr(2, p)
    assert abs(C) <= 3 and abs(1 - C) <= 4 and C != 0
    T = []
    byQ = {}
    for (e1, e2, e3) in triples(P, delta):
        Q = e1*e2*e3
        al = a_(e1)*b_(e2)*b_(e3)
        e1d = gcd(e1, delta); e1s = e1//e1d
        c, _ = crt([(0, e1), (delta % e2, e2), (-delta % e3, e3)])
        dat = {'0': (e1, e2*e3, 0), '+': (e1d*e2, e1s*e3, delta), '-': (e1d*e3, e1s*e2, -delta)}
        A = {}; Ab = {}
        for k, (n, r, x) in dat.items():
            fs = divisors_sqfree(fac(r)); ph = phi_sqfree(r, P)
            A[k] = sum(mu_sqfree(f, P)*Ec(x, n*f) for f in fs)/ph
            Ab[k] = A[k] + H/Q
            # Lemma bars (i)
            assert abs(A[k]) <= Fr(2**len(fac(r)), ph) and abs(A[k]) <= Q/(4*H)
            assert Ab[k] >= 0
            if r > 1:
                if k == '0':
                    assert Ab[k] <= H/Q*psi(r)
                    if e1 >= H: assert Ab[k] == 0
                else:
                    assert Ab[k] <= (2+delta)*H/Q*psi(r)
                    if n >= H + delta: assert Ab[k] == 0
        EcQ = Ec(c, Q)
        assert abs(EcQ) <= Q/(4*H)
        assert Q*abs(al) <= Wk(2, e1)*Wk(1, e2)*Wk(1, e3)
        B = EcQ - A['0'] - A['+'] - A['-']
        T.append(dict(e=(e1, e2, e3), Q=Q, al=al, c=c, E=EcQ, A=A, Ab=Ab, B=B, r={k: dat[k][1] for k in dat}, e1s=e1s, e1d=e1d))
        byQ.setdefault(Q, Fr(0)); byQ[Q] += abs(al)
    # weights (iii) first sum
    for Q, sA in byQ.items(): assert sA <= Wk(4, Q)/Q
    Evals = sorted(byQ)
    # direct R via (**) (already validated in test_star) 
    Rstar = 2*(1 - C)*Ec(0, 1) + C*sum(t['al']*t['B'] for t in T if t['Q'] > 1)
    # ---- C1
    S1 = sum(abs(t['al'])*(abs(t['E']) + sum(abs(v) for v in t['A'].values())) for t in T if 1 < t['Q'] <= H/Lm)
    S1b = sum(Wk(4, Q) for Q in Evals if 1 < Q <= H/Lm)/H
    assert S1 <= S1b
    # ---- C2
    big = [t for t in T if t['Q'] > H*Lp]
    S2 = abs(sum(t['al']*t['B'] for t in big))
    S2abs = sum(abs(t['al'])*(abs(t['E']) + sum(abs(v) for v in t['A'].values())) for t in big)
    worst_b = 0
    for t in big:
        ones = [k for k in '0+-' if t['r'][k] == 1]
        assert len(ones) <= 1
        mixed = not ones
        NcQ = t['E'] + H/t['Q']
        if ones:
            k = ones[0]
            assert t['E'] == t['A'][k]
            others = [j for j in '0+-' if j != k]
            assert t['B'] == 2*H/t['Q'] - sum(t['Ab'][j] for j in others)
        else:
            assert all((x - t['c']) % t['Q'] for x in (0, delta, -delta))
        lhs = abs(t['B'] - (NcQ if mixed else 0)); rhs = (7 + 2*delta)*H/t['Q']*psi(t['Q'])
        assert lhs <= rhs
        worst_b = max(worst_b, float(lhs/rhs))
    term1 = (7 + 2*delta)*H*sum(Fk(4, Q)/Fr(Q)**2 for Q in Evals if Q > H*Lp)
    # G1, G2 over ALL odd primes (not only <= y)
    def oddpf(n):
        n = abs(n); out = []; 
        while n % 2 == 0: n //= 2
        d = 3
        while d*d <= n:
            if n % d == 0:
                out.append(d)
                while n % d == 0: n //= d
            d += 2
        if n > 1: out.append(n)
        return out
    G1 = lambda n: math.prod(1 + 2*float(lam(p)) for p in oddpf(n))
    G2 = lambda n: math.prod(1 + float(lam(p)) for p in oddpf(n))
    Hi = int(math.ceil(H)) - 1 if H == int(H) else int(H)
    hs = [h for h in range(-Hi, Hi+1) if h not in (0, delta, -delta) and abs(h) < H]
    trip = sum(G1(h)*G2(h-delta)*G2(h+delta) for h in hs)
    term2 = trip/float(H*Lp)
    assert float(S2) <= float(term1) + term2
    hold = (sum(G1(h)**2 for h in hs))**.5*(sum(G2(h-delta)**4 for h in hs))**.25*(sum(G2(h+delta)**4 for h in hs))**.25
    assert trip <= hold*(1+1e-12)
    # ---- C3
    mid = [t for t in T if H/Lm < t['Q'] <= H*Lp]
    I = {k: [t for t in mid if t['r'][k] <= Z0] for k in '0+-'}
    Wr = [t for t in mid if all(t['r'][k] > Z0 for k in '0+-')]
    ids = {k: {t['e'] for t in I[k]} for k in '0+-'}
    overlap = len(ids['0'] & ids['+']) + len(ids['0'] & ids['-']) + len(ids['+'] & ids['-'])
    hyp = delta*Z0*Z0*Lm <= H
    if hyp: assert overlap == 0
    assert len(mid) == len(ids['0'] | ids['+'] | ids['-']) + len(Wr)
    bd_ii = 2*delta*Lm*Z0/H*sum(Fk(8, Q)/Q for Q in Evals if Q <= H*Lp)
    sums_ii = {}
    for k in '0+-':
        sums_ii[k] = sum(abs(t['al'])*sum(abs(t['A'][j]) for j in '0+-' if j != k) for t in I[k])
        if hyp or True: assert sums_ii[k] <= bd_ii, (k, float(sums_ii[k]), float(bd_ii))
    cdel = math.prod((p-1)/(p-2) for p in oddpf(delta))
    assert 1 <= cdel <= 2**len(oddpf(delta)) <= delta
    sW = sum(abs(t['al'])*sum(abs(v) for v in t['A'].values()) for t in Wr)
    bd_iii = float(sum(Wk(2, e)/e for e in Evals if e <= H*Lp))*float(sum(Fk(4, r)/Fr(r)**2 for r in Evals if r > Z0)) \
           + 2*cdel*float(sum(Wk(1, e)/e for e in Evals if e <= H*Lp))*float(sum(Fk(6, m)/Fr(m)**2 for m in Evals if m > Z0))
    assert float(sW) <= bd_iii
    # ---- final decomposition
    main = C*(sum(t['al']*(t['E'] - t['A'][k]) for k in '0+-' for t in I[k]) + sum(t['al']*t['E'] for t in Wr))
    Err = 2*(1 - C)*Ec(0, 1) + C*(sum(t['al']*t['B'] for t in T if 1 < t['Q'] <= H/Lm) + sum(t['al']*t['B'] for t in big)
          - sum(t['al']*sum(t['A'][j] for j in '0+-' if j != k) for k in '0+-' for t in I[k])
          - sum(t['al']*sum(t['A'].values()) for t in Wr))
    ident = (main + Err == Rstar)
    if hyp: assert ident
    Errb = 2/float(H) + 3*(float(S1b) + float(term1) + term2 + 3*float(bd_ii) + bd_iii)
    assert abs(float(Err)) <= Errb
    print(f"{tag} delta={delta} y={y} H={float(H):.4g} Lm={Lm} Lp={Lp} Z0={Z0} hyp={hyp} |T|={len(T)} overlap={overlap} ident={ident}\n"
          f"   C={float(C):+.4f}  R={float(Rstar):+.5f} main={float(main):+.5f} Err={float(Err):+.5f} (explicit bound {Errb:.3g})\n"
          f"   C1: S1={float(S1):.4g} <= {float(S1b):.4g}\n"
          f"   C2: |sum|={float(S2):.4g} <= {float(term1):.4g}+{term2:.4g}; termwise-abs sum={float(S2abs):.4g}; worst (b) ratio={worst_b:.3f}; #big={len(big)}\n"
          f"   C3: (ii) sums={[round(float(v),5) for v in sums_ii.values()]} <= {float(bd_ii):.4g}; W-sum={float(sW):.4g} <= {bd_iii:.4g}; sizes I0,I+,I-,W={[len(I[k]) for k in '0+-']+[len(Wr)]}")

if __name__ == "__main__":
    run(1, 19, Fr(300), 3, 4, 4)
    run(1, 19, Fr(1000, 3), 3, 4, 4)
    run(2, 19, Fr(601, 2), 2, 3, 5)
    run(3, 19, Fr(300), 2, 5, 4)
    run(15, 23, Fr(300), 2, 3, 3)
    run(15, 23, Fr(15), 1, 1, 1, tag="[H=delta edge]")
    run(1, 13, Fr(40), 2, 2, 5, tag="[hypothesis violated]")
    run(1, 23, Fr(2000), 5, 8, 6)
