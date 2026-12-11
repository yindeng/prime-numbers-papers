"""Check identity (**) of the blueprint in the reduced setting (odd primes, shift delta), truncated prime set."""
import itertools, math, sys
import numpy as np
def run(delta, PR, H):
    def loc(p):
        if delta % p: return p*(p-4)/(p-2)**2, 2/(p-4), 1/(p-4)
        return p*(p-2)/(p-1)**2, 1/(p-2), 0.0
    P = int(np.prod(PR)); hs = np.arange(-int(math.ceil(H))-1, int(math.ceil(H))+2); w = np.clip(1-np.abs(hs)/H, 0, None)
    def g(p, h):
        G,a,b = loc(p); return G*(1 + a*(h%p==0) + b*((h-delta)%p==0) + b*((h+delta)%p==0)) if delta%p else G*(1+a*(h%p==0))
    # sanity against nu_p definition (pattern {0,delta} in the reduced variable <-> {0,2delta}: same residues mod odd p)
    for p in PR:
        for c in range(p):
            nu = len({0, delta%p, c%p, (c+delta)%p}); nd = len({0, delta%p})
            assert abs((1-nu/p)/(1-nd/p)**2 - g(p, np.array([c]))[0]) < 1e-12, (p, c)
    s = np.ones(len(hs)); M = {x: np.ones(len(hs)) for x in (0, delta, -delta)}
    for p in PR:
        s *= g(p, hs)
        for x in M:
            gx = float(g(p, np.array([x]))[0]); M[x] *= np.where((hs-x)%p==0, gx, (p-gx)/(p-1))
    rho = s - 1 - sum(M[x]-1 for x in M)
    lhs = float(np.sum(w*rho))
    def N(c, Q): return float(np.sum(w[(hs-c)%Q==0]))
    def E(c, Q): return N(c, Q) - H/Q
    C = np.prod([loc(p)[0] for p in PR]); rhs = 0.0
    def phi(n): return int(np.prod([p-1 for p in PR if n%p==0] or [1]))
    def divs(n):
        ps = [p for p in PR if n%p==0]
        for r in range(len(ps)+1):
            for sub in itertools.combinations(ps, r): yield int(np.prod(sub or (1,))), (-1)**r
    for assign in itertools.product((0,1,2,3), repeat=len(PR)):
        if any(a in (2,3) and delta%p==0 for p,a in zip(PR,assign)): continue
        e = [1,1,1,1]; wt = 1.0
        for p,a in zip(PR,assign):
            e[a] *= p
            if a==1: wt *= loc(p)[1]
            if a in (2,3): wt *= loc(p)[2]
        e1,e2,e3 = e[1],e[2],e[3]; Q = e1*e2*e3
        if Q == 1: continue
        # c: 0 mod e1, delta mod e2, -delta mod e3
        c = next(x for x in range(Q) if x%e1==0 and (x-delta)%e2==0 and (x+delta)%e3==0)
        e1d = math.gcd(e1, delta**6); e1s = e1//e1d
        A0 = sum(m*E(0, e1*f) for f,m in divs(e2*e3))/phi(e2*e3)
        Ap = sum(m*E(delta, e1d*e2*f) for f,m in divs(e1s*e3))/phi(e1s*e3)
        Am = sum(m*E(-delta, e1d*e3*f) for f,m in divs(e1s*e2))/phi(e1s*e2)
        rhs += wt*(E(c,Q) - A0 - Ap - Am)
    return lhs, C*rhs + 2*(1-C)*E(0,1)
for delta, PR, H in [(1,[3,5,7,11],37.5),(1,[3,5,7,11,13],400),(3,[3,5,7,11],50),(5,[3,5,7,11,13],123.5),(15,[3,5,7,11],1000)]:
    a,b = run(delta, PR, H); print("delta=%2d primes<=%d H=%-6s  sum w rho = %+.12f   (**) = %+.12f   diff %.1e" % (delta, PR[-1], H, a, b, a-b))
