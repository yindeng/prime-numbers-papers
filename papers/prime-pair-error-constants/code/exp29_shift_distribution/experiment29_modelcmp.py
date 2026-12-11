"""Compare Var_h E(X,h) (Lambda-weighted, primes only) with the singular-series model
   Var_model = S(h) X [ L^2 - 2L + 2 ]                     (diagonal d=0, Sum Λ(n)^2Λ(n+h)^2)
             - S(h) X [ ½L^2 + c_D L + K_D ]               (shift sum over d∉{0,±h}, experiment 9 law with H→X)
             + 2 X [ S3(0,h,2h)(L-1) - S(h)^2 ]            (cusps d=±h)
   using experiment-9 constants for D={0,2},{0,6},{0,10},{0,30} on classes of h with the same small-prime divisibility.
   Gap := Var_obs - Var_model is the shift-averaged 4-point HL error (sum_d E_4(X;h,d)), averaged over the class."""
import sys, numpy as np
from numpy import log
d = np.load(sys.argv[1]); hs, S, edges, cumL = d['h'], d['S'], d['edges'], d['cumL']
Xs = edges[1:]; nb = len(Xs)
consts = {2:(1.32032363,2.68545558,2.93767436), 6:(2.64064726,7.56437990,10.19999140),
          10:(1.76043151,3.08781505,5.20733580), 30:(3.52086302,10.13154846,14.12684547)}
def primes_upto(n):
    s = np.ones(n+1, bool); s[:2] = False
    for i in range(2, int(n**.5)+1):
        if s[i]: s[i*i::i] = False
    return np.nonzero(s)[0]
P = primes_upto(10**6)
small = P[(P>=3)&(P<=50)]
def smallpart(h):
    return tuple(p for p in small if h % p == 0)
sp = [smallpart(int(h)) for h in hs]
classes = {2:(), 6:(3,), 10:(5,), 30:(3,5)}
# S3(0,h,2h)
pp = P[P>=5].astype(float)
S3base = 4*(2/3)/(8/27)*np.prod((1-3/pp)*(1-1/pp)**-3)
def S3(h):
    if h % 3: return 0.0
    v = S3base; m = h
    while m % 2 == 0: m //= 2
    while m % 3 == 0: m //= 3
    for p in P[2:]:
        if p*p > m: break
        if m % p == 0:
            v *= (1-1/p)**-2 / ((1-3/p)*(1-1/p)**-3)
            while m % p == 0: m //= p
    if m > 1: v *= (1-1/m)**-2 / ((1-3/m)*(1-1/m)**-3)
    return v
S3h = np.array([S3(int(h)) for h in hs])
want = np.geomspace(Xs[0], Xs[-1], 14)
sel = sorted(set(int(np.argmin(np.abs(Xs-w))) for w in want))
for dcl, key in classes.items():
    m = np.array([t == key for t in sp])
    SD, cD, KD = consts[dcl]
    print(f"\n=== class D={{0,{dcl}}}: h with small odd prime factors exactly {key}; n={m.sum()}, <S>={S[m].mean():.4f} (S_D={SD:.4f}), <S3>={S3h[m].mean():.3f}")
    print("    X      L     Var_obs/(S X L^2)   model   gap     gap*L^2 (units of S X)   gap*L (units of S X L)")
    for b in sel:
        X = Xs[b]; L = log(X)
        E = cumL[m, b] - S[m]*X
        vobs = ((E-E.mean())**2/S[m]).mean()/(X*L**2)   # S-normalized variance (class mean removed: omitted prime powers give a mean ~ -3 sqrt X)
        vobs_c = (E**2).mean()/(S[m].mean()*X*L**2)
        model = (L**2 - 2*L + 2 - S[m].mean() - 0.5*L**2 - cD*L - KD)/L**2 + (2*(S3h[m].mean()*(L-1) - (S[m]**2).mean()))/(S[m].mean()*L**2)
        gap = vobs - model
        err = np.sqrt(2/m.sum())*vobs
        print(f"{X:9.3g} {L:6.2f}    {vobs:.4f}±{err:.4f}   {model:.4f}  {gap:+.4f}   {gap*L**2:+7.2f}   {gap*L:+6.3f}")
