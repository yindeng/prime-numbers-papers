import sys, numpy as np
from numpy import log
from scipy import stats, integrate
binf, N, H, BLOG = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
nh = H//2; bl = 2 << BLOG  # integers per block
raw = np.fromfile(binf, dtype=np.uint8)
nbtot = (len(raw) - 8*nh)//(4*nh)
C = raw[:4*nh*nbtot].view(np.uint32).reshape(nh, nbtot).astype(np.float64)
w0 = raw[4*nh*nbtot:].view(np.float64)
nb = C.shape[1]
hs = 2*np.arange(1, nh+1)
# singular series
def primes_upto(n):
    s = np.ones(n+1, bool); s[:2] = False
    for i in range(2, int(n**.5)+1):
        if s[i]: s[i*i::i] = False
    return np.nonzero(s)[0]
P = primes_upto(10**6); C2 = np.prod(1 - 1/(P[1:]-1.0)**2)
def S(h):
    v = 2*C2; m = h
    while m % 2 == 0: m //= 2
    for p in P[1:]:
        if p*p > m: break
        if m % p == 0:
            v *= (p-1)/(p-2)
            while m % p == 0: m //= p
    if m > 1: v *= (m-1)/(m-2)
    return v
Sh = np.array([S(int(h)) for h in hs])
# block edges
edges = np.minimum(np.arange(nb+1)*bl, N).astype(np.float64); edges[0] = 3
mid = 0.5*(edges[:-1]+edges[1:])
# Lambda-weighted: weight ln(p) ln(p+h) ~ ln(mid)^2 within block (h << block)
W = log(mid)**2                       # per block
# correction for ln(mid+h): ln(mid)ln(mid+h); negligible but include
def wsum(hidx):  # weighted pair sum per h: cumulative over blocks
    return None
           # Lambda-weighted sum up to block edge
cumC = np.cumsum(C, axis=1)
# unweighted main term per block: S(h) * int dt/(ln t ln(t+h)) -- use midpoint rule with fine subdivision
def Fblock(h):
    out = np.empty(nb)
    for b in range(nb):
        a, c = edges[b], edges[b+1]
        t = np.geomspace(a, c, 4001) if b == 0 else np.linspace(a, c, 65); y = 1/(log(t)*log(t+h))
        out[b] = np.trapezoid(y, t)
    return out
# F depends weakly on h; compute on a grid of h and interpolate in log h
hg = np.unique(np.concatenate([np.geomspace(2, H, 60).astype(int), [2, H]]))
Fg = np.array([Fblock(float(h)) for h in hg])      # (len(hg), nb)
Fb = np.empty((nh, nb))
for b in range(nb): Fb[:, b] = np.interp(log(hs), log(hg), Fg[:, b])
cumF = np.cumsum(Fb, axis=1)
width = (edges[1:]-edges[:-1])
L2 = C * (width[None,:]/Fb)       # mean weight ln p ln(p+h) over pairs in block = width / int dt/(ln t ln(t+h))
L2[:,0] = w0
cumL = np.cumsum(L2, axis=1)

def report(X):
    """X: array over blocks of prefix N values to report at"""
    print("    X      lnX   piX~   | unweighted: meanR  VarR  VarR/E  VarR/(S liX) | Lambda: meanE_L/sqrtX  Var E_L/(S X ln^3 X)  Var E_L/(S X ln^2 X)  skew kurt KSp")
    for b in X:
        x = edges[b+1]; lx = log(x)
        li = x/lx*(1+1/lx+2/lx**2+6/lx**3)
        R = cumC[:, b] - Sh*cumF[:, b]
        EL = cumL[:, b] - Sh*(x - hs)          # Lambda-weighted error vs S(h)(X-h)
        E = Sh*cumF[:, b]
        # bins of S for Var/(S ...): use S<1.33 subset and all
        m = Sh < 1.33
        vR = R[m].var(); vE = EL[m].var()
        z = (EL - EL.mean())/EL.std()
        print(f"{x:9.3g} {lx:6.2f} {li:9.4g} | {R.mean():+8.0f} {vR:11.0f} {vR/E[m].mean():.4f} {vR/(Sh[m]*li).mean():.5f} | {EL.mean()/x**.5:+8.3f}  {vE/(Sh[m].mean()*x*lx**3):.5f}  {vE/(Sh[m].mean()*x*lx**2):.4f}  {stats.skew(EL):+.3f} {stats.kurtosis(EL):+.3f} {stats.kstest(z,'norm').pvalue:.2f}")
    return
pts = [b for b in range(nb) if edges[b+1] in set(np.minimum(np.arange(nb+1)*bl, N))]
# choose ~10 log-spaced report points
want = np.geomspace(edges[1], N, 12)
sel = sorted(set(int(np.argmin(np.abs(edges[1:]-w))) for w in want))
report(sel)
np.savez(binf.replace('.bin','_cum.npz'), h=hs, S=Sh, edges=edges, cumC=cumC, cumL=cumL, cumF=cumF)
