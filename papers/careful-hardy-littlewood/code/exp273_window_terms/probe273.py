"""Exp 273 probe: inside the q = 3 window (t near +2m/3, 3 | m), per class and per
rho = r - r0 (r0 = the leftover at the window centre, see below), compare the mean exact
weight w with the averaged local factor E(rho) and with exp 271's theory E(class, r)."""
import math, sys
from collections import defaultdict
A = (math.pi**2/6)*1.2020569031595942/(math.pi**6/945)
def fac(v):
    v=abs(v); out=set(); d=2
    while d*d<=v:
        while v%d==0: out.add(d); v//=d
        d+=1
    if v>1: out.add(v)
    return out
def g(p): return (p-1)**2/(p*p-p+1)
def Eclass(c,r):
    if c==0: return 0.0 if r==0 else A/(7/6)*math.prod(g(p) for p in fac(r) if p!=3)
    if c==1: return 0.0 if r==0 else A/1.75*math.prod(g(p) for p in fac(r) if p>=5)
    v=2*r-1; return A/1.75*math.prod(g(p) for p in fac(v) if p>=5)
SP=[p for p in range(2,101) if all(p%d for d in range(2,int(p**.5)+1))]
stat=defaultdict(lambda:[0,0.0,0.0])   # (class, rho) -> count, sum w, sum theory
M0,K,SIDE=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3])
for m in range(M0,M0+K):
    if m%3: continue
    P=fac(m)|set(SP)
    W=int(4*math.isqrt(m))
    c0=SIDE*(2*m//3)
    for t in range(c0-W,c0+W+1):
        n=m*m+t; a=math.isqrt(n**3)
        if t%2==0: c=0; r=a-m**3-3*(t//2)*m
        elif m%2==0: c=1; r=a-m**3-3*t*(m//2)
        else: c=2; r=a-m**3-3*((t-1)//2)*m-(3*m-1)//2
        w=1.0
        for p in P:
            if a%p==0: w=0.0; break
            w/=(1-1/p)
        rho=r-m//6 if c!=2 else r-(m//6)   # offset from ~m/6
        s=stat[(c,rho)]; s[0]+=1; s[1]+=w; s[2]+=Eclass(c,r)
tot=defaultdict(lambda:[0,0.0,0.0])
for (c,rho),(n,sw,st) in stat.items():
    T=tot[c]; T[0]+=n; T[1]+=sw-n; T[2]+=st-n
for c in range(3):
    n,dw,dt=tot[c]; print(f"class {c}: terms {n}, sum(w-1) {dw:+.1f}, sum(theory-1) {dt:+.1f}, diff per stretch-with-3|m {(dw-dt)/(K/3):+.3f}")
print("rho : count  mean w  | mean theory   (class 0)")
for rho in range(-8,9):
    if (0,rho) in stat:
        n,sw,st=stat[(0,rho)]; print(f"{rho:+3d}: {n:6d}  {sw/n:.3f} | {st/n:.3f}")
