"""Exp 273 probe b: q = 3 window (|t - 2m/3| < 4 sqrt m), all m in a range. Per (m mod 6, class):
mean of (w - theory_E(class, r)), and the same with the 'effective residue' v = 6r - m
(classes 0/1) or v = 6(2s - 1) - 2m... (class 2 handled via r' = 2s - 1, v = 6r' - 2m)."""
import math, sys
from collections import defaultdict
exec(open('probe273.py').read().split('SP=')[0])
SP=[p for p in range(2,101) if all(p%d for d in range(2,int(p**.5)+1))]
def Emix(c, r, m, v):
    """product over primes: for p | m (p not 2,3) use [p | v]; formula e_p(v) for p not 2,3;
    keep exp 271's class prefactor and its 2/3 treatment."""
    return Eclass(c, v) if v != 0 else 0.0
st=defaultdict(lambda:[0,0.0,0.0,0.0])
M0,K=int(sys.argv[1]),int(sys.argv[2])
for m in range(M0,M0+K):
    P=fac(m)|set(SP); W=int(4*math.isqrt(m))
    for side in (1,-1):
        c0=side*round(2*m/3)
        for t in range(c0-W,c0+W+1):
            n=m*m+t; a=math.isqrt(n**3)
            if t%2==0: c=0; r=a-m**3-3*(t//2)*m; v=6*r-m
            elif m%2==0: c=1; r=a-m**3-3*t*(m//2); v=6*r-m
            else: c=2; r=a-m**3-3*((t-1)//2)*m-(3*m-1)//2; v=(6*(2*r-1)-2*m)  # p|2r-1 <=> p|v for p|m, p>3
            w=1.0
            for p in P:
                if a%p==0: w=0.0; break
                w/=(1-1/p)
            th=Eclass(c,r)
            if c==2:
                thv=A/1.75*math.prod(g(p) for p in fac(v) if p>=5) if v else 0.0
            else:
                thv=Eclass(c,v)
            s=st[(m%6,c)]; s[0]+=1; s[1]+=w-th; s[2]+=w-thv; s[3]+=w-1
print("m mod 6, class: terms | sum(w - E(r)) | sum(w - E(v)) | sum(w-1), per stretch")
nst=K
for k in sorted(st):
    n,d1,d2,d3=st[k]; print(f"  {k}: {n:7d} | {d1/nst:+8.2f} | {d2/nst:+8.2f} | {d3/nst:+8.2f}")
tot=[sum(st[k][i] for k in st)/nst for i in (1,2,3)]
print(f"TOTAL per stretch: w-E(r) {tot[0]:+.2f}  w-E(v) {tot[1]:+.2f}  w-1 {tot[2]:+.2f}   (sqrt m ~ {math.isqrt(M0)})")
