"""Exp 273 probe c: in the q = 3 window (|t -+ 2m/3| < 4 sqrt m) and, as control, a window around
t = +-m/2 - (no structure expected... used as baseline) measure P(p | a_n) for small p, split by p | m."""
import math, sys
from collections import defaultdict
M0,K=int(sys.argv[1]),int(sys.argv[2])
PR=[2,3,5,7,11,13]
cnt=defaultdict(lambda:[0,0])
for m in range(M0,M0+K):
    W=int(4*math.isqrt(m))
    for lab,cen in (("q3",2*m/3),("ctrl",0.55*m)):
        for side in (1,-1):
            c0=round(side*cen)
            for t in range(c0-W,c0+W+1):
                a=math.isqrt((m*m+t)**3)
                for p in PR:
                    k=(lab,p,m%p==0); cnt[k][0]+=1; cnt[k][1]+= (a%p==0)
print("window  p  p|m : P(p | a_n)   (chance 1/p)")
for lab in ("q3","ctrl"):
    for p in PR:
        for pm in (False,True):
            n,h=cnt[(lab,p,pm)]
            if n: print(f"{lab:5s} {p:3d} {str(pm):5s}: {h/n:.4f}  ({1/p:.4f})  n={n}")
