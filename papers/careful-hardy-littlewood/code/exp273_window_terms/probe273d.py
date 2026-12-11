"""Exp 273 probe d: near n = (m + side/3)^2, does p | P = 3m + side (p not dividing m) divide a_n more often than 1/p?
Also locate where in the window it happens (offset t - side*2m/3)."""
import math, sys
from collections import defaultdict
M0,K=int(sys.argv[1]),int(sys.argv[2])
PR=[5,7,11,13,17,19,23]
cnt=defaultdict(lambda:[0,0]); pos=defaultdict(int)
for m in range(M0,M0+K):
    W=int(4*math.isqrt(m))
    for side in (1,-1):
        P=3*m+side; c0=round(side*2*m/3)
        for t in range(c0-W,c0+W+1):
            a=math.isqrt((m*m+t)**3)
            for p in PR:
                if P%p==0:
                    cnt[p][0]+=1
                    if a%p==0: cnt[p][1]+=1; pos[(p,t-c0)]+=1
for p in PR:
    n,h=cnt[p]; print(f"p={p:2d} | P: P(p|a_n) = {h/n:.4f}  (chance {1/p:.4f}, ratio {h/n*p:.2f})  n={n}")
