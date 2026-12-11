"""Exp 273 probe f: per small prime p (not dividing m), the window excess sum (lambda_p - 1)/sqrt m,
lambda_p = [p does not divide a]/(1 - 1/p), in the q = 3 windows and the q = 2 ends."""
import math, sys
from collections import defaultdict
M0,K=int(sys.argv[1]),int(sys.argv[2])
SP=[p for p in range(2,40) if all(p%d for d in range(2,int(p**.5)+1))]
acc=defaultdict(float)
for m in range(M0,M0+K):
    W=int(4*math.isqrt(m)); sm=math.sqrt(m)
    win={"q3":[t for s in (1,-1) for t in range(round(s*2*m/3)-W, round(s*2*m/3)+W+1)],
         "q2":list(range(-m+1,-m+1+W))+list(range(m-W+1,m+1))}
    for lab,ts in win.items():
        for t in ts:
            a=math.isqrt((m*m+t)**3)
            for p in SP:
                if m%p: acc[(lab,p)]+=(((a%p)!=0)/(1-1/p)-1)/sm
for lab in ("q3","q2"):
    print(lab+": "+"  ".join(f"p={p}:{acc[(lab,p)]/K:+.4f}" for p in SP))
