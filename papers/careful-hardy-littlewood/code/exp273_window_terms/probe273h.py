"""Exp 273 probe h: in the q = 3 windows (|t - s*2m/3| < 4 sqrt m, P = 3m + s), split the small-prime
product (p <= 100, p not dividing m) into primes dividing P and primes not dividing P."""
import math, sys
M0,K=int(sys.argv[1]),int(sys.argv[2])
SP=[p for p in range(2,101) if all(p%d for d in range(2,int(p**.5)+1))]
a1=a2=a3=0.0
for m in range(M0,M0+K):
    W=int(4*math.isqrt(m)); sm=math.sqrt(m)
    for s in (1,-1):
        P=3*m+s; inP=[p for p in SP if m%p and P%p==0]; outP=[p for p in SP if m%p and P%p]
        c0=round(s*2*m/3)
        for t in range(c0-W,c0+W+1):
            a=math.isqrt((m*m+t)**3)
            x=1.0
            for p in inP:
                if a%p==0: x=0.0; break
                x/=(1-1/p)
            y=1.0
            for p in outP:
                if a%p==0: y=0.0; break
                y/=(1-1/p)
            a1+=(x-1)/sm; a2+=(y-1)/sm; a3+=(x*y-1)/sm
print(f"q3: primes | P: {a1/K:+.4f}   primes not | P: {a2/K:+.4f}   joint: {a3/K:+.4f}")
