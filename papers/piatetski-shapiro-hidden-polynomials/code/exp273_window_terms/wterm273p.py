"""Exp 273: per-prime numerator-theory window term W_{q,p} (first order in each prime), q = 2, 3."""
import math
from math import gcd
def theory(q, p, KMAX=3000):
    Q=2*q**3; cases=[(P,nn) for P in range(Q) if gcd(P,q)==1 for nn in range(2*q)]
    acc=0.0
    for P,nn in cases:
        R=(P*(3*q*q*nn-P*P))%Q; rho=R/Q; s=0.0
        for k in range(KMAX):
            L=math.sqrt(k+1-rho)-math.sqrt(max(k-rho,0.0)); v=Q*k-R
            e = (1-1/p) if v%p==0 else 1+1/(p*(p-1))
            s+=L*(e-1)
        acc+=s
    nwin=1 if q==2 else sum(1 for j in range(1,q+1) if gcd(j,q)==1)
    return nwin*2*math.sqrt(8/3)*acc/len(cases)
for q in (3,2):
    print(f"q={q}: "+"  ".join(f"p={p}:{theory(q,p):+.4f}" for p in (5,7,11,13,17,19,23,29,31,37) if (2*q)%p))
