"""Exp 684 post hoc: squarefree residual excess by range of N and by the number of prime factors of N.
usage: python3 posthoc684.py n1 pdir"""
import numpy as np, sys
from kern684 import kernels, primes_upto
from model684 import eclass
n1=int(sys.argv[1]); pdir=sys.argv[2]
N,t,sq=kernels(0,n1); sf=(t==N)
# omega(N) for squarefree N: count prime factors by trial division with a sieve over primes <= sqrt(24 n1)
om=np.zeros(len(N),np.int8); rest=N.copy()
for q in primes_upto(int((24*n1)**0.5)+1):
    q=int(q)
    if q<5: continue
    i0=(pow(24,-1,q)-1)%q   # index of first n with q | 24n-1  (n = i0+1)
    idx=np.arange(i0,len(N),q); om[idx]+=1; rest[idx]//=q
om+= (rest>1)
edges=[0,1e6,1e7,1e8,3e8,1e9]
for l in (5,7,13):
    p=np.fromfile(f"{pdir}/p{l}.bin",dtype=np.uint8)[:n1+1]; a=p[(N+1)//24]; m=sf&(eclass(N,l)==-1); z=(a==0)
    print(f"l={l} squarefree class -1, zero share*l by N range:"," ".join(f"[{lo:.0e},{hi:.0e}):{z[m&(N>=lo)&(N<hi)].mean()*l:.4f}" for lo,hi in zip(edges,edges[1:]) if (m&(N>=lo)&(N<hi)).any()))
    print("   by omega(N):"," ".join(f"{k}:{z[m&(om==k)].mean()*l:.4f}(n={int((m&(om==k)).sum())})" for k in range(1,8) if (m&(om==k)).sum()>1000))
    print("   by parity of omega:"," ".join(f"{k}:{z[m&(om%2==k)].mean()*l:.4f}" for k in (0,1)))
