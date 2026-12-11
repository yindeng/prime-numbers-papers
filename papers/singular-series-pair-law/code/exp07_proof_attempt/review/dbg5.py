import numpy as np, mpmath as mp
from common import primes_upto
mp.mp.dps=25
P=primes_upto(10**7).astype(float); lnP=np.log(P)
def gm1(p): return 2/(p-2)
for s in (0.05+0j, -0.05+0j, 0.05j):
    for X in (1e4,1e5,1e6,1e7):
        msk=(P>=5)&(P<=X); p=P[msk]; x=np.exp(-s*lnP[msk])
        loc=1+gm1(p)*(p*x-1)/(p-1)
        lg=np.log(loc)+2*np.log1p(-x/p)
        tot=complex(np.sum(lg))
        sm=mp.mpc(s)
        def F(t):
            xx=t**(-sm)
            return mp.log(1+gm1(t)*(t*xx-1)/(t-1))+2*mp.log(1-xx/t)
        lx=mp.log(X)
        tail=mp.quad(lambda u:F(mp.e**u)*mp.e**u/u,[lx,lx+5,lx+20,lx+80,lx+400])
        print(s,X,tot,complex(tail),tot+complex(tail), "max|lg|",abs(lg[-1]))
