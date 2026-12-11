"""Exp 684 post hoc (after review): a calibrated version of P3.
The registered P3 z mixed the squarefree N (which also set z0, so their residual is 0 by construction) into the
binomial variance, and treated N sharing a kernel t as independent. Here only non-squarefree N are scored. For an
unforced N, a(N) = 0 iff a(t) = 0 (P1), so the zero count of the unforced N is sum_t n_t [a(t) = 0], with n_t the
number of unforced N with kernel t. Its variance under 'a(t) is zero at rate z0' is z0(1 - z0) sum_t n_t^2,
plus the sampling error of z0 itself, (sum_t n_t)^2 z0(1 - z0)/n_sf. Forced N are zeros by P1 and add nothing.
usage: python3 p3fix684.py n0 n1 pdir"""
import numpy as np, sys
from kern684 import kernels
from model684 import eclass, multipliers
n0,n1=int(sys.argv[1]),int(sys.argv[2]); pdir=sys.argv[3]
N,t,sq=kernels(n0,n1); nonsf=(t!=N)
def load(l): return {int(r[0]):(int(r[1]),int(r[2])) for r in np.loadtxt(f"table684_l{l}.txt",dtype=np.int64,ndmin=2)}
print(f"range n in ({n0}, {n1}]")
for l in (5,7,13):
    p=np.fromfile(f"{pdir}/p{l}.bin",dtype=np.uint8).astype(np.int64)
    aN=p[(N+1)//24]; at=p[(t+1)//24]; cls=(eclass(N,l)==-1); mult=multipliers(l,t,sq,load(l))
    sf=cls&~nonsf; z0=(aN[sf]==0).mean(); nsf=int(sf.sum())
    un=cls&nonsf&(mult>0)          # unforced, all square primes tabled
    tk,inv,cnt=np.unique(t[un],return_inverse=True,return_counts=True)
    ztk=(p[(tk+1)//24]==0)
    obs=int((cnt*ztk).sum()); exp_=z0*cnt.sum()
    var=z0*(1-z0)*(cnt.astype(float)**2).sum()+cnt.sum()**2*z0*(1-z0)/nsf
    print(f"l={l}: unforced non-squarefree N {int(un.sum())} on {len(tk)} kernels (max {cnt.max()} per kernel); "
          f"zeros {obs}, expected at z0 = {z0*l:.4f}/l: {exp_:.0f}; z = {(obs-exp_)/var**0.5:+.2f}; "
          f"kernel zero share*l {ztk.mean()*l:.4f}")
