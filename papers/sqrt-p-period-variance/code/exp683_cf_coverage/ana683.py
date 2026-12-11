"""Exp 683: Var of Z = D/sqrt(l) (l >= 50, sigma^2 = 0.8618 from exp 639) split by the coverage f = l/T.
usage: python3 ana683.py file [grade]"""
import numpy as np, sys
sig=0.8618
r=np.loadtxt(sys.argv[1]); p,l,T,D=r.T; m=l>=50; p,l,T,D=p[m],l[m],T[m],D[m]; f=l/T; Z=D/np.sqrt(l)
def v(mask): return np.var(Z[mask])/sig, mask.sum()
out=[]
allv=v(np.ones(len(Z),bool)); out.append(f"all: n {allv[1]} Var Z/sigma2 {allv[0]:.3f}")
for a,b in ((0,0.2),(0.2,0.4),(0.4,0.6),(0.6,0.9),(0.9,1.01)):
    x=v((f>a)&(f<=b)); out.append(f"f in ({a},{b}]: n {x[1]} Var {x[0]:.3f}")
hi=f>0.9; med=np.median(l[hi]); lo_=v(hi&(l<med)); hi_=v(hi&(l>=med))
out.append(f"f>0.9 split at median l {med:.0f}: short {lo_[0]:.3f} (n {lo_[1]}), long {hi_[0]:.3f} (n {hi_[1]})")
if len(sys.argv)>2:
    g=[]
    g.append(("P1 all Var in [0.95, 1.10]",0.95<=allv[0]<=1.10))
    x=v(f>0.9)[0]; g.append((f"P2 f>0.9 Var {x:.3f} in [0.40, 0.75]",0.40<=x<=0.75))
    x=v(f<=0.2)[0]; g.append((f"P3 f<=0.2 Var {x:.3f} > 1.8",x>1.8))
    g.append((f"P4 f>0.9: long-l Var {hi_[0]:.3f} < short-l Var {lo_[0]:.3f}",hi_[0]<lo_[0]))
    out+= [f"{t}: {'PASS' if ok else 'FAIL'}" for t,ok in g]
print("\n".join(out))
