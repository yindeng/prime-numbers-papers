"""Exp 684: fit (L_q, E_q) mod l from n <= n1 (calibration range) using N = t q^2 with q not dividing t,
q^2 || N and no other square factor. Writes table684_l<l>.txt: q L E n_plus n_minus consistent.
usage: python3 fit684.py n1 pdir"""
import numpy as np, sys
from collections import Counter
from kern684 import kernels
from model684 import legendre_table, eclass
n1=int(sys.argv[1]); pdir=sys.argv[2]
N,t,sq=kernels(0,n1)
nsq=np.zeros(len(N),np.int64)
for q,(idx,v) in sq.items(): nsq[idx]+=1
for l in (5,7,13):
    p=np.fromfile(f"{pdir}/p{l}.bin",dtype=np.uint8)[:n1+1].astype(np.int64)
    aN=p[(N+1)//24]; at_ok=((t+1)%24==0)   # t = N/m^2 with m coprime to 6 so t = 23 mod 24 always
    assert at_ok.all()
    at=p[(t+1)//24]; e=eclass(N,l); inv=np.array([0]+[pow(x,-1,l) for x in range(1,l)])
    out=[]
    for q,(idx,v) in sorted(sq.items()):
        if q==l: continue
        m=(v==2)&(nsq[idx]==1)&(e[idx]==-1)&(at[idx]!=0)
        ii=idx[m]; s=legendre_table(q)[t[ii]%q]; r=aN[ii]*inv[at[ii]]%l
        cp=Counter(r[s==1].tolist()); cm=Counter(r[s==-1].tolist())
        if not cp or not cm: continue
        vp=cp.most_common(1)[0][0]; vm=cm.most_common(1)[0][0]
        cons=int(len(cp)==1 and len(cm)==1)
        L=(vp+vm)*pow(2,-1,l)%l; E=(vm-vp)*pow(2,-1,l)%l
        out.append(f"{q} {L} {E} {sum(cp.values())} {sum(cm.values())} {cons}")
    open(f"table684_l{l}.txt","w").write("# q L_q E_q n(+) n(-) consistent; fitted from n <= %d\n"%n1+"\n".join(out)+"\n")
    print(l,len(out),"primes, all consistent:",all(o.endswith(" 1") for o in out))
