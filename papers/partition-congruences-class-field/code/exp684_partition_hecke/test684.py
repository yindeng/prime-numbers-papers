"""Exp 684: test the Hecke-multiplier model on n in (n0, n1] with tables fitted from the calibration range.
usage: python3 test684.py n0 n1 pdir"""
import numpy as np, sys
from collections import Counter
from kern684 import kernels, primes_upto
from model684 import legendre_table, eclass, multipliers, coef
n0,n1=int(sys.argv[1]),int(sys.argv[2]); pdir=sys.argv[3]
N,t,sq=kernels(n0,n1)
nonsf=(t!=N)
def load(l): return {int(r[0]):(int(r[1]),int(r[2])) for r in np.loadtxt(f"table684_l{l}.txt",dtype=np.int64,ndmin=2)}
def s_inf(l,table,qmax=None):
    """Euler-product limit of (zero share)*l in the class e = -1, a(t) taken uniform mod l"""
    prod=1.0
    for q in sorted(table):
        L,E=table[q]; F=0.0
        for k in range(1,30):
            pv=(1-1/q)*q**(-2*k)
            F+=pv*0.5*((coef(l,q,k,1,L,E)==0)+(coef(l,q,k,-1,L,E)==0))
            F+=pv/q*(coef(l,q,k,0,L,E)==0)
        prod*=1-F
    return 1+(l-1)*(1-prod)
print(f"range n in ({n0}, {n1}]")
for l in (5,7,13):
    tab=load(l); p=np.fromfile(f"{pdir}/p{l}.bin",dtype=np.uint8).astype(np.int64)
    assert len(p)>n1
    aN=p[(N+1)//24]; at=p[(t+1)//24]; e=eclass(N,l)
    mult=multipliers(l,t,sq,tab); cls=(e==-1); known=cls&(mult>=0)
    test=known&nonsf; pred=at*np.where(mult<0,0,mult)%l
    agree=int((pred[test]==aN[test]).sum()); ntest=int(test.sum())
    forced=known&(mult==0)
    # zero share prediction from factorisations only (a(t) uniform): P(zero) = 1/l + (1-1/l)*forced
    P=np.where(forced,1.0,1.0/l)[known]; obs=int((aN[known]==0).sum()); exp_=P.sum()
    var=(P*(1-P)).sum(); z=(obs-exp_)/var**0.5
    sf=cls&~nonsf
    z0=(aN[sf]==0).mean()   # zero share of squarefree N in the class, measured in the same range
    Pm=np.where(forced,1.0,z0)[known]; zm=(obs-Pm.sum())/((Pm*(1-Pm)).sum())**0.5
    print(f"l={l}: P1 law on non-squarefree N: {agree}/{ntest} agree ({ntest-agree} fail); unknown-q N excluded: {int((cls&(mult<0)).sum())}")
    print(f"   P3 zero share*l in class -1: observed {obs/known.sum()*l:.4f}, predicted {exp_/known.sum()*l:.4f}, z = {z:+.2f}; forced share {forced[known].mean():.5f}; Euler-product limit {s_inf(l,tab):.4f}")
    print(f"   P3 (registered form) zero share*l with a(t) zero at the squarefree rate {z0*l:.4f}: predicted {Pm.sum()/known.sum()*l:.4f}, observed {obs/known.sum()*l:.4f}, z = {zm:+.2f}")
    # P2: primes q not in the table, fitted on this range (q^2 || N, single square prime, a(t) != 0)
    nsq=np.zeros(len(N),np.int64)
    for q,(idx,v) in sq.items(): nsq[idx]+=1
    inv=np.array([0]+[pow(x,-1,l) for x in range(1,l)]); newq=[]; mixed=0
    for q,(idx,v) in sorted(sq.items()):
        if q==l or q in tab: continue
        m=(v==2)&(nsq[idx]==1)&(e[idx]==-1)&(at[idx]!=0); ii=idx[m]
        sg=legendre_table(q)[t[ii]%q]; r=aN[ii]*inv[at[ii]]%l
        cp=Counter(r[sg==1].tolist()); cm=Counter(r[sg==-1].tolist())
        if sum(cp.values())<3 or sum(cm.values())<3: continue
        if len(cp)>1 or len(cm)>1: mixed+=1; continue
        vp=next(iter(cp)); vm=next(iter(cm)); L=(vp+vm)*pow(2,-1,l)%l; E=(vm-vp)*pow(2,-1,l)%l
        newq.append((q,L,E,vp,vm))
    keys={}
    for q,(L,E) in list(tab.items())+[(q,(L,E)) for q,L,E,_,_ in newq]:
        sgn=(E*pow(pow(q,(l-5)//2,l),-1,l))%l; keys.setdefault((q%24,q%l),set()).add(sgn)
    e2=sum((E*E-pow(q,l-5,l))%l==0 for q,L,E,_,_ in newq)
    zq=[q for q,L,E,vp,vm in newq if vp==0 or vm==0]; m2=[q for q,L,E,_,_ in newq if q%l==l-2]
    print(f"   P2 fresh primes (q > table, >=3 cases per sign): {len(newq)} (range {newq[0][0] if newq else '-'}..{newq[-1][0] if newq else '-'}), mixed cells {mixed}; E^2 = q^(l-5): {e2}/{len(newq)}; sign keys (q mod 24, q mod l) mixed: {sum(len(v)>1 for v in keys.values())} of {len(keys)}; k=1 zero primes {len(zq)}, all = -2 mod l: {all(q%l==l-2 for q in zq)}, every -2 mod l prime zero: {set(m2)<=set(zq)} ({len(m2)})")
    print(f"   squarefree N: zero share*l {(aN[sf]==0).mean()*l:.4f} (n={int(sf.sum())}, sd {((1/l)*(1-1/l)/sf.sum())**0.5*l:.4f})")
    # controls: does N = t q^2 (q^2 || N, single square prime) give a single ratio per (q, sign) cell outside class -1?
    for ce in (1,):
        mono=[]; 
        nsq=np.zeros(len(N),np.int64)
        for q,(idx,v) in sq.items(): nsq[idx]+=1
        inv=np.array([0]+[pow(x,-1,l) for x in range(1,l)])
        for q,(idx,v) in sq.items():
            if q==l or q>50: continue
            m=(v==2)&(nsq[idx]==1)&(e[idx]==ce)&(at[idx]!=0); ii=idx[m]
            s=legendre_table(q)[t[ii]%q]; r=aN[ii]*inv[at[ii]]%l
            for ss in (-1,1):
                c=Counter(r[s==ss].tolist())
                if sum(c.values())>=50: mono.append(c.most_common(1)[0][1]/sum(c.values()))
        print(f"   P4 control class +1: modal-ratio share over {len(mono)} cells (q<=50, >=50 cases): mean {np.mean(mono):.3f}, max {np.max(mono):.3f}")
# control l = 11 in class -1 (no fitted table): modal-ratio share per cell
l=11; p=np.fromfile(f"{pdir}/p{l}.bin",dtype=np.uint8).astype(np.int64)
aN=p[(N+1)//24]; at=p[(t+1)//24]; e=eclass(N,l); nsq=np.zeros(len(N),np.int64)
for q,(idx,v) in sq.items(): nsq[idx]+=1
inv=np.array([0]+[pow(x,-1,l) for x in range(1,l)]); mono=[]
for q,(idx,v) in sq.items():
    if q==l or q>50: continue
    m=(v==2)&(nsq[idx]==1)&(e[idx]==-1)&(at[idx]!=0); ii=idx[m]
    s=legendre_table(q)[t[ii]%q]; r=aN[ii]*inv[at[ii]]%l
    for ss in (-1,1):
        c=Counter(r[s==ss].tolist())
        if sum(c.values())>=50: mono.append(c.most_common(1)[0][1]/sum(c.values()))
print(f"P4 control l=11 class -1: modal-ratio share over {len(mono)} cells: mean {np.mean(mono):.3f}, max {np.max(mono):.3f}")
