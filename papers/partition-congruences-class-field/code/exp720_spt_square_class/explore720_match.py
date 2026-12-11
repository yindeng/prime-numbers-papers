# Exp 720 exploration (run before pre-registration): usage explore720_*.py l,... BINDIR
import sys, json, numpy as np, itertools
import os; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../lib'))
from primelab import spthecke as M, newspace6l as NS
from fractions import Fraction
B=sys.argv[2]  # bin directory (sptmod output); exploration used scratch s715/b
NMAX=3_000_000
lev6=[]
for f in ['000','100','200']: lev6+=json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),f'lmfdb6/l6_{f}.json')))['data']
lev6=list({f['label']:f for f in lev6}.values())
def cpw(f,q,l,k):
    d=int(f['dim']); t=f['traces']
    if q**d>len(t): return None
    s=[d]; comb={0:1}
    for kk in range(1,d+1):
        new={}
        for j,c in comb.items():
            new[j+1]=new.get(j+1,0)+c
            if j>=1: new[j-1]=new.get(j-1,0)+q**(k-1)*c
        comb=new; s.append(sum(c*(d if j==0 else t[q**j-1]) for j,c in comb.items()))
    e=[Fraction(1)]
    for kk in range(1,d+1): e.append(sum((-1)**(i-1)*e[kk-i]*s[i] for i in range(1,kk+1))/kk)
    return [int((-1)**kk*e[kk])%l for kk in range(d+1)]
def roots(P,l): return sorted(x for x in range(l) if sum(c*pow(x,len(P)-1-i,l) for i,c in enumerate(P))%l==0)
WORDS=[(),(5,),(7,),(11,),(13,),(17,),(19,),(23,)]
for l in [int(x) for x in sys.argv[1].split(',')]:
    s=np.fromfile(f'{B}/spt{l}.bin',np.uint8,count=NMAX+1).astype(np.int64)
    n=np.arange(len(s)); N=24*n-1; w=np.where(M.legv(-N,l)==1,s,0); w[0]=0
    words=[x for x in WORDS if l not in x]
    vecs=[M.apply(w,x,l) for x in words]; m=min(len(v) for v in vecs)
    idx,_=M.rref_rows(np.array([v[1:m] for v in vecs]),l); Bw=[words[i] for i in idx]; r=len(Bw)
    meas={}
    for q in (5,7):
        if q==l: continue
        TB=[M.apply(w,x+(q,),l) for x in Bw]; BB=[M.apply(w,x,l) for x in Bw]; mm=min(len(v) for v in TB)
        X=np.array([v[1:mm] for v in BB]); Y=np.array([v[1:mm] for v in TB])
        ri,_=M.rref_rows(X.T.copy(),l); Mq=M.solve_mod(X.T[ri],Y.T[ri],l)
        fail=int((((X.T@Mq)-Y.T)%l!=0).any(axis=1).sum())
        meas[q]=(M.charpoly(Mq,l),fail)
    print(l,'rank',r,{q:(roots(P,l),f) for q,(P,f) in meas.items()})
    # candidate pieces: level-6 forms weight k with AL signs, eigenvalue scale chi12(q)*q^j
    for k in range(l-3,l+8,2):
      for f in lev6:
        if int(f['weight'])!=k: continue
        for j in (-2,-1,0,1):
            ok=True
            for q in meas:
                c=cpw(f,q,l,k)
                if c is None: ok=False;break
                sc=M.chi12(q)*pow(q,j,l)%l; P=[(c[i]*pow(sc,i,l))%l for i in range(len(c))]
                rs=roots(P,l); mr=roots(meas[q][0],l)
                if not rs or not set(rs)<=set(mr): ok=False;break
            if ok: print('   match',f['label'],'dim',f['dim'],'AL',f['atkin_lehner_eigenvals'],'j',j, '(2/l),(3/l)=',M.legv(2,l)[()] if False else pow(2,(l-1)//2,l), pow(3,(l-1)//2,l))
