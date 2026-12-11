# Exp 720 exploration (run before pre-registration): usage explore720_*.py l,... BINDIR
import sys, numpy as np
import os; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../lib'))
from primelab import spthecke as M
B=sys.argv[2]  # bin directory (sptmod output); exploration used scratch s715/b
NMAX=3_000_000
for l in [int(x) for x in sys.argv[1].split(',')]:
    s=np.fromfile(f'{B}/spt{l}.bin',np.uint8,count=NMAX+1).astype(np.int64)
    n=np.arange(len(s)); N=24*n-1; e=M.legv(-N,l)
    w=np.where(e==1,s,0); w[0]=0
    QS=[q for q in (5,7,11,13,17,19,23,29,31,37,41,43) if q!=l]
    vecs=[w]+[M.T(w,q,l) for q in QS]; m=min(len(x) for x in vecs)
    idx,_=M.rref_rows(np.array([x[1:m] for x in vecs]),l)
    out=f'{l} rank {len(idx)} nonzero {np.count_nonzero(w)}/{np.count_nonzero(e==1)}'
    if len(idx)==1:
        i0=np.nonzero(w[1:m])[0][0]+1; lam={}
        for q,t in zip(QS,vecs[1:]):
            lam[q]=int(t[i0]*pow(int(w[i0]),-1,l)%l)
        out+=' lam '+str(lam)+' chi12(Q)(1+Q):'+str({q:M.chi12(q)*(1+q)%l for q in QS})
    print(out,flush=True)
