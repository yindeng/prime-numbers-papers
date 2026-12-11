# Exp 720 exploration (run before pre-registration): usage explore720_*.py l,... BINDIR
import sys, numpy as np
import os; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../lib'))
from primelab import spthecke as M
B=sys.argv[2]  # bin directory (sptmod output); exploration used scratch s715/b
NMAX=3_000_000
for l in [int(x) for x in sys.argv[1].split(',')]:
    p=np.fromfile(f'{B}/p{l}.bin',np.uint8,count=NMAX+1).astype(np.int64); s=np.fromfile(f'{B}/spt{l}.bin',np.uint8,count=NMAX+1).astype(np.int64)
    n=np.arange(len(p)); N=24*n-1; e=M.legv(-N,l)
    a=(12*s+N%l*p)%l; Np=(N%l*p)%l
    out=[l]
    for cls in (-1,1):
        for name,v in (('a',a),('spt',s),('Np',Np)):
            w=np.where(e==cls,v,0); w[0]=0
            vecs=[w]+[M.T(w,q,l) for q in (5,7,11,13,17,19,23,29,31,37) if q!=l]
            m=min(len(x) for x in vecs)
            idx,_=M.rref_rows(np.array([x[1:m] for x in vecs]),l); out.append(f'{name}{cls:+d}:{len(idx)}')
    print(*out,flush=True)
