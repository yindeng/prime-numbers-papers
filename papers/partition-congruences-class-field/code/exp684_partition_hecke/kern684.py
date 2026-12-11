"""Exp 684: squarefree kernels of N = 24n - 1 (vectorised).
kernels(n0, n1) -> N, t, sq where for n in (n0, n1]: N = 24n - 1, t = squarefree kernel, and
sq = dict q -> (idx, v) listing, for every prime q >= 5 with q^2 | N, the indices and v = v_q(N)."""
import numpy as np
def primes_upto(x):
    s=np.ones(x+1,bool); s[:2]=False
    for i in range(2,int(x**0.5)+1):
        if s[i]: s[i*i::i]=False
    return np.nonzero(s)[0]
def kernels(n0,n1):
    n=np.arange(n0+1,n1+1,dtype=np.int64); N=24*n-1; t=N.copy(); sq={}
    qmax=int((24*n1)**0.5)+2
    for q in primes_upto(qmax):
        q=int(q)
        if q<5: continue
        q2=q*q
        # q^2 | 24n-1  <=>  n = inv24 mod q^2
        r=pow(24,-1,q2); first=n0+1+((r-(n0+1))%q2)
        if first>n1: continue
        idx=np.arange(first-(n0+1),n1-n0,q2)
        v=np.zeros(len(idx),np.int64); x=N[idx].copy()
        while True:
            m=(x%q==0)
            if not m.any(): break
            x[m]//=q; v[m]+=1
        tt=t[idx]
        for _ in range(int(v.max())//2):
            mm=(tt%q2==0); tt[mm]//=q2
        t[idx]=tt; sq[q]=(idx,v)
    return N,t,sq
