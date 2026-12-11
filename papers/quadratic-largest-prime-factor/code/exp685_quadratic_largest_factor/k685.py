"""Exp 685: constants of the Bateman-Horn cofactor model for f(n) = n^2+n+1, by the exp 659 recipe.
g multiplicative: g(2^e) = 0; g(3) = 3/2, g(3^e) = 0 (e >= 2); g(q^e) = 2 c_q, c_q = (1-1/q)/(1-2/q) (q = 1 mod 3);
g(q^e) = 0 (q = 2 mod 3).  sum g(m) m^(-1-s) = zeta(1+s) L(1+s, chi_-3) H(s), x = q^(-1-s):
  h_2 = 1 - x^2, h_3 = (1 + 3x/2)(1 - x), h_q = (1 - x)(1 + x q/(q-2)) (q = 1 mod 3), h_q = 1 - x^2 (q = 2 mod 3).
A = 1/(L(1,chi_-3) H(0)) (Bateman-Horn constant of f), K = gamma + L'/L(1,chi_-3) + H'(0)/H(0).
usage: k685.py PMAX [MSUM]  (MSUM: also direct partial sums K(M) = sum_{m<=M} A g(m)/m - ln M at decades)"""
import sys, math, numpy as np, mpmath as mp
P=int(sys.argv[1])
s=np.ones(P+1,bool); s[:2]=False
for i in range(2,int(P**0.5)+1):
    if s[i]: s[i*i::i]=False
ps=np.nonzero(s)[0].astype(np.float64)
x=1/ps; lq=np.log(ps); r=ps%3
lnH=np.zeros_like(x); dH=np.zeros_like(x)      # ln h_q(0) and d/ds ln h_q at 0 (dx/ds = -x ln q)
m2=(ps==2)|(r==2); lnH[m2]=np.log1p(-x[m2]**2); dH[m2]=(2*x[m2]**2/(1-x[m2]**2))*lq[m2]
m3=(ps==3); xx=x[m3]; lnH[m3]=np.log((1+1.5*xx)*(1-xx)); dH[m3]=(-(1.5*xx)/(1+1.5*xx)+xx/(1-xx))*lq[m3]
m1=(r==1); xx=x[m1]; c=ps[m1]/(ps[m1]-2); lnH[m1]=np.log((1-xx)*(1+c*xx)); dH[m1]=(xx/(1-xx)-c*xx/(1+c*xx))*lq[m1]
H0=math.exp(lnH.sum()); dlogH=dH.sum()
mp.mp.dps=30
L=lambda t: mp.power(3,-t)*(mp.zeta(t,mp.mpf(1)/3)-mp.zeta(t,mp.mpf(2)/3))
L1=L(1) if False else mp.pi/(3*mp.sqrt(3)); dL=mp.diff(L,1)
A=1/(float(L1)*H0); K=float(mp.euler)+float(dL/L1)+dlogH
print(f"primes < {P:.0e}: H(0) = {H0:.12f}, H'/H(0) = {dlogH:.10f}, L(1) = {float(L1):.10f}, L'/L(1) = {float(dL/L1):.10f}")
print(f"A = {A:.10f}   K = {K:.8f}")
if len(sys.argv)>2:
    MM=int(sys.argv[2]); spf=np.zeros(MM+1,np.int64)
    for i in range(2,MM+1):
        if spf[i]==0: spf[i::i][spf[i::i]==0]=i
    val=np.ones(MM+1)
    for i in range(2,MM+1):
        q=spf[i]; j=i//q
        if j%q==0: val[i]=val[j] if q%3==1 else 0.0
        else: val[i]=val[j]*(0.0 if (q==2 or q%3==2) else 1.5 if q==3 else 2*(1-1/q)/(1-2/q))
    W=np.cumsum(A*val[1:]/np.arange(1,MM+1))
    for e in range(2,int(math.log10(MM))+1):
        M=10**e; print(f"  M = 1e{e}: K(M) = {W[M-1]-math.log(M):+.6f}")
