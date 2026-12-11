"""Exp 684: Hecke-multiplier model for a(N) = p(n) mod l, N = 24n - 1, in the class (-N/l) = -1.
N = t m^2 (t squarefree). Model: a(N) = a(t) * prod_{q^k || m} c_l(q, k, (t/q)) mod l, with
c = coefficient of x^k in (1 - s E_q x) / (1 - L_q x + q^(l-4) x^2), s = (t/q) in {-1, 0, 1}.
L_q, E_q are fitted from N = t q^2 (q not dividing t): c(q,1,+1) = L - E, c(q,1,-1) = L + E."""
import numpy as np
def legendre_table(q):
    tab=np.full(q,-1,np.int64); tab[0]=0
    tab[(np.arange(1,q)**2)%q]=1
    return tab
def coef(l,q,k,s,L,E):
    Q=pow(q,l-4,l); b=[1,L%l]
    for j in range(2,k+1): b.append((L*b[-1]-Q*b[-2])%l)
    return (b[k]-s*E*b[k-1])%l
def eclass(N,l):
    """(-N / l) as an array in {-1,0,1}"""
    return legendre_table(l)[(-N)%l]
def multipliers(l,t,sq,table):
    """product of local multipliers per index; -1 where some q in the square part has no fitted (L,E)"""
    mult=np.ones(len(t),np.int64); unk=np.zeros(len(t),bool)
    for q,(idx,v) in sq.items():
        k=v//2; s=legendre_table(q)[t[idx]%q]
        if q==l:   # q = l divides N: class e = 0, never in the tested class
            continue
        if q not in table: unk[idx]=True; continue
        L,E=table[q]; c=np.ones(len(idx),np.int64)
        for kk in np.unique(k):
            for ss in (-1,0,1):
                m=(k==kk)&(s==ss)
                if m.any(): c[m]=coef(l,q,int(kk),ss,L,E)
        mult[idx]=mult[idx]*c%l
    mult[unk]=-1
    return mult
