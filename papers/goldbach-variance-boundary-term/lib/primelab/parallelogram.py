"""Hardy-Littlewood density of the parallelogram {t, t+k, t+e, t+k+e} (odd part), moved unchanged from
exp177_crossed_parallelogram/delta177.py for exp 207 (`tables` verbatim; the module-level C4 product and the
S4 line inside `Delta` became the functions `c4` and `s4_odd`; logic unchanged).

S4_odd(k, e) = T3(k, e) * C4 * A(k) A(e) B(k+e) B(e-k) Cf(gcd(k, e)): T3 the exact factor at 3 from the number of
distinct residues of {0, k, e, k+e} mod 3; C4 = prod_{l>=5} (1-4/l)(1-1/l)^-4; A, B, Cf multiplicative corrections for
l >= 5 dividing k or e (nu = 2), k +- e (nu = 3), or both (nu = 1). The 2-adic factor is not included (exp 177 used 8,
the configuration-averaged weight). Valid for 0 < k < e with k, e < M/2 (tables to M)."""
import numpy as np
from .sieve import primes_upto

def tables(M):
    A=np.ones(M+1); B=np.ones(M+1); Cf=np.ones(M+1); F=np.ones(M+1)
    for l in primes_upto(M)[1:]:
        l=int(l); F[l::l]*=(l-1)/(l-2)
        if l>=5:
            g1=(1-1/l)/(1-4/l); g2=(1-2/l)/(1-4/l); g3=(1-3/l)/(1-4/l)
            A[l::l]*=g2; B[l::l]*=g3; Cf[l::l]*=g1/(g2*g2*g3*g3)
    return A,B,Cf,F

def c4(L=10**6):
    """C4 = prod_{5 <= l <= L} (1-4/l)(1-1/l)^-4 (exp 177: L = 10^6, no tail)."""
    C4=1.0
    for l in primes_upto(L)[2:]: l=float(l); C4*=(1-4/l)/(1-1/l)**4
    return C4

T3tab={1:(2/3)*81/16,2:(1/3)*81/16,3:0.0}

def s4_odd(k, e, A, B, Cf, C4):
    """exp 177's S4_odd for one k and an array of e (vectorised exactly as in delta177.Delta)."""
    e=np.asarray(e)
    a,b,c=k%3, e%3, (k+e)%3
    s=np.zeros((len(e),3),bool); s[:,0]=True; s[:,a]=True; s[np.arange(len(e)),b]=True; s[np.arange(len(e)),c]=True
    nu=s.sum(1); T3=np.where(nu==1,T3tab[1],np.where(nu==2,T3tab[2],0.0))
    g=np.gcd(k,e)
    return T3*C4*A[k]*A[e]*B[k+e]*B[e-k]*Cf[g]
