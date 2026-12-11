"""Exp 687 model (exp 644's model644.py generalised to real k, plus densities by the characteristic function).
E_k(x) = (pi_k(x) - li(x^{k+1})) log x / x^{k+1/2}.
  E_k^pred(x) = -[ (1/2) li(x^{k+1/2}) + (1/3) li(x^{k+1/3}) ] L / x^{k+1/2}
                - 2 Re sum_{gamma<=T} x^{i gamma}/s (1 + 1/(sL) + 2/(sL)^2),   s = 1/2 + k + i gamma, L = log x
Limiting logarithmic density under RH + LI (Rubinstein-Sarnak): X = sum_gamma r_g cos(theta_g), r_g = 2/|1/2+k+i gamma|,
theta i.i.d. uniform; delta_k = P(X > b_k), b_k = 1/(2k+1) (the prime-square bias; the cube term is lower order).
Characteristic function phi(t) = prod_g J0(r_g t) * exp(-v_tail t^2/2), v_tail = sum_{g>T} 2/|s|^2 ~ (1/pi)(log(T/2pi) + 1)/T
(exp 644 dropped the +1; corrected here).
delta_k = 1/2 - (1/pi) int_0^inf phi(t) sin(b t)/t dt   (X symmetric).
usage: python3 model687.py zeros.txt"""
import sys, math, numpy as np, mpmath as mp
from scipy.special import j0
from scipy.integrate import quad
def load(f,n=None):
    Z=np.array([float(l.split()[1]) for l in open(f)]); return Z[:n] if n else Z
def li(y): return float(mp.li(y))
def pred(x,k,Z):
    L=math.log(x); s=0.5+k+1j*Z; sl=s*L
    w=np.exp(1j*Z*L)/s*(1+1/sl+2/sl**2)
    bias=-(0.5*li(x**(k+0.5))+li(x**(k+1/3))/3)*L/x**(k+0.5)
    return bias-2*w.real.sum()
def tailvar(Z):
    # sum_{gamma>T} 2/gamma^2 with dN = log(gamma/2pi)/(2pi) dgamma gives (1/pi)(log(T/2pi) + 1)/T.
    # Exp 644 used (1/pi) log(T/2pi)/T, which drops the +1 (corrected here).
    T=Z[-1]; return (1/math.pi)*(math.log(T/(2*math.pi))+1)/T
def density_cf(k,Z):
    r=2/np.abs(0.5+k+1j*Z); v=tailvar(Z); b=1/(2*k+1)
    def phi(t): return np.prod(j0(r*t))*math.exp(-v*t*t/2)
    tot=0.0; a=0.0; step=2.0
    while a<400:
        val,_=quad(lambda t: phi(t)*math.sin(b*t)/t,a,a+step,limit=200,epsabs=1e-13); tot+=val; a+=step
    return 0.5-tot/math.pi, sum(r**2)/2+v
def density_mc(k,Z,n=200000,seed=687):
    rng=np.random.default_rng(seed+int(10*k)); a=2/np.abs(0.5+k+1j*Z); acc=np.zeros(n)
    for i in range(0,len(Z),200):
        th=rng.uniform(0,2*np.pi,(n,len(Z[i:i+200]))); acc+=(np.cos(th)*a[i:i+200]).sum(1)
    acc+=rng.normal(0,math.sqrt(tailvar(Z)),n); d=(acc>1/(2*k+1)).mean(); return d, math.sqrt(d*(1-d)/n)
if __name__=="__main__":
    Z=load(sys.argv[1])
    for k in (0,1,2,3,0.5,4,5):
        if k==0:
            d,v=density_cf(0,Z); print(f"k=0 (check, Rubinstein-Sarnak 2.6e-7): delta = {d:.3e}"); continue
        d,v=density_cf(k,Z); print(f"k={k}: b = {1/(2*k+1):.4f}, Var X = {v:.5f}, delta (char. fn, {len(Z)} zeros + tail) = {d:.5f}")
