"""exp 644 model: explicit-formula curve and Rubinstein-Sarnak-type densities for
E_k(x) = (pi_k(x) - li(x^{k+1})) log x / x^{k+1/2},  pi_k(x) = sum_{p<=x} p^k.
  E_k^pred(x) = -[ (1/2) li(x^{k+1/2}) + (1/3) li(x^{k+1/3}) ] L / x^{k+1/2}
                - 2 Re sum_{gamma<=T} x^{i gamma}/s (1 + 1/(sL) + 2/(sL)^2),   s = 1/2 + k + i gamma, L = log x
  delta_k (RH + LI) = P( sum_gamma 2 Re(e^{i theta_gamma}/s_gamma) > 1/(2k+1) ), theta i.i.d. uniform,
  zeros beyond T as a Gaussian with variance sum_{gamma>T} 2/|s|^2 ~ (1/pi) log(T/2pi)/T.
usage: python3 model644.py zeros.txt table.txt [nzeros]   (table: 'x X E1 E2 E3' lines from pk644)"""
import sys, math, numpy as np, mpmath as mp
Z=np.array([float(l.split()[1]) for l in open(sys.argv[1])])
if len(sys.argv)>3: Z=Z[:int(sys.argv[3])]
T=Z[-1]
def li(y): return float(mp.li(y))
def pred(x,k):
    L=math.log(x); s=0.5+k+1j*Z; sl=s*L
    w=np.exp(1j*Z*L)/s*(1+1/sl+2/sl**2)
    bias=-(0.5*li(x**(k+0.5))+li(x**(k+1/3))/3)*L/x**(k+0.5)
    return bias-2*w.real.sum()
def density(k,n=200000,seed=644):
    rng=np.random.default_rng(seed+k); a=2/np.abs(0.5+k+1j*Z)
    tailvar=sum(0) if False else (1/math.pi)*math.log(T/(2*math.pi))/T
    acc=np.zeros(n)
    for i in range(0,len(Z),200):
        th=rng.uniform(0,2*np.pi,(n,len(Z[i:i+200]))); acc+= (np.cos(th)*a[i:i+200]).sum(1)
    acc+=rng.normal(0,math.sqrt(tailvar),n)
    d=(acc>1/(2*k+1)).mean(); return d, math.sqrt(d*(1-d)/n), acc.var()+0
if __name__=="__main__":
    rows=[l.split() for l in open(sys.argv[2]) if l.startswith('x ')]
    print(f"zeros used {len(Z)} (T = {T:.1f})")
    for k in (1,2,3):
        d,se,v=density(k); print(f"k={k}: bias 1/(2k+1) = {1/(2*k+1):.4f}, wave variance {v:.5f}, RS density delta_k = {d:.4f} +- {se:.4f}")
    lo=float(sys.argv[4]) if len(sys.argv)>4 else 1e6
    for k in (1,2,3):
        r=[];agree=0;tot=0;pos_o=0;pos_p=0
        for row in rows:
            x=float(row[1]); 
            if x<lo: continue
            e=float(row[2+2*(k-1)+1]); p=pred(x,k); r.append(e-p)
            if abs(p)>0.05: tot+=1; agree+= (e>0)==(p>0)
            pos_o+=e>0; pos_p+=p>0
        r=np.array(r); print(f"k={k}: x>={lo:.0e}: n {len(r)} mean resid {r.mean():+.4f} rms {math.sqrt((r**2).mean()):.4f}; sign agreement where |pred|>0.05: {agree}/{tot}; grid share positive obs {pos_o/len(r):.4f} pred {pos_p/len(r):.4f}")
