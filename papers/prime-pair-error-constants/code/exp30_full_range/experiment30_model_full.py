import numpy as np, sys
from numpy import log
from scipy import integrate
c,K,S0=2.68545558,2.93767436,1.32032363
for k in sys.argv[1:]:
    d=np.load(f'full_{k}.npz'); hs,S,E,X=d['hs'],d['S'],d['E'],int(d['X']); L=log(X)
    cls=np.ones(len(hs),bool)
    for q in [3,5,7,11,13,17,19,23,29,31,37,41,43,47]: cls&=(hs%q!=0)
    print(f"\nX=2^{k}, lnX={L:.2f}: class {{no odd p<=50}}; model = S[I2(Y,h) - 3 S Y - (½ln²Y + c lnY + K) Y]/(S Y ln²X), Y=X-h")
    print("   h/X                 n     Var/A    model   gap    gap*L^2 [units S Y]")
    edges=np.concatenate([[2],np.geomspace(1e-3*X,0.5*X,7),[0.7*X,0.9*X,0.99*X,X]])
    for a,b in zip(edges[:-1],edges[1:]):
        m=(hs>=a)&(hs<b)&cls
        if m.sum()<30: continue
        e=E[m]; e-=e.mean(); A=S[m]*(X-hs[m])*L**2; v=np.mean(e**2/A)
        h=np.sqrt(a*b); Y=X-h
        I2,_=integrate.quad(lambda t: log(t)*log(t+h),2,Y,limit=200)
        lY=log(Y); model=(I2 - 3*S0*Y - (0.5*lY**2+c*lY+K)*Y)/(Y*L**2)
        print(f"[{a/X:8.2e},{b/X:8.2e}) {m.sum():9d}   {v:.4f}   {model:.4f}  {v-model:+.4f}  {(v-model)*L**2:+6.1f}")
