"""Exp 639: Var(log trace - lambda l)/l for random palindromic periods (Gauss-distributed half, last digit 6000) vs
non-palindromic ones: doubling 1.73 vs 0.87 (calibration check of the doubling hypothesis)."""
import numpy as np, math
rng=np.random.default_rng(1); lam=math.pi**2/(12*math.log(2))
def gauss_digits(M,n):
    x=rng.random(M); D=np.zeros((M,n))
    for i in range(n):
        y=1/x; a=np.floor(y); x=y-a; x=np.where(x<1e-300,rng.random(M),x); D[:,i]=a
    return D
def logtrace(D):
    M,n=D.shape; a=np.ones(M); b=np.zeros(M); c=np.zeros(M); d=np.ones(M); lg=np.zeros(M)
    for i in range(n):
        t=D[:,i]; a,b,c,d = a*t+b, a, c*t+d, c
        s=np.maximum(np.abs(a),np.abs(c)); a/=s;b/=s;c/=s;d/=s; lg+=np.log(s)
    return lg+np.log(np.abs(a+d))
M=20000
for half in [250,500,1000]:
    H=gauss_digits(M,half)
    pal=np.hstack([H,H[:,::-1],np.full((M,1),6000.0)])
    rnd=np.hstack([gauss_digits(M,2*half),np.full((M,1),6000.0)])
    for name,D in [('pal',pal),('rnd',rnd)]:
        L=logtrace(D); l=D.shape[1]; Z=(L-lam*l)
        print(name,l, f"mean {Z.mean():+.3f} var/l {Z.var()/l:.4f}")
