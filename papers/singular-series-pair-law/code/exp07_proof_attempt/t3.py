# check the closed form for the twin constant K against the series code
from mpmath import *
from cusp import primes_upto, singular, P1
import numpy as np
mp.dps=30
g=euler; g1=stieltjes(1); z2=diff(zeta,0,2)
ps=primes_upto(P1).astype(np.float64)
q=ps[ps>=3]
sig=mpf(float(np.sum(np.log(q)**2/(q-1)**2)))+ (log(P1)+1)/P1   # tail: int (ln t)/t^2 dt = (ln y + 1)/y
q5=ps[ps>=5]
prod=mp.e**( mpf(float(np.sum(np.log1p(-1/(q5-2)**2)))) - gammainc(0,log(P1)) )
S=singular((0,2))
xs=[log(2*pi),2*g,log(2),-1]
e2=sum(xs[i]*xs[j] for i in range(4) for j in range(i+1,4))
K=-z2+g*g-2*g1+1-mpf(3)/2*log(2)**2-3*sig+e2+2*S*log(3)*prod
print("K closed form",nstr(K,12)," c=",nstr(2*g+log(4*pi)-1,12))
print(nstr(-z2+g*g-2*g1+1+e2-mpf(3)/2*log(2)**2,10), nstr(-3*sig,10), nstr(2*S*log(3)*prod,10))
