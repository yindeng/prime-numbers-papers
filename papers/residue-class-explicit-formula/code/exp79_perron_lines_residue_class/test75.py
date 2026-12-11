import numpy as np, time
from lines75 import *
t0=time.time()
delta=0.1; Tmax=70
xs=np.array([1e6,3e6,1e7,3e7,1e8])
sls=[SlitLogL(j, Tmax*4+5) for j in range(4)]
print('tables',time.time()-t0)
# sanity: L(2,chi) via series vs slit
for j in range(4):
    z=np.array([2.0+3j, 1.1+40j])
    print(j, np.exp(sls[j](z)), Lfun(z,j)*(1 if j else 1), 'U vs series at 2.6+5i:', sls[j](np.array([2.6+5j]))[0], logL_series(np.array([2.6+5j]),j)[0])
Sw=measured('S1e9.bin',xs,delta); print('Sw',Sw)
for c in [1.2,0.8,0.45]:
    tg=np.arange(1e-7,Tmax,0.02)
    t1=time.time(); zS=zetaS_line(c,tg,sls); print('line',c,time.time()-t1)
    L=line_integral(zS,c,tg,xs,delta)
    H=main_term(c,xs,delta,sls) if c<1 else 0*xs
    print(c,'L',L,'\nH',H,'\nSw-L',Sw-L,'\nSw-L-H',Sw-L-H,'\nSw-L+H',Sw-L+H)
