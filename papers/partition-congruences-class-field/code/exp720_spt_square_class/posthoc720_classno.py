# Exp 720 post hoc (after the graded run): square class, squarefree N = 24n - 1 <= 3.84e8: spt mod l vs h(-N) mod l.
# usage (from the scratch dir holding s712/h712.bin, exp 712's h(-N) dump, and s715/b sptmod bins): python3 posthoc720_classno.py
import numpy as np, sys
h=np.fromfile('s712/h712.bin',np.uint32).astype(np.int64)
for l in (11,17,19,23,29):
    s=np.fromfile(f's715/b/spt{l}.bin',np.uint8,count=len(h)).astype(np.int64)
    n=np.arange(len(s)); N=24*n-1
    e=np.array([1]) ; 
    sq=set((k*k)%l for k in range(1,l)); cls=np.isin((1-24*n)%l, list(sq))
    m=cls&(h>0)
    hh=h[m]%l; ss=s[m]
    nz=hh!=0
    r=(ss[nz]*np.array([pow(int(x),l-2,l) for x in hh[nz]]))%l
    bc=np.bincount(r,minlength=l)/len(r)
    z_h=(hh==0); print(l,'N',m.sum(),'P(spt=0|l|h)',round(float((ss[z_h]==0).mean()),3),'P(spt=0|l∤h)',round(float((ss[~z_h]==0).mean()),4),'ratio spt/h distribution top',np.round(np.sort(bc)[::-1][:3],3))
