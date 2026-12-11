import numpy as np, sys
from lines75 import *
delta=0.014; Tmax=420
xs=np.load('xs.npy'); Sw=np.load('Sw.npy')
cs=[0.8,0.6,0.45,0.3,0.26,0.2]
Z=np.load('zeros75.npz'); zeros={j:Z['z%d'%j] for j in range(4)}
sls=[SlitLogL(j, 60) for j in range(4)]
H={c: main_term(c,xs,delta,sls) for c in cs}
L={c: np.load('L_%g.npy'%c) for c in cs}
np.save('H_fixed.npy', H, allow_pickle=True)
rms=lambda a: np.sqrt((a*a).mean())
R = Sw - H[0.2]
print('window delta=%g, x from %.2e to %.2e (48 values), T=%g'%(delta,xs[0],xs[-1],Tmax))
print('fluctuation R = Sw - H_0.2: rms %.1f ; rms R/sqrt(x) = %.4f'%(rms(R), rms(R/np.sqrt(xs))))
print('%5s %10s %10s %10s %10s %10s'%('c','rms H_c-H_0.2','rms L(c)','rms Z_c','L(c)/R','corr(L,R)'))
for c in cs:
    Zc = Sw - H[c] - L[c]
    print('%5.2f %12.1f %10.2f %10.2f %10.3f %10.3f'%(c, rms(H[c]-H[0.2]), rms(L[c]), rms(Zc), rms(L[c])/rms(R), np.corrcoef(L[c],R)[0,1]))
print('\nper-x table (R, L(c)):')
print('%10s %8s '%('x','R')+' '.join('%8s'%('L(%g)'%c) for c in cs))
for i in range(0,48,4):
    print('%10.3e %8.1f '%(xs[i],R[i])+' '.join('%8.1f'%L[c][i] for c in cs))
# strip contents as fractions, by decade
print('\nstrip content rms, normalised by sqrt(x):')
for c1,c2 in zip(cs[:-1],cs[1:]):
    d=(L[c1]-L[c2])/np.sqrt(xs)
    print('  (%g,%g): rms %.4f  = %.1f%% of R/sqrt(x)'%(c2,c1,rms(d),100*rms(d)/rms(R/np.sqrt(xs))))
# periodograms in log x of R/sqrt x and of L(0.3), L(0.2), L(0.26)-L(0.2)
lx=np.log(xs); 
def pgram(y, fr):
    y=y-y.mean(); return np.array([abs((y*np.exp(-1j*f*lx)).sum())*2/len(y) for f in fr])
fr=np.arange(1,120,0.25)
allz=np.sort(np.concatenate([zeros[j] for j in range(4)]))
for name,y in [('R',R/np.sqrt(xs)),('L(0.45)',L[0.45]/np.sqrt(xs)),('L(0.3)',L[0.3]/np.sqrt(xs)),('L(0.26)-L(0.2)',(L[0.26]-L[0.2])/np.sqrt(xs)),('L(0.2)',L[0.2]/np.sqrt(xs))]:
    pg=pgram(y,fr); idx=np.argsort(pg)[::-1][:8]
    print('\nperiodogram of %s (amplitude units of sqrt x): top peaks'%name)
    for i in sorted(idx):
        f=fr[i]; near=allz[np.argmin(abs(allz-f))]; half=allz[np.argmin(abs(allz/2-f))]/2
        print('   f=%6.2f amp %.4f   nearest zero %.2f (d=%.2f)  nearest half-zero %.2f (d=%.2f)'%(f,pg[i],near,f-near,half,f-half))
