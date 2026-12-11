"""Exp 731 post hoc (not registered): refit (mu, s) separately in each class with vanishing."""
import sys; sys.path.insert(0, '.')
from disc731 import fit
for c in ('37a','66a'):
    for l in open(f'disc731_{c}.txt'):
        if l[0]=='#': continue
        T,n,oz,om,mz,mm=l.split(); T=int(T)
        if float(oz)>0: print(c,T,'per-class fit mu s', *[round(v,3) for v in fit(float(oz),float(om),T)])
