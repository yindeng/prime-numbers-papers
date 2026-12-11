"""Exp 687 grading: explicit-formula curve vs E_k on the table points in [lo, hi], and shares positive.
usage: python3 grade687.py zeros.txt out.txt lo hi"""
import sys, math, numpy as np
from model687 import load, pred
Z=load(sys.argv[1]); f=sys.argv[2]; lo,hi=float(sys.argv[3]),float(sys.argv[4])
KS=[1.0,0.5,4.0,5.0]
rows=[l.split() for l in open(f) if l.startswith('x ')]
pm={}
for l in open(f):
    if l.startswith('posmeasure'):
        t=l.split(); k=float(t[1][2:]); pm[k]={int(a.split(':')[0]):float(a.split(':')[1]) for a in t[2:]}
for j,k in enumerate(KS):
    r=[];agree=tot=po=pp=0
    for row in rows:
        x=float(row[1])
        if not (lo<=x<=hi): continue
        e=float(row[2+j]); p=pred(x,k,Z); r.append(e-p)
        if abs(p)>0.05: tot+=1; agree+=(e>0)==(p>0)
        po+=e>0; pp+=p>0
    r=np.array(r); n=len(r)
    print(f"k={k}: [{lo:.0e},{hi:.0e}] n {n}: mean misfit {r.mean():+.4f}, rms {math.sqrt((r**2).mean()):.4f}; sign agreement (|pred|>0.05) {agree}/{tot}; grid share positive obs {po/n:.3f} pred {pp/n:.3f}")
for k in KS:
    d=pm[k]; dec=[d.get(i,0) for i in range(6,11)]
    print(f"k={k}: positive log-measure share over [1e6,1e11]: {sum(dec)/(5*math.log(10)):.4f}  (per decade {' '.join(f'{v:.3f}' for v in dec)})")
