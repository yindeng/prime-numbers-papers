"""Exp 685: P5 (registered): K_hat = (G/N - mean U) * mean ln f on test 2, with its standard error.
usage: grade685.py out685_1e9.txt 1000000000 1100000000"""
import sys, numpy as np, math
f,lo,hi=sys.argv[1],int(sys.argv[2]),int(sys.argv[3]); N=hi-lo+1
G=[int(l.split()[1]) for l in open(f) if l.startswith('G ')][0]
ng=np.linspace(lo,hi,20000); ell=np.log(ng*ng+ng+1); U=np.log(ell/np.log(ng)).mean(); Lm=ell.mean()
g=G/N; se=math.sqrt(g*(1-g)/N)*Lm; K=(g-U)*Lm
for name,K0 in (("n^2+n+1 (registered)",1.8318952),("n^2+1 (exp 659)",1.626871)):
    print(f"K_hat = {K:.5f} +- {se:.5f}; vs {name} {K0}: {(K-K0)/se:+.2f} SE")
