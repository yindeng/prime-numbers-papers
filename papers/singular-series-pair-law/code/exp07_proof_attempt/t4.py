# Theorem B check: direct sums of the cusp models against the residue polynomials
from an import *
from cusp import cusp_poly, mult
import sys
N=1<<30; D=(0,2)
dd=diffs(D)
for h0 in sorted(dd):
    a=abs(h0); Sf=Series("f",N,D,a); pol=cusp_poly(D,h0)
    print("cusp",h0,"m",dd[h0],"poly",[mp.nstr(x,12) for x in pol])
    for H in Hgrid(N)[::16]:
        direct=cusp_sum(Sf,a,H,1 if h0>=0 else -1)+cusp_sum(Sf,a,H,-1 if h0>=0 else 1)   # h>0 and h<0 sides
        if h0!=0: direct+=Sf.V[a]-1
        L=log(mpf(H)); pred=1+sum(c*L**j for j,c in enumerate(pol))
        print("  H=2^%d"%round(math.log2(H)), mp.nstr(direct,12), mp.nstr(pred,12), "diff",mp.nstr(direct-pred,4), " diff*sqrt(H)",mp.nstr((direct-pred)*mp.sqrt(H),4))
