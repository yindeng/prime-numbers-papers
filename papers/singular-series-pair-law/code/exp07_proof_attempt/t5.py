from an import *
import sys
N=1<<26
for D in [(0,2),(0,6)]:
    S=Series("s",N,D); g=Hgrid(N); R=[]
    for H in g:
        R.append(float(F_excl(S,H)-principal(N,D,H)))
    print(D)
    for i in range(0,len(g),8):
        print("  2^%4.1f.."%math.log2(g[i]), " ".join("%+.4f"%x for x in R[i:i+8]))
    import numpy as np
    R=np.array(R); lg=np.log2(np.array(g,float))
    for lo in range(10,26,2):
        sel=(lg>=lo)&(lg<lo+2)
        print("   band 2^%d-2^%d rms %.5f max %.5f  rms*H^0.5(mid) %.3f"%(lo,lo+2,np.sqrt(np.mean(R[sel]**2)),np.max(abs(R[sel])),np.sqrt(np.mean(R[sel]**2))*2**((lo+1)/2)))
