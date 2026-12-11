from an3 import *
import numpy as np
N=1<<24; D=(0,2)
S=Series("s",N,D); g=Hgrid(N)
for r in (1,2,3):
    R=np.array([float(F_excl(S,H,r)-principal(N,D,H,r)) for H in g]); lg=np.log2(np.array(g,float))
    print("r=%d"%r, " ".join("%+.5f"%x for x in R[::8]))
    print("     band rms:", " ".join("%.5f"%np.sqrt(np.mean(R[(lg>=lo)&(lg<lo+2)]**2)) for lo in range(10,24,2)))
