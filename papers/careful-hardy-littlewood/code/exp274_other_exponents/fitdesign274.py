"""Exp 274: per-height model deficits from a design file and a fit of the decay exponent.
Usage: python3 fitdesign274.py design274_A_B.txt THEORY_EXPONENT"""
import sys, math
import numpy as np
D = np.loadtxt(sys.argv[1]); th = float(sys.argv[2])
nmid = (D[:, 0] + 0.5) * 1e8
dm = D[:, 3] / D[:, 2] - 1; dl = D[:, 4] / D[:, 2] - 1
for i in range(len(D)):
    print(f"  n~{nmid[i]:.2e}: Wm/W0-1 {dm[i]:+.4%}  Wloc/W0-1 {dl[i]:+.4%}")
sel = dl < 0
if sel.sum() >= 3:
    sl, ic = np.polyfit(np.log(nmid[sel]), np.log(-dl[sel]), 1)
    print(f"  fit: Wloc deficit ~ N^{sl:.3f} (theory {-th:.3f}); total n<=1e9: Wloc/W0-1 {D[:,4].sum()/D[:,2].sum()-1:+.4%}")
