"""Exp 274/275: grade a models274/275 run file: obs vs W0, Wm, Wloc with centred block dispersion.
Usage: python3 grade274.py run274_*.txt > grade274_out.txt"""
import sys, math
import numpy as np
def zc(obs, pred):
    r = obs / pred - 1; rb = np.sum(r * pred) / np.sum(pred); res = (r - rb) * pred
    phi = float(np.sum(res ** 2 / pred) / (len(r) - 1)); return (obs.sum() - pred.sum()) / math.sqrt(phi * pred.sum()), phi
for f in sys.argv[1:]:
    D = np.loadtxt(f); D = D[D[:, 2] > 0]
    o = D[:, 1]
    print(f"{f.split('/')[-1]}: blocks {len(D)} primes {int(o.sum()):,}")
    for i, nm in ((2, "W0 plain"), (3, "Wm"), (4, "Wloc")):
        z, phi = zc(o, D[:, i]); print(f"   {nm:9s} obs/model-1 = {o.sum()/D[:,i].sum()-1:+.4%}  z = {z:+.2f} (phi {phi:.2f})")
    print(f"   model Wloc/W0-1 = {D[:,4].sum()/D[:,2].sum()-1:+.4%}")
