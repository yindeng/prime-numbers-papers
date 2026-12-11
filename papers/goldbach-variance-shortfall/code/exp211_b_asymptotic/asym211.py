"""Exp 211: num_R(N) / N^2 for bands [N, 2N) from the one-dimensional reduction (phi211.py), several z.
Usage: python3 asym211.py OUTTAG Z1,Z2,.. N1,N2,...  -> asym211_OUTTAG_out.txt"""
import os, sys, math, time, json
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, '../../lib'))
from primelab import provenance_line
import phi211 as P
tag = sys.argv[1]; zs = [int(x) for x in sys.argv[2].split(',')]; Ns = [int(float(x)) for x in sys.argv[3].split(',')]
out = [provenance_line(), 'N z  num_TOTAL/N^2  (diag part, e part)  num_UP/N^2  num_LOW/N^2']; res = {'provenance': out[0]}
for N in Ns:
    N1, N2 = N, 2 * N; T = N2 // 2
    Om = {R: P.Omega(N1, N2, R) for R in ('TOTAL', 'UP')}; La = {R: P.Lam(N1, N2, R) for R in ('TOTAL', 'UP')}
    for z in zs:
        t0 = time.time(); ph, _ = P.Phi(T, z); ps, _ = P.Phi(T, z, 'e')
        nt = [float((ph * Om['TOTAL']).sum()), float((ps * La['TOTAL']).sum())]
        nu = float((ph * Om['UP']).sum() + (ps * La['UP']).sum())
        tot = sum(nt)
        out.append(f'{N:.0e} {z:3d}  {tot / N**2:+.6f}  ({nt[0] / N**2:+.6f}, {nt[1] / N**2:+.6f})  {nu / N**2:+.6f}  {(tot - nu) / N**2:+.6f}   [{time.time() - t0:.0f} s]')
        print(out[-1], flush=True)
        res[f'{N:.0e}_{z}'] = dict(N=N, z=z, tot=tot / N**2, diagpart=nt[0] / N**2, epart=nt[1] / N**2, up=nu / N**2)
        json.dump(res, open(os.path.join(HERE, f'asym211_{tag}.json'), 'w'), indent=1)
    del Om, La
open(os.path.join(HERE, f'asym211_{tag}_out.txt'), 'w').write('\n'.join(out) + '\n')
