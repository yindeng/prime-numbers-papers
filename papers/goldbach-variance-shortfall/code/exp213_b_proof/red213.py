"""Exp 213: exp 211's one-dimensional reduction (primelab.bprofile) at band [N, 2N) for given z, TOTAL and UP; JSON output.
Usage: python3 red213.py TAG Z1,Z2,.. N -> red213_TAG.json"""
import os, sys, json, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '../../lib'))
from primelab import provenance_line, bprofile as P
tag = sys.argv[1]; zs = [int(x) for x in sys.argv[2].split(',')]; N = int(float(sys.argv[3])); T = N
res = {'provenance': provenance_line()}
Om = {R: P.Omega(N, 2 * N, R) for R in ('TOTAL', 'UP')}; La = {R: P.Lam(N, 2 * N, R) for R in ('TOTAL', 'UP')}
for z in zs:
    t0 = time.time(); ph, _ = P.Phi(T, z); ps, _ = P.Phi(T, z, 'e')
    res[str(z)] = {R: float((ph * Om[R]).sum() + (ps * La[R]).sum()) / N ** 2 for R in ('TOTAL', 'UP')}
    print(z, res[str(z)], f'{time.time() - t0:.0f} s', flush=True)
    json.dump(res, open(os.path.join(HERE, f'red213_{tag}.json'), 'w'), indent=1)
