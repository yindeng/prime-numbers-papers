"""Exp 212: reduction num / N^2 (TOTAL, UP) for bands [N, 2N) in exp 197's centring. Usage: python3 asym212.py TAG N1,N2,..
-> asym212_TAG.json, asym212_TAG_out.txt"""
import os, sys, json, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, '../../lib'))
from primelab import provenance_line
import phi212 as Q
from primelab import bprofile as P
tag = sys.argv[1]; Ns = [int(float(x)) for x in sys.argv[2].split(',')]
res = {'provenance': provenance_line()}; lines = [res['provenance']]
for N in Ns:
    t0 = time.time(); ps = P.profile_terms(N, Q.TERMS_E, Q.local)
    r = {R: float((ps * P.Lam(N, 2 * N, R)).sum()) / N ** 2 for R in ('TOTAL', 'UP')}
    res[f'{N:.0e}'] = r; lines.append(f'N={N:.0e}: TOTAL {r["TOTAL"]:+.6f} UP {r["UP"]:+.6f}  [{time.time() - t0:.0f} s]'); print(lines[-1], flush=True)
    json.dump(res, open(os.path.join(HERE, f'asym212_{tag}.json'), 'w'), indent=1)
open(os.path.join(HERE, f'asym212_{tag}_out.txt'), 'w').write('\n'.join(lines) + '\n')
