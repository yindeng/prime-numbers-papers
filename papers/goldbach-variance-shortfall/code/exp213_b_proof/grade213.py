"""Exp 213: P1, P2 of pred213.txt. Usage: python3 grade213.py -> grade213_out.txt"""
import os, sys, json, math
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, '../../lib'))
from primelab import provenance_line
import theory213 as T
r = json.load(open(os.path.join(HERE, 'red213_reg.json'))); N = 1e8; out = [provenance_line()]
d = {}
for z in (11, 19):
    for R in ('TOTAL', 'UP'):
        a, b, c = T.formula(z, R); old = a * math.log(N) + b; new = old + c
        d[z, R] = (r[str(z)][R] - new, r[str(z)][R] - old)
        out.append(f'z={z} {R}: reduction {r[str(z)][R]:+.6f}  corrected {new:+.6f} (dev {d[z, R][0]:+.6f})  old {old:+.6f} (dev {d[z, R][1]:+.6f})')
p1 = abs(d[11, 'TOTAL'][0]) <= 0.0004 and abs(d[11, 'UP'][0]) <= 0.00015 and abs(d[11, 'TOTAL'][1]) >= 0.0007
p2 = abs(d[19, 'TOTAL'][0]) <= 0.0006 and abs(d[19, 'UP'][0]) <= 0.0003
out.append(f'P1 (z = 11: corrected within 0.0004 / 0.00015; old off by >= 0.0007 in TOTAL): {"pass" if p1 else "FAIL"}')
out.append(f'P2 (z = 19: corrected within 0.0006 / 0.0003): {"pass" if p2 else "FAIL"}')
txt = '\n'.join(out); print(txt); open(os.path.join(HERE, 'grade213_out.txt'), 'w').write(txt + '\n')
