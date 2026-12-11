"""Exp 211: P1-P5 of pred211.txt. Usage: python3 grade211.py -> grade211_out.txt"""
import os, sys, math, json
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, '../../lib'))
from primelab import provenance_line
from primelab.paracount import I
ZS = (7, 13, 31, 61, 101)
def load_theory(reg):
    sys.argv = ['theory211.py', reg]; ns = {'__file__': os.path.join(HERE, 'theory211.py'), '__name__': 'x'}
    exec(open(os.path.join(HERE, 'theory211.py')).read(), ns); return ns
TH = {r: load_theory(r) for r in ('TOTAL', 'UP')}
def formula(reg, N, z):
    t = TH[reg]['theory'](z); return (t['alpha'] + t['alpha_Phi']) * math.log(N) + t['b_P4'] + t['b_P3'] + t['b_Phi']
red = {}
for tag in ('reg7', 'reg3', 'reg8'): red.update({k: v for k, v in json.load(open(os.path.join(HERE, f'asym211_{tag}.json'))).items() if k != 'provenance'})
R = lambda N, z: red[f'{N:.0e}_{z}']
out = [provenance_line(), 'dev = reduction - formula (num / N^2), bands [N, 2N)']
dev = {}
for N in (3e7, 1e8):
    for z in ZS:
        r = R(N, z); dT = r['tot'] - formula('TOTAL', N, z); dU = r['up'] - formula('UP', N, z); dev[N, z] = (dT, dU)
        out.append(f'  N={N:.0e} z={z:3d}: TOTAL red {r["tot"]:+.5f} formula {formula("TOTAL", N, z):+.5f} dev {dT:+.5f} | '
                   f'UP red {r["up"]:+.5f} formula {formula("UP", N, z):+.5f} dev {dU:+.5f}')
p1 = all(abs(dev[1e8, z][0]) <= 0.010 and abs(dev[1e8, z][1]) <= 0.005 for z in (7, 13, 31))
p2a = all(abs(dev[1e8, z][i]) <= abs(dev[3e7, z][i]) + 0.001 for z in ZS for i in (0, 1))
p2b = all(abs(dev[1e8, z][0]) <= 0.03 and abs(dev[1e8, z][1]) <= 0.015 for z in (61, 101))
out.append(f'P1 (|dev(1e8)| <= 0.010 TOTAL, 0.005 UP, z = 7, 13, 31): {"pass" if p1 else "FAIL"}')
out.append(f'P2 (dev does not grow 3e7 -> 1e8: {p2a}; z = 61, 101 within 0.03 / 0.015: {p2b}): {"pass" if p2a and p2b else "FAIL"}')
al = TH['TOTAL']['theory'](7)['alpha']; sl = {z: (R(1e8, z)['epart'] - R(3e7, z)['epart']) / math.log(1e8 / 3e7) for z in ZS}
p3 = all(abs(sl[z] - al) <= 0.005 for z in (7, 13, 31))
out.append('P3 (e-part slope vs alpha = %.5f): ' % al + ', '.join(f'z={z} {sl[z]:.5f}' for z in ZS) + f' -> {"pass" if p3 else "FAIL"}')
# P4: exact all-gap B at z = 61, 1-2e6 against the reduction
ex = np.load(os.path.join(HERE, 'exact211_z61.npz')); acc = ex['acc']; dg = float(ex['diag'])
assert int(ex['done']) == int(ex['nchunks'])
bx = lambda sl_: 2 * (acc[:, sl_][..., I['M173']].sum() - acc[:, sl_][..., I['M4N']].sum()) / dg
import phi211 as P
ph, _ = P.Phi(10 ** 6, 61); ps, _ = P.Phi(10 ** 6, 61, 'e')
br = {Rg: 2 * float((ph * P.Omega(10 ** 6, 2 * 10 ** 6, Rg)).sum() + (ps * P.Lam(10 ** 6, 2 * 10 ** 6, Rg)).sum()) / dg for Rg in ('TOTAL', 'UP')}
e4 = {'TOTAL': bx(slice(None)), 'UP': bx(slice(6, None))}
rel = {k: br[k] / e4[k] - 1 for k in e4}
p4 = all(0 <= rel[k] <= 0.008 for k in rel)
out.append('P4 (z = 61, 1-2e6, reduction / exact - 1 in [0, 0.008]): ' + ', '.join(f'{k} exact {e4[k]:+.6f} reduction {br[k]:+.6f} ({100 * rel[k]:+.2f}%)' for k in e4) + f' -> {"pass" if p4 else "FAIL"}')
# P5: B(1e8) / B(1e7) from the reduction, TOTAL, diag from D(N)
D = TH['TOTAL']['Dasym']
ratios = {z: (R(1e8, z)['tot'] * 1e16 / D(1e8)) / (R(1e7, z)['tot'] * 1e14 / D(1e7)) for z in ZS}
p5 = ratios[7] < 1 and ratios[13] < 1 and all(ratios[z] > 1 for z in (31, 61, 101))
out.append('P5 (B(1e8)/B(1e7) TOTAL: <1 at z = 7, 13; >1 at 31, 61, 101): ' + ', '.join(f'z={z} {ratios[z]:.4f}' for z in ZS) + f' -> {"pass" if p5 else "FAIL"}')
txt = '\n'.join(out); print(txt); open(os.path.join(HERE, 'grade211_out.txt'), 'w').write(txt + '\n')
