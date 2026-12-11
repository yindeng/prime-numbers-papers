"""Exp 212: P1-P3 of pred212.txt. Usage: python3 grade212.py -> grade212_out.txt"""
import os, sys, json, math, re
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, '../../lib'))
from primelab import provenance_line
from scipy import integrate
import theory212 as TH
D = lambda N: integrate.quad(lambda x: x * (0.5 * math.log(x) ** 2 - math.log(x) + 1 - math.pi ** 2 / 12), N, 2 * N, limit=200)[0]
out = [provenance_line()]
bf = float(re.search(r'num/N1\^2 = ([+-][0-9.]+)', open(os.path.join(HERE, 'shape212_reg_out.txt')).read()).group(1))
rd = float(re.search(r'e-profile num/N1\^2 = ([+-][0-9.]+)', open(os.path.join(HERE, 'phi212_reg_out.txt')).read()).group(1))
r1 = rd / bf - 1
out.append(f'P1: 1.6-3.2e5 brute force {bf:+.6f}, reduction {rd:+.6f}, excess {100 * r1:+.3f}% in [0, 0.15%]: {"pass" if 0 <= r1 <= 0.0015 else "FAIL"}')
red = json.load(open(os.path.join(HERE, 'asym212_reg.json')))
F = {R: TH.formula(R)[:2] for R in ('TOTAL', 'UP')}
dev = {(N, R): red[f'{N:.0e}'][R] - (F[R][0] * math.log(N) + F[R][1]) for N in (1e7, 3e7, 1e8) for R in ('TOTAL', 'UP')}
for N in (1e7, 3e7, 1e8): out.append(f'  N={N:.0e}: ' + '  '.join(f'{R} red {red[f"{N:.0e}"][R]:+.5f} dev {dev[N, R]:+.5f}' for R in ('TOTAL', 'UP')))
p2 = abs(dev[1e8, 'TOTAL']) <= 0.003 and abs(dev[1e8, 'UP']) <= 0.0015 and all(abs(dev[1e8, R]) <= abs(dev[1e7, R]) for R in ('TOTAL', 'UP'))
out.append(f'P2 (|dev(1e8)| <= 0.003 TOTAL, 0.0015 UP, not larger than at 1e7): {"pass" if p2 else "FAIL"}')
rat = {R: (red['1e+08'][R] * 1e16 / D(1e8)) / (red['1e+07'][R] * 1e14 / D(1e7)) for R in ('TOTAL', 'UP')}
out.append(f'P3 (B(1e8)/B(1e7) < 1): TOTAL {rat["TOTAL"]:.4f} UP {rat["UP"]:.4f} (formula 0.876, 0.884) -> {"pass" if all(v < 1 for v in rat.values()) else "FAIL"}')
txt = '\n'.join(out); print(txt); open(os.path.join(HERE, 'grade212_out.txt'), 'w').write(txt + '\n')
