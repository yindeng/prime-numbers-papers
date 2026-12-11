"""Exp 237: grade P1-P4 of pred237.txt.  usage: python3 grade237.py > grade237.txt"""
import os, sys, math
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../lib'))
from primelab.lpflaw import hist, dens, K_shift
from ana237 import HS, AS, CS

res = {'P1': True, 'P2': True, 'P3': True, 'P4': True}
for h in HS:
    Lx = h * math.log(10); off, sig = {}, {}
    print(f'## 1e{h}')
    for a in AS:
        M = hist(f'model237_h{h}_a{a}.txt', 0); D = hist(f'data237_h{h}_a{a}.txt', 2); N = D.sum()
        o = [(dens(D, c) - math.log(1 / c)) * Lx for c in CS]; om = [(dens(M, c) - math.log(1 / c)) * Lx for c in CS]
        s = [Lx * math.sqrt(dens(M, c) * (1 - dens(M, c)) / N) for c in CS]
        z = [(x - y) / e for x, y, e in zip(o, om, s)]
        off[a], sig[a] = o, s
        ok1 = max(map(abs, z)) <= 4; mean = sum(o) / 4; ok2 = abs(mean - K_shift(a)) <= 0.06
        ok3 = True if abs(a) != 1 else all(x < -10 * e for x, e in zip(o, s))
        res['P1'] &= ok1; res['P2'] &= ok2; res['P3'] &= ok3
        print(f'  a={a:4d}  K={K_shift(a):+.4f}  data mean offset {mean:+.4f} (diff {mean-K_shift(a):+.4f})  '
              f'model {sum(om)/4:+.4f}  max|z| vs model {max(map(abs, z)):.2f}  sigma {s[0]:.4f}  N {N:.0f}'
              + ('' if abs(a) != 1 else f'  P3 min offset/sigma {min(x / e for x, e in zip(o, s)):.0f}'))
    means = {a: sum(off[a]) / 4 for a in AS}
    order = max(means[-1], means[1]) < min(means[2], means[4]) and max(means[2], means[4]) < means[6] < means[30] < means[210]
    res['P2'] &= order
    for p, q in ((1, -1), (2, 4)):
        zz = [(x - y) / math.hypot(e, f) for x, y, e, f in zip(off[p], off[q], sig[p], sig[q])]
        res['P4'] &= max(map(abs, zz)) <= 4
        print(f'  P4 pair ({p},{q}): offset differences / sigma_diff = ' + ' '.join(f'{v:+.2f}' for v in zz))
    print(f'  P2 ordering {"holds" if order else "FAILS"}')
print('\n' + '  '.join(f'{k} {"pass" if v else "FAIL"}' for k, v in res.items()))
