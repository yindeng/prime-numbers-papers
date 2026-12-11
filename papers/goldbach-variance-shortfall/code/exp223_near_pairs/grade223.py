"""Exp 223: grade the registered predictions at 3e6 (pred223.txt) from run223_3000000.npz and terms223_3000000.npz.
Usage: python3 grade223.py -> grade223_out.txt"""
import os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, '../../lib'))
from primelab import provenance_line
from ana223 import analyse
L, o = analyse(3000000)
out = [provenance_line()] + L
ok = sum(int(abs(r) <= 2 * s) for k in o for r, s in zip(o[k]['R'], o[k]['se']))
alld = all(abs(o[k]['R'].sum()) <= 2 * o[k]['seall'] for k in o)
out.append(f'P1 (decision): {ok}/27 cells |R| <= 2 se; all-d within 2 se in every region: {alld} -> ' + ('pass' if ok >= 24 and alld else 'FAIL'))
ok2 = sum(int(abs(r) <= 0.0015) for k in o for r in o[k]['R'][:5])
out.append(f'P2: bins 0-4, {ok2}/15 cells |R| <= 0.0015 -> ' + ('pass' if ok2 >= 14 else 'FAIL'))
fc = {'TOTAL': 0.0147, 'LOW': 0.0071, 'UP': 0.0075}; res = []
for k in ('TOTAL', 'LOW', 'UP'):
    m = o[k]['D173'].sum(); res.append(abs(m - fc[k]) <= 2 * o[k]['seD4all'])
    out.append(f'  P3 {k}: measured D173 {m:+.4f} (B {o[k]["B"].sum():+.4f}) vs forecast {fc[k]:+.4f}, se {o[k]["seD4all"]:.4f}')
out.append('P3: ' + ('pass' if all(res) else 'FAIL'))
txt = '\n'.join(out); print(txt); open(os.path.join(HERE, 'grade223_out.txt'), 'w').write(txt + '\n')
