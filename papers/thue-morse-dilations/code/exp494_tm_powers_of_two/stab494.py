"""Exp 494 post hoc: stability of eff in the run length L (L = 200k, 400k, 800k, 1600k). python3 stab494.py > stab494_out.txt"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../lib'))
from primelab import provenance_line
from rate494 import eff
print('#', provenance_line())
for k in range(8, 17):
    for s in (-1, 1):
        a = 2 ** k + s; xs = [k * eff(a, m * k) for m in (200, 400, 800, 1600)]
        print('STAB k=%d a=%d k*eff(L=200k,400k,800k,1600k)= %s spread=%.4f' % (k, a, ' '.join('%.4f' % x for x in xs), max(xs) - min(xs)))
        sys.stdout.flush()
