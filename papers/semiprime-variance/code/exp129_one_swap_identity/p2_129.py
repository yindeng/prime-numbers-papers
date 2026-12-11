"""Exp 129 P2: V*_{z, conj z} against Olshanski's exact one-point law (theta <= 1/2), complex z -> p2_129_out.txt."""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../lib'))
from primelab import provenance_line
import mpmath as mp
from series129 import Vstar, one_minus_F

print(provenance_line())
ok = True
for z in [0.5 + 0.5j, 1j, 0.75 + 0.25j, 1 + 0.5j]:
    zb = complex(z).conjugate(); row = []
    for th in [0.1, 0.2, 0.3, 0.4, 0.5]:
        v = Vstar(z, zb, th); f = 1 - one_minus_F(z, zb, th, M=60)
        d = abs(v - f); ok &= d < 1e-10
        row.append(f'{th}: V*={mp.nstr(v.real, 8)} (im {mp.nstr(v.imag, 2)}) |diff|={mp.nstr(d, 2)}')
    print(f'z={z}:'); [print('   ' + r) for r in row]
print('P2:', ok)
