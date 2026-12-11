"""Exp 234: check the conjectured closed form V*(0, w; theta) = (sin(pi w)/(pi w)) * int_theta^1 ((1-u)/u)^w du
against primelab.zmeasure.Vstar(z -> 0, w, theta).  usage: python3 gcheck234.py"""
import os, sys
import mpmath as mp
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../lib'))
from primelab import provenance_line
from primelab.zmeasure import Vstar
mp.mp.dps = 30
print(provenance_line())


def G(w, th):
    w = mp.mpc(w); th = mp.mpf(th)
    I = mp.quad(lambda u: ((1 - u) / u) ** w, [th, 1])
    return (mp.sinpi(w) / (mp.pi * w) if w != 0 else 1) * I


print(' theta  w            Vstar(1e-12, w)                       G(w)                                   |diff|')
for th in (0.1, 0.3, 0.5, 0.7):
    for w in (0.3, -0.4, 0.5j, 0.7 + 0.2j):
        a = Vstar(mp.mpf('1e-12'), w, th); b = G(w, th)
        print(f'{th:5.2f}  {str(w):10s}  {mp.nstr(a, 14):36s}  {mp.nstr(b, 14):36s}  {mp.nstr(abs(a - b), 3)}')
