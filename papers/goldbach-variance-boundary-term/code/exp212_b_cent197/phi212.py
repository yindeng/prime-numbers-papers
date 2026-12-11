"""Exp 212: one-dimensional reduction of B in exp 197's exact per-N centring (random near pair), via primelab.bprofile.
The diagonal profile vanishes identically (closed212: the b, 3b, 2 and the 4, 3a diagonal factors coincide); the e-profile
Psi = 16 [prod b - prod 4 + prod 3a + prod 3b - 2 prod 2] (closed forms of closed212_forms.py, exact at every odd prime).
num = sum_v Psi(v) Lambda(v), Lambda from bprofile (same band weights as exp 211). Usage: python3 phi212.py N1 N2 [diag]"""
import os, sys, math
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '../../lib'))
from primelab import bprofile as P
from closed212_forms import FORMS
import sympy as sp
_L = sp.symbols('l')
F = {k: sp.lambdify(_L, sp.sympify(v), 'numpy') for k, v in FORMS.items()}
def local(l, kind):
    prof, term = kind
    return F[(prof, False, term)](l) * np.ones_like(l), F[(prof, True, term)](l) * np.ones_like(l)
TERMS_E = [(+1, ('e', 'b')), (-1, ('e', '4')), (+1, ('e', '3a')), (+1, ('e', '3b')), (-2, ('e', '2'))]
TERMS_D = [(+1, ('d', 'b')), (-1, ('d', '4')), (+1, ('d', '3a')), (+1, ('d', '3b')), (-2, ('d', '2'))]
def num(N1, N2, region='TOTAL', with_diag=False):
    T = N2 // 2
    ps = P.profile_terms(T, TERMS_E, local); n = float((ps * P.Lam(N1, N2, region)).sum())
    if with_diag:
        ph = P.profile_terms(T, TERMS_D, local); return n, float((ph * P.Omega(N1, N2, region)).sum())
    return n
if __name__ == '__main__':
    N1, N2 = int(float(sys.argv[1])), int(float(sys.argv[2]))
    n, nd = num(N1, N2, 'TOTAL', with_diag=True)
    print(f'N in [{N1}, {N2}): e-profile num/N1^2 = {n / N1 ** 2:+.6f}; diagonal profile num/N1^2 = {nd / N1 ** 2:+.3e} (should be 0)')
    if len(sys.argv) > 3: print(f'  B = 2 num / diag = {2 * n / float(sys.argv[3]):+.5f}')
