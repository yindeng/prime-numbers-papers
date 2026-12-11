"""Exp 197 checks of cent197.py (before any registered run). -> check197_out.txt
Identity: E_n[(H - K S(n))^2 | n] = model_c(n) + (M_n - K S(n))^2, with M_n = sum w mu the centred mean. Averaged over consecutive
n (both parities; odd n contribute ~0 and exp 173's per-n model is the parity average), the unconditional model must equal
half the even-n mean of model_c + (M - K S)^2, up to the finite-window non-uniformity of n's residues. Run for Goldbach and for
pairs (0, 1/2] at two heights; also the measured side (an exact identity, as a bookkeeping check)."""
import os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '../../lib'))
from primelab import provenance_line
from primelab.shifted import Setup, window
from primelab.pairrange import pair_range
from cent197 import Tables, cent
lines = [provenance_line()]
def say(s): print(s, flush=True); lines.append(s)
for n0, W in ((100000, 3000), (400000, 1000)):
    st = Setup(int(1.6 * (n0 + W) / 1.6) + 1000); T = Tables(st, (n0 + W) // 2 + 10); t0 = time.time()
    for kind in ('G', 'P'):
        U = []; C = []
        for n in range(n0, n0 + W):
            d = window(st, 1.0, 'sum', n, 1) if kind == 'G' else pair_range(st, n, 0.0, 0.5)
            U.append((d['model'], d['meas'], d['diag']))
            if n % 2 == 0:
                c = cent(T, n, kind)
                K = (d['L'] if kind == 'G' else n // 2)
                C.append((c['model'] + (c['M'] - K * c['Sn']) ** 2, (c['H'] - K * c['Sn']) ** 2, c['model'], c['meas'], c['diag']))
        U = np.array(U).mean(0); C = np.array(C).mean(0)
        say(f'{kind} n {n0}..{n0 + W}: model_173 {U[0]:.6e}  half even (model_c + shift^2) {C[0] / 2:.6e}  rel diff {(C[0] / 2 - U[0]) / U[2]:+.4f} diag'
            f' | meas_173 {U[1]:.6e} half even (H - K S)^2 {C[1] / 2:.6e} | centred D_c {(C[2] - C[3]) / C[4]:+.4f}  ({time.time() - t0:.0f} s)')
open(os.path.join(HERE, 'check197_out.txt'), 'w').write('\n'.join(lines) + '\n')
