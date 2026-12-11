"""Exp 137, post hoc diagnostic: window variance averaged over all Y starting offsets s = 0..Y-1 of the stride-Y windows
(regions [x0 + s, x0 + s + N)).  Averaging over s removes the interference of lines whose frequencies differ by a multiple of 1/Y
(aliasing of disjoint stride-Y windows); the one-swap theory describes this offset-averaged (sliding-window) variance.
usage: python3 offsets137.py e Y N <scratch dir>"""
import os, sys, subprocess
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../lib'))
from primelab import provenance_line
from primelab.winvar import detrended_V

BIN = os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../lib/primelab/winsum')
e, Y, N, d = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
print(provenance_line(), flush=True)
x0 = 10 ** e
Vs = {k: [] for k in range(3)}
for s in range(Y):
    pre = os.path.join(d, f'o{e}_{s}')
    subprocess.run([BIN, str(x0 + s), str(N), str(Y), pre], check=True)
    tot = open(pre + '.tot.txt').read().split('\n')
    W = np.fromfile(f'{pre}.Y{Y}.bin', np.complex128).reshape(-1, 3)
    for k in range(3):
        w = W[:, k].real if k == 0 else W[:, k]
        Vs[k].append(detrended_V(w, Y, float(tot[1 + k].split()[2]) / N)[0])
    os.remove(f'{pre}.Y{Y}.bin')
for k, z in enumerate(['0.5', '1j', '(0.5+0.5j)']):
    v = np.array(Vs[k])
    print(f'1e{e} Y={Y} N={N} z={z}: offset s=0: {v[0]:.5f}; mean over {Y} offsets {v.mean():.5f} '
          f'(spread of single offsets: sd {v.std():.5f}, min {v.min():.5f}, max {v.max():.5f})', flush=True)
