"""winsum (C, moved from exp130 win130.c): window sums of z^Omega(n) against sympy factoring, including windows
that cross the 1e6 sieve segments."""
import os, subprocess
import numpy as np
from sympy import factorint

HERE = os.path.dirname(os.path.abspath(__file__))
BIN = os.path.join(HERE, '..', 'primelab', 'winsum')
DIALS = [0.5, 1j, 0.5 + 0.5j]


def test_winsum_against_sympy(tmp_path):
    x0, N, Ys = 10**9 - 999_000, 2_000_000, [7, 1013]
    pre = str(tmp_path / 'h')
    subprocess.run([BIN, str(x0), str(N), ','.join(map(str, Ys)), pre], check=True)
    tot = open(pre + '.tot.txt').read().split('\n')
    assert int(tot[0]) == N
    for Y in Ys:
        W = np.fromfile(f'{pre}.Y{Y}.bin', np.complex128).reshape(-1, 3)
        assert W.shape[0] == N // Y
        # windows around the segment boundary at x0 + 1e6 and the first and last windows
        for k in [0, 1_000_000 // Y - 1, 1_000_000 // Y, 1_000_000 // Y + 1, N // Y - 1]:
            om = [sum(factorint(n).values()) for n in range(x0 + k * Y, x0 + (k + 1) * Y)]
            for d, z in enumerate(DIALS):
                assert abs(W[k, d] - sum(z ** o for o in om)) < 1e-9
