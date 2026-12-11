"""Exp 207: para207.c's fast path (run_gap, precomputed tables) against its reference sieve (run_gap_ref) at the registered
height, both readings, several gaps, with the fully random pass. -> fastref207_out.txt"""
import sys
import numpy as np
from common207 import Tables, HERE
sys.path.insert(0, HERE + '/../../lib')
from primelab import provenance_line
out = open(HERE + '/fastref207_out.txt', 'w'); out.write(provenance_line() + '\n')
for z in (7, 13):
    T = Tables(2000000, z); worst = 0.0
    for mode, g in ((0, 2), (0, 1000), (0, 2310), (0, 30030), (0, 200000), (0, 510510), (0, 800000),
                    (1, 4), (1, 30030), (1, 400000), (1, 1500000), (1, 1999998)):
        a, ma = T.run(g, mode, 1000000, 2000000, nblk=20, full=True, m4len=2000)
        b, mb = T.run(g, mode, 1000000, 2000000, nblk=20, full=True, m4len=2000, ref=True)
        r = np.abs(a - b).max() / max(np.abs(b).max(), 1e-300); worst = max(worst, r)
        out.write(f'z={z} mode={mode} g={g}: max |fast - ref| / max = {r:.1e}; local densities max abs diff {np.abs(ma - mb).max():.1e}\n')
    out.write(f'z={z}: worst {worst:.1e}\n')
out.close(); print(open(HERE + '/fastref207_out.txt').read())

# Block boundaries (review): with an odd block width the blocks must still partition the even N.
T = Tables(1300, 13); f = open(HERE + '/fastref207_out.txt', 'a')
for N1, N2, nb in ((100, 200, 4), (100, 200, 3), (1000, 1250, 5), (1000, 1250, 2)):
    one = sum(T.run(g, 0, N1, N2) for g in range(2, N2 // 2 + 2, 2))
    blk = sum(T.run(g, 0, N1, N2, nblk=nb).sum(0) for g in range(2, N2 // 2 + 2, 2))
    W = (N2 - N1) // nb
    f.write(f'blocks [{N1}, {N2}) x {nb} (W = {W}): max |sum of blocks - one block| / max = '
            f'{np.abs(blk - one).max() / np.abs(one).max():.1e}\n')
f.close(); print(open(HERE + '/fastref207_out.txt').read())
