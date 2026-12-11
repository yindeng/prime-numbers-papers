"""Exp 726: zeros of f(q) mod 11 split by the 2-Selmer bound s, omega(N) and the Tamagawa count
t = #{q | N : (33/q) = 1} (c_q = 4 for those q, 2 for the others, for the twist of 66a by -N).
Samples n uniformly in [NMIN, NMAX] until M squarefree N = 24n - 1 with (-N|11) = -1 are found (4 workers, seeds
SEED..SEED+3, M/4 each). usage: python3 t726.py A11_BIN NMIN NMAX M SEED"""
import sys, os, random
from collections import defaultdict
from multiprocessing import Pool
import numpy as np
from sympy import factorint
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'lib'))
import primelab
from primelab.selmer66 import sbound
def lg(x, p): x %= p; return 0 if x == 0 else (1 if pow(x, (p - 1) // 2, p) == 1 else -1)
def work(args):
    abin, n0, n1, M, seed = args; a = np.memmap(abin, np.uint8, 'r'); rng = random.Random(seed); res = []
    while len(res) < M:
        n = rng.randint(n0, n1); N = 24 * n - 1
        if N % 11 == 0 or pow(-N % 11, 5, 11) != 10: continue
        f = factorint(N)
        if max(f.values()) > 1: continue
        res.append((sbound(-N, list(f)), len(f), sum(1 for q in f if lg(33, q) == 1), int(a[n]) == 0))
    return res
def main():
    abin, n0, n1, M, seed = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
    print(primelab.provenance_line()); print('# sample', n0, n1, M, seed)
    with Pool(4) as p: R = sum(p.map(work, [(abin, n0, n1, M // 4, seed + i) for i in range(4)]), [])
    d = defaultdict(lambda: [0, 0])
    for s, w, t, z in R:
        for k in ((s, w, t), (s, 'all', t)): d[k][0] += 1; d[k][1] += z
    print('# parity t = omega + 1 mod 2 violations:', sum(1 for s, w, t, z in R if (t - w - 1) % 2))
    print('# s omega t count zeros Z se')
    for k in sorted(d, key=str):
        c, z = d[k]; p = z / c
        print(*k, c, z, f'{11*p:.3f}', f'{11*(p*(1-p)/c)**.5:.3f}')
if __name__ == '__main__':
    main()
