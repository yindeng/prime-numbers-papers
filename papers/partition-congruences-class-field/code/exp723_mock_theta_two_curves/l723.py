"""Exp 723: f(q) mod 19 vs L-values of twists of 57.2.a.b and 57.2.a.c (see pred723.txt).
usage: python3 l723.py AP1 AP2 ALPHA_BIN NMIN NMAX"""
import sys, os, math
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'lib'))
import primelab
from primelab import twistl as TW
L = 19; OM = (18.534450853452878, 3.008091922074319)
def main():
    f1, f2, abin, N0, N1 = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5])
    print(primelab.provenance_line())
    an = [TW.an_from_ap(TW.read_ap(f), {3, 19}) for f in (f1, f2)]
    alpha = np.fromfile(abin, np.uint8).astype(np.int64)
    print('# N alpha r1/Om1 r2/Om2 b1 b2 maxdev signs_ok')
    N = N0 + (23 - N0) % 24
    while N <= N1:
        if N % L and TW.sqfree(N) and TW.jacobi((-N) % L, L) == -1:
            r = [TW.central_twist(a, 57, N) for a in an]
            if None in r: print('# stop: a_n insufficient at N', N); break
            x = [r[i] / OM[i] for i in range(2)]; b = [round(math.sqrt(max(v, 0))) for v in x]
            dev = max(abs(x[i] - b[i] ** 2) for i in range(2)); a = int(alpha[(N + 1) // 24])
            ss = [s for s in (1, -1) if (N * a * a - (13 * b[0] + 12 * s * b[1]) ** 2) % L == 0]
            print(N, a, f'{x[0]:.6f}', f'{x[1]:.6f}', b[0], b[1], f'{dev:.2e}', ''.join('+' if s > 0 else '-' for s in ss) or 'none', flush=True)
        N += 24
if __name__ == '__main__':
    main()
