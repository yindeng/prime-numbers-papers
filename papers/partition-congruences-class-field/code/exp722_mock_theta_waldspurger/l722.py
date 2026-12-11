"""Exp 722: N * alpha(n)^2 vs L(66a x chi_{-N}, 1) sqrt(N) / Omega mod 11 (see pred722.txt).
usage: python3 l722.py AP_FILE ALPHA_BIN NMIN NMAX"""
import sys, os, math
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'lib'))
import primelab
from primelab import twistl as TW
OMEGA = 9.381121064144
def stable(an, cond, N):
    """numerical root-number check: Lambda(1) from S(t) + S(1/t) is the same at t = 1 and t = 1.15 (eps = +1)."""
    X = len(an) - 1; s = math.sqrt(cond * N * N); t = 1.15; K = int(40 * s * t / (2 * math.pi)) + 1
    if K > X: return None
    n = np.arange(1, K + 1); tab = np.array([TW.jacobi(r, N) for r in range(N)], dtype=np.float64)
    a = an[1:K + 1] * tab[n % N] / n
    S = lambda u: np.sum(a * np.exp(-2 * math.pi * n * u / s))
    return abs(S(t) + S(1 / t) - 2 * S(1)) < 1e-6 * max(1.0, abs(S(1)))
def main():
    apf, abin, N0, N1 = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
    print(primelab.provenance_line())
    an = TW.an_from_ap(TW.read_ap(apf), {2, 3, 11})
    alpha = np.fromfile(abin, np.uint8).astype(np.int64)
    print('# N alpha r/Omega b frac_dev eps_ok N*alpha^2%11 b^2%11')
    for N in range(N0 - (N0 + 1) % 24 + 24 if N0 % 24 != 23 else N0, N1 + 1, 24):
        if N <= 1500 and N0 > 1500: continue
        if N % 11 == 0 or not TW.sqfree(N) or TW.jacobi((-N) % 11, 11) != -1: continue
        r = TW.central_twist(an, 66, N)
        if r is None: print('# stop: a_n insufficient at N', N); break
        x = r / OMEGA; b = round(math.sqrt(max(x, 0))); dev = abs(x - b * b)
        ok = stable(an, 66, N)
        a = int(alpha[(N + 1) // 24])
        print(N, a, f'{x:.6f}', b, f'{dev:.2e}', ok, N * a * a % 11, b * b % 11, flush=True)
if __name__ == '__main__':
    main()
