"""Exp 727: exact L-value roots b(N) of 66a x chi_{-N} (as exp 722) with the Tamagawa exponent k = omega + t
(t = #{q | N : (33/q) = 1}), the 2-Selmer bound s (lib selmer66) and alpha(n) mod 11 (lib mockf).
For squarefree N = 24n - 1 in [NMIN, NMAX], 11 not dividing N, (-N|11) = -1.
usage: python3 sha727.py AP_FILE ALPHA_BIN NMIN NMAX"""
import sys, os, math
import numpy as np
from sympy import factorint
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'lib'))
import primelab
from primelab import twistl as TW
from primelab.selmer66 import sbound
OMEGA = 9.381121064144
def lg(x, p): x %= p; return 0 if x == 0 else (1 if pow(x, (p - 1) // 2, p) == 1 else -1)
def main():
    apf, abin, N0, N1 = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
    print(primelab.provenance_line())
    an = TW.an_from_ap(TW.read_ap(apf), {2, 3, 11})
    alpha = np.fromfile(abin, np.uint8)
    print('# N omega t k s b dev alpha N*alpha^2%11 b^2%11')
    N = N0 + (23 - N0) % 24
    while N <= N1:
        if N % 11 and TW.jacobi((-N) % 11, 11) == -1:
            f = factorint(N)
            if max(f.values()) == 1:
                r = TW.central_twist(an, 66, N)
                if r is None: print('# stop: a_n insufficient at N', N); break
                x = r / OMEGA; b = round(math.sqrt(max(x, 0))); dev = abs(x - b * b)
                w = len(f); t = sum(1 for q in f if lg(33, q) == 1); s = sbound(-N, list(f))
                a = int(alpha[(N + 1) // 24])
                print(N, w, t, w + t, s, b, f'{dev:.2e}', a, N * a * a % 11, b * b % 11, flush=True)
        N += 24
if __name__ == '__main__':
    main()
