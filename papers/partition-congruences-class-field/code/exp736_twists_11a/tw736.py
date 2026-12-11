"""Exp 736: central values of quadratic twists of 11a (y^2 + y = x^3 - x^2 - 10x - 20) by chi_{-N}, N = 3 mod 4
squarefree, 11 not | N, (-N|11) = -1 (root number +1: w = w(11a) chi_{-N}(-11) = -(-N|11)), using lib twistl (as lib twistfam does for 37a and 66a).
Tamagawa number of the twist at q | N (type I0*): c_q = 1 + #roots of 4x^3 - 4x^2 - 40x - 79 mod q (the 2-division
polynomial of (2y+1)^2 = 4x^3 - 4x^2 - 40x - 79). Prints N, omega, log2(prod c_q), x = value / OMEGA (rounded) and
|x - round(x)|. With OMEGA = 0 prints the raw value L(E x chi_{-N}, 1) sqrt(N) instead (to find the period).
usage: python3 tw736.py AP_FILE NMIN NMAX OMEGA"""
import sys, math
from sympy import factorint
import primelab
from primelab import twistl as TW

def cq(q): return 1 + sum(1 for x in range(q) if (4 * x ** 3 - 4 * x * x - 40 * x - 79) % q == 0)
def ok(N): return N % 4 == 3 and N % 11 != 0 and TW.jacobi((-N) % 11, 11) == -1

def main():
    apf, N0, N1, Om = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4])
    print('#', primelab.provenance_line()); print('# 11a', N0, N1, 'Omega', Om)
    an = TW.an_from_ap(TW.read_ap(apf), {11})
    print('# N omega log2T x dev')
    for N in range(N0 + (3 - N0) % 4, N1 + 1, 4):
        if not ok(N): continue
        f = factorint(N)
        if max(f.values()) > 1: continue
        r = TW.central_twist(an, 11, N)
        if r is None: print('# stop: a_n insufficient at N', N); break
        T = math.prod(cq(q) for q in f)
        if Om == 0: print(N, len(f), int(math.log2(T)), f'{r:.10f}', flush=True); continue
        x = r / Om; print(N, len(f), int(math.log2(T)), round(x), f'{abs(x - round(x)):.2e}', flush=True)

if __name__ == '__main__':
    main()
