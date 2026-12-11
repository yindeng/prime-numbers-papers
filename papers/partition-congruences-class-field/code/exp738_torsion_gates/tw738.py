"""Exp 738: central values of quadratic twists of 14a or 26b by chi_{-N}, N = 3 mod 4 squarefree, prime to the
conductor, root number +1 (chi_{-N}(2) chi_{-N}(p) = -1, p = 7 or 13), with lib twistl. Prints N, omega, chi_{-N}(2),
x = L(E x chi_{-N}, 1) sqrt(N) / OMEGA rounded, |x - round(x)|. OMEGA = the smallest positive value on small N (N = 3).
usage: python3 tw738.py CURVE AP_FILE NMIN NMAX"""
import sys
from sympy import factorint
import primelab
from primelab import twistl as TW
CURVES = {'14a': (14, 7, 2.650982479365), '26b': (26, 13, 1.804057193382)}

def main():
    cv, apf, N0, N1 = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
    cond, p, Om = CURVES[cv]
    print('#', primelab.provenance_line()); print('#', cv, N0, N1, 'Omega', Om)
    an = TW.an_from_ap(TW.read_ap(apf), {2, p})
    print('# N omega chi2 x dev')
    for N in range(N0 + (3 - N0) % 4, N1 + 1, 4):
        if N % p == 0: continue
        c2 = 1 if (-N) % 8 == 1 else -1
        if c2 * TW.jacobi((-N) % p, p) != -1: continue
        f = factorint(N)
        if max(f.values()) > 1: continue
        r = TW.central_twist(an, cond, N)
        if r is None: print('# stop: a_n insufficient at N', N); break
        x = r / Om; print(N, len(f), c2, round(x), f'{abs(x - round(x)):.2e}', flush=True)

if __name__ == '__main__':
    main()
