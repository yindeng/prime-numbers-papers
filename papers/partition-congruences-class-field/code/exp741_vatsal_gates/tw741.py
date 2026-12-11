"""Exp 741: central values of quadratic twists by chi_{-N} (N = 3 mod 4 squarefree, prime to the conductor and to l,
root number +1) of two semistable curves with a rational point of order l, with lib twistl:
  '35': y^2 - 2xy + y = x^3 (conductor 35, l = 3; 5 nonsplit I1, 7 split I1; short model -1728 30672, a2 = 0, a3 = 1)
  '38': y^2 - xy - 2y = x^3 - 2x^2 (Tate normal form b = 2; conductor 38, l = 5; 2 split I5, 19 nonsplit I1;
        short model -27 55350, a2 = 1, a3 = -1).
Root number of E is +1 for both, so the twist has root number -chi(B1) chi(B2) over the two bad primes.
Class 'g' (Vatsal's Euler product non-zero mod l): chi(B) = -a_B at every bad prime B, i.e. the twist is nonsplit at
every bad prime of E; class 'u' otherwise.
usage: python3 tw741.py CURVE AP_FILE NMIN NMAX OMEGA   (OMEGA from norm741.py)
prints N, omega(N), class, x = L(E x chi_{-N}, 1) sqrt(N) / OMEGA rounded, |x - round(x)|."""
import sys
from sympy import factorint
import primelab
from primelab import twistl as TW
CURVES = {'35': (35, {5: -1, 7: 1}, 3), '38': (38, {2: 1, 19: -1}, 5)}

def chi(N, B):
    if B == 2: return 1 if N % 8 == 7 else -1
    return TW.jacobi((-N) % B, B)

def family(cv, N0, N1):
    cond, bad, l = CURVES[cv]
    for N in range(N0 + (3 - N0) % 4, N1 + 1, 4):
        if N % l == 0 or any(N % B == 0 for B in bad): continue
        s = [chi(N, B) for B in bad]
        if -s[0] * s[1] != 1: continue
        f = factorint(N)
        if max(f.values()) > 1: continue
        yield N, len(f), 'g' if all(c == -bad[B] for c, B in zip(s, bad)) else 'u'

def main():
    cv, apf, N0, N1, Om = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), float(sys.argv[5])
    cond, bad, l = CURVES[cv]
    print('#', primelab.provenance_line()); print('#', cv, N0, N1, 'Omega', Om)
    an = TW.an_from_ap(TW.read_ap(apf), set(bad))
    print('# N omega class x dev')
    for N, w, k in family(cv, N0, N1):
        r = TW.central_twist(an, cond, N)
        if r is None: print('# stop: a_n insufficient at N', N); break
        x = r / Om; print(N, w, k, round(x), f'{abs(x - round(x)):.2e}', flush=True)

if __name__ == '__main__':
    main()
