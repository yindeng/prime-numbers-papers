"""Exp 741: choose OMEGA for tw741.py without looking at residues. Computes v = L(E x chi_{-N},1) sqrt(N) for the
family's N < 400, takes the smallest non-zero |v| = v0 and the smallest k <= 12 such that every v k / v0 is within 1e-4
of an integer; prints only OMEGA = v0 / k, k, the number of values and the largest deviation.
usage: python3 norm741.py CURVE AP_FILE"""
import sys
import primelab
from primelab import twistl as TW
from tw741 import CURVES, family

def main():
    cv, apf = sys.argv[1], sys.argv[2]
    cond, bad, l = CURVES[cv]
    an = TW.an_from_ap(TW.read_ap(apf), set(bad))
    v = [TW.central_twist(an, cond, N) for N, w, k in family(cv, 3, 400)]
    v0 = min(abs(t) for t in v if abs(t) > 1e-6)
    for k in range(1, 13):
        d = max(abs(t * k / v0 - round(t * k / v0)) for t in v)
        if d < 1e-4: break
    print('#', primelab.provenance_line()); print(cv, 'OMEGA', f'{v0 / k:.12f}', 'k', k, 'values', len(v), 'maxdev', f'{d:.1e}')

if __name__ == '__main__':
    main()
