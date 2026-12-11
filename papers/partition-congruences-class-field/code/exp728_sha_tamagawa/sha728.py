"""Exp 728: exact central values of quadratic twists E x chi_{-N} for E = 37a or 66a, with the Tamagawa product at q | N.
37a: N = 3 mod 4 squarefree, 37 not dividing N, (-N|37) = +1 (root number +1); c_q = 1 + #roots of 4x^3 - 4x + 1 mod q.
66a: N = 23 mod 24 squarefree, 11 not dividing N, (-N|11) = -1 (exp 722's class); c_q = 4 if (33|q) = 1 else 2.
Prints N, omega, log2(prod c_q), x = L(E x chi_{-N}, 1) sqrt(N) / Omega and its distance to the nearest integer.
usage: python3 sha728.py CURVE AP_FILE NMIN NMAX"""
import sys, os, math
from sympy import factorint
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'lib'))
import primelab
from primelab import twistl as TW
CURVES = {'37a': dict(cond=37, bad={37}, Omega=4.9027787639721705, step=4, res=3),
          '66a': dict(cond=66, bad={2, 3, 11}, Omega=9.381121064144, step=24, res=23)}
def lg(x, p): x %= p; return 0 if x == 0 else (1 if pow(x, (p - 1) // 2, p) == 1 else -1)
def cq(curve, q):
    if curve == '37a': return 1 + sum(1 for x in range(q) if (4 * x ** 3 - 4 * x + 1) % q == 0)
    return 4 if lg(33, q) == 1 else 2
def ok(curve, N):
    if curve == '37a': return N % 37 != 0 and TW.jacobi((-N) % 37, 37) == 1
    return N % 11 != 0 and TW.jacobi((-N) % 11, 11) == -1
def main():
    curve, apf, N0, N1 = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]); C = CURVES[curve]
    print(primelab.provenance_line()); print('#', curve, N0, N1, 'Omega', C['Omega'])
    an = TW.an_from_ap(TW.read_ap(apf), C['bad'])
    print('# N omega log2T x dev')
    N = N0 + (C['res'] - N0) % C['step']
    while N <= N1:
        if ok(curve, N):
            f = factorint(N)
            if max(f.values()) == 1:
                r = TW.central_twist(an, C['cond'], N)
                if r is None: print('# stop: a_n insufficient at N', N); break
                x = r / C['Omega']; T = math.prod(cq(curve, q) for q in f)
                print(N, len(f), int(math.log2(T)), round(x), f'{abs(x - round(x)):.2e}', flush=True)
        N += C['step']
if __name__ == '__main__':
    main()
