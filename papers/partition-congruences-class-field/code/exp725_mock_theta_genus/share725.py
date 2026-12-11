"""Exp 725 (Selmer side, no alpha): for primes q exactly dividing N = 24n - 1, squarefree N, 11 not dividing N,
(-N|11) = -1, the share of twists of 66a by -N with 2-isogeny Selmer bound s >= 2, split by the genus value
G = (d'/q), d' = -N/q*, q* = +-q = 1 mod 4 (exp 705's definition).
usage: python3 share725.py q1,q2,... SAMPLES_PER_Q SEED NMIN NMAX"""
import sys, os, random
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'lib'))
import primelab
from primelab.selmer66 import sbound
from sympy import factorint
def lg(x, p): x %= p; return 0 if x == 0 else (1 if pow(x, (p - 1) // 2, p) == 1 else -1)
def main():
    Q = [int(x) for x in sys.argv[1].split(',')]; M = int(sys.argv[2]); seed = int(sys.argv[3]); n0, n1 = int(sys.argv[4]), int(sys.argv[5])
    print(primelab.provenance_line()); print('# q [G=-1 count, s>=2] [G=+1 count, s>=2] shares delta')
    rng = random.Random(seed)
    for q in Q:
        qs = q if q % 4 == 1 else -q; r = pow(24, -1, q) % q; T = {-1: [0, 0], 1: [0, 0]}; done = 0
        while done < M:
            k = rng.randint((n0 - r) // q + 1, (n1 - r) // q); n = r + q * k; N = 24 * n - 1
            if N % (q * q) == 0 or N % 11 == 0 or lg(-N, 11) != -1: continue
            f = factorint(N)
            if max(f.values()) > 1: continue
            G = lg((-N) // qs, q); s = sbound(-N, list(f)); T[G][0] += 1; T[G][1] += s >= 2; done += 1
        a, b = T[-1][1] / T[-1][0], T[1][1] / T[1][0]
        print(q, T[-1], T[1], f'share(G=-1) {a:.3f} share(G=+1) {b:.3f} delta {b - a:+.3f}', flush=True)
if __name__ == '__main__':
    main()
