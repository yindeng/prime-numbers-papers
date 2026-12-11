"""Exp 500: factor F_k = z^{k+1} - z + 2 and G_k = (z^{k+1} + (-1)^k (z + 2))/(z + 1) over Z (pred500.txt).
Usage: python3 irr500.py kmin kmax > irr500_out.txt"""
import os, sys, time
import flint
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../lib'))
from primelab import provenance_line


def F(k):
    c = [0] * (k + 2); c[k + 1] = 1; c[1] = -1; c[0] = 2
    return flint.fmpz_poly(c)


def G(k):
    c = [0] * (k + 2); c[k + 1] = 1; c[1] = (-1) ** k; c[0] = 2 * (-1) ** k
    q, r = divmod(flint.fmpz_poly(c), flint.fmpz_poly([1, 1]))
    assert r == 0
    return q


def main():
    k0, k1 = int(sys.argv[1]), int(sys.argv[2])
    print('#', provenance_line()); print('# python-flint', flint.__version__); sys.stdout.flush()
    bad = {'F': [], 'G': []}; t = time.time()
    for k in range(k0, k1 + 1):
        for name, P in (('F', F(k)), ('G', G(k))):
            content, fac = P.factor()
            irr = abs(int(content)) == 1 and len(fac) == 1 and fac[0][1] == 1
            if not irr:
                bad[name].append(k)
                print('REDUCIBLE %s k=%d factors=%s' % (name, k, [(str(f), m) for f, m in fac])); sys.stdout.flush()
        if k % 100 == 0:
            print('PROGRESS k=%d (%.0fs)' % (k, time.time() - t)); sys.stdout.flush()
    print('SUMMARY k=%d..%d F reducible at %s; G reducible at %s' % (k0, k1, bad['F'], bad['G']))


if __name__ == '__main__':
    main()
