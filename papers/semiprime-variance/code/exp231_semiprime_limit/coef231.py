"""Exp 231: Taylor coefficients v_ab(theta) of V*_{z,w}(theta) (primelab.zmeasure.Vstar) at (z, w) = (0, 0), a, b <= 3,
by a 2-D DFT on |z| = |w| = r with N points per variable.  usage: python3 coef231.py r N out.json [theta ...]
Default thetas 0.05..0.95 step 0.05. V* is symmetric in (z, w) and has real coefficients; only (j, l) with
conj symmetry are evaluated (V*(conj z, conj w) = conj V*(z, w))."""
import os, sys, json, cmath
from multiprocessing import Pool
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../lib'))
from primelab import provenance_line
from primelab.zmeasure import Vstar

A = 3


def one(args):
    z, w, th = args
    return complex(Vstar(z, w, th))


def coeffs(r, N, th, pool):
    zs = [r * cmath.exp(2j * cmath.pi * j / N) for j in range(N)]
    idx = [(j, l) for j in range(N) for l in range(N)]
    # conj symmetry: (j, l) <-> (-j, -l); evaluate one representative
    rep = {}
    for j, l in idx:
        key = min((j, l), ((-j) % N, (-l) % N))
        rep.setdefault(key, None)
    keys = list(rep)
    vals = dict(zip(keys, pool.map(one, [(zs[j], zs[l], th) for j, l in keys])))
    F = {}
    for j, l in idx:
        key = min((j, l), ((-j) % N, (-l) % N))
        F[(j, l)] = vals[key] if key == (j, l) else vals[key].conjugate()
    v = [[0.0] * (A + 1) for _ in range(A + 1)]
    for a in range(A + 1):
        for b in range(A + 1):
            s = sum(F[(j, l)] * zs[j] ** -a * zs[l] ** -b for j, l in idx) / N ** 2
            v[a][b] = s.real
    return v


if __name__ == '__main__':
    r, N, out = float(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
    ths = [float(t) for t in sys.argv[4:]] or [round(0.05 * i, 2) for i in range(1, 20)]
    res = {'provenance': provenance_line(), 'r': r, 'N': N, 'v': {}}
    with Pool(4) as pool:
        for th in ths:
            res['v'][str(th)] = coeffs(r, N, th, pool)
            json.dump(res, open(out, 'w'), indent=1)
            v = res['v'][str(th)]
            print(th, 'v00', round(v[0][0], 10), 'v01', round(v[0][1], 8), 'v11', round(v[1][1], 8), 'v12', round(v[1][2], 8), 'v22', round(v[2][2], 8), flush=True)
