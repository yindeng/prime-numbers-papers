"""Exp 229: Selberg–Delange lambdas of z^Omega at NZ points z_j = rho exp(2 pi i j/NZ) (primelab.sdelange),
written as the dial file read by ext229.  usage: python3 lam229.py NZ rho out.txt
Real coefficients: lambda(conj z) = conj lambda(z), so only j <= NZ/2 is computed."""
import os, sys, cmath
from multiprocessing import Pool
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../lib'))
from primelab.sdelange import lambdas


def one(z):
    return [complex(l) for l in lambdas(z)]


if __name__ == '__main__':
    NZ, rho, out = int(sys.argv[1]), float(sys.argv[2]), sys.argv[3]
    zs = [rho * cmath.exp(2j * cmath.pi * j / NZ) for j in range(NZ)]
    zs = [complex(round(z.real, 15), round(z.imag, 15)) for z in zs]
    half = list(range(NZ // 2 + 1))
    with Pool(4) as p:
        res = dict(zip(half, p.map(one, [zs[j] for j in half])))
    with open(out, 'w') as f:
        f.write(f'{NZ}\n')
        for j, z in enumerate(zs):
            lam = res[j] if j in res else [l.conjugate() for l in res[NZ - j]]
            f.write(f'{z.real:.17g} {z.imag:.17g} ' + ' '.join(f'{l.real:.17g} {l.imag:.17g}' for l in lam) + '\n')
