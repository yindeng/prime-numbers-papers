"""Exp 232: analytic predictions for #{p in (x0, x] : Omega(p+2) = k}, k = 1..K.

A_k  (Selberg-Delange type): sum_p w^Omega(p+2) ~ int_{x0}^{x} S(w) m_w(t) dt / log t,
     S(w) = primelab.zomega.singular(0, w, 2)  (local law of v_l(p+2) for p prime, over that of a random integer),
     m_w(t) = primelab.sdelange.density (4-term Selberg-Delange density of w^Omega(n) at n = t).
     Coefficient of w^k by a 32-point DFT on |w| = 1. (The exact generating function is analytic for |w| < 3, the
     l = 2 factor 2 - w cancelling the pole at w = 2; the 4-term approximation is analytic only for |w| < 2, because
     lambda_1..3 carry higher-order poles at w = 2. |w| = 1 is inside both. Comment corrected after the review.)
EK   Erdos-Kac normal law: int dt/log t * P(k - 1/2 < N(loglog t, loglog t) < k + 1/2).
POI  Omega - 1 ~ Poisson(loglog t): int dt/log t * e^-L L^(k-1)/(k-1)!.
usage: python3 theory232.py out.json   (about 5 min on 4 cores)"""
import os, sys, json, math
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../lib'))
from primelab import provenance_line
from primelab.zomega import singular
from primelab import sdelange
import mpmath as mp
from multiprocessing import Pool

N = 32
X0 = 10 ** 8
XS = [10 ** 9, 10 ** 10, 10 ** 11]
K = 14


def F(j):
    w = mp.exp(2j * mp.pi * j / N)
    lam = sdelange.lambdas(w)
    S = mp.mpmathify(singular(0, complex(w), 2))
    out = []
    for x in XS:
        f = lambda u: mp.exp(u) * sdelange.density(lam, w, mp.exp(u)) / u
        out.append(S * mp.quad(f, mp.linspace(mp.log(X0), mp.log(x), 9)))
    return j, [complex(v) for v in out]


def gauss_cdf(z):
    return 0.5 * (1 + math.erf(z / math.sqrt(2)))


def baseline(x, k, kind):
    def f(u):
        L = math.log(u)
        if kind == 'EK':
            s = math.sqrt(L)
            pk = gauss_cdf((k + 0.5 - L) / s) - gauss_cdf((k - 0.5 - L) / s)
        else:
            pk = math.exp(-L) * L ** (k - 1) / math.factorial(k - 1)
        return math.exp(u) / u * pk
    return float(mp.quad(f, mp.linspace(math.log(X0), math.log(x), 9)))


if __name__ == '__main__':
    js = list(range(N // 2 + 1))
    with Pool(4) as pool:
        res = dict(pool.map(F, js))
    vals = {}
    for i, x in enumerate(XS):
        Fw = [res[j][i] if j <= N // 2 else res[N - j][i].conjugate() for j in range(N)]
        A = []
        for k in range(K + 1):
            c = sum(Fw[j] * complex(mp.exp(-2j * mp.pi * j * k / N)) for j in range(N)) / N
            A.append(c.real)
        vals[str(x)] = {'A': A, 'imag_check': max(abs(sum(Fw[j] * complex(mp.exp(-2j * mp.pi * j * k / N)) for j in range(N)).imag / N) for k in range(K + 1)),
                        'total_w1': Fw[0].real,
                        'EK': [0.0] + [baseline(x, k, 'EK') for k in range(1, K + 1)],
                        'POI': [0.0] + [baseline(x, k, 'POI') for k in range(1, K + 1)]}
    json.dump({'provenance': provenance_line(), 'x0': X0, 'N': N, 'vals': vals}, open(sys.argv[1], 'w'), indent=1)
    print(provenance_line())
