"""Exp 233: predicted semiprime-pair ratios R_22(h) = #{n: Omega(n) = Omega(n+h) = 2} / (N m_2^2).
Finite x: R = [z^2 w^2] (m_z m_w S_{z,w}(h) (1 + c/L)) / m_2^2  (exp 124's law, primelab.zomega.corrected, which is S + Sc/L),
  DFT over the 24 dial points of primelab.zkext's dial file (|z| = 1; Selberg–Delange lambdas, m_z 4-term at L = log x).
Large x: R_inf(h; l) = [z w](e^{(z+w) l} h(z) h(w) S_{z,w}(h)) / (l + B_1)^2 + O(1/L)  (l = log log x, h(u) as exp 231),
  leading term S_{0,0}(h) (Hardy–Littlewood).  usage: python3 pred233.py out.json"""
import os, sys, json, math, cmath
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../lib'))
from primelab import provenance_line
from primelab.zomega import corrected, singular
from primelab.zkext import DIALS24

HMAX = 30
HEIGHTS = {9: (1e9, 2e8), 11: (1e11, 1e9), 13: (1e13, 1e9), 15: (1e15, 1e9)}
HC = [1.0, 0.26149721284764277, -0.5621529272400377, 0.30597796161698354]   # exp 231 h(u) coefficients
B1 = HC[1]


def dials():
    rows = open(DIALS24).read().split('\n')
    NZ = int(rows[0]); zs, lams = [], []
    for r in rows[1:1 + NZ]:
        v = [float(t) for t in r.split()]
        zs.append(complex(v[0], v[1])); lams.append([complex(v[2 + 2 * k], v[3 + 2 * k]) for k in range(4)])
    return zs, lams


def mden(z, lam, L):
    l = math.log(L)
    return cmath.exp((z - 1) * l) * sum(lam[k] * (L ** -k + (z - 1 - k) * L ** (-k - 1)) for k in range(4))


def S_and_Sc(z, w, h):
    """corrected = S + Sc/L; recover S and Sc from two L values."""
    a = corrected(z, w, h, 1.0); S = singular(z, w, h)
    return S, a - S


def finite(zs, lams, out):
    N = len(zs)
    for h in range(1, HMAX + 1):
        key = str(h)
        if key in out['finite']: continue
        SS = {}
        for j in range(N):
            for l in range(N):
                k = min((j, l), ((-j) % N, (-l) % N))
                if k not in SS:
                    SS[k] = S_and_Sc(zs[k[0]], zs[k[1]], h)
        res = {}
        for e, (x0, n) in HEIGHTS.items():
            L = math.log(x0 + n / 2)
            m = [mden(zs[j], lams[j], L) for j in range(N)]
            tot = 0; m2 = sum(m[j] * zs[j] ** -2 for j in range(N)) / N
            for j in range(N):
                for l in range(N):
                    k = min((j, l), ((-j) % N, (-l) % N))
                    S, Sc = SS[k]
                    if k != (j, l): S, Sc = S.conjugate(), Sc.conjugate()
                    tot += m[j] * m[l] * (S + Sc / L) * zs[j] ** -2 * zs[l] ** -2
            tot /= N * N
            res[str(e)] = {'L': L, 'R': (tot / m2 ** 2).real, 'm2': m2.real}
        out['finite'][key] = res
        print('h', h, {e: round(v['R'], 5) for e, v in res.items()}, flush=True)


def taylor_S(h, r=0.5, N=16):
    """Taylor coefficients s_ab (a, b <= 1) of S_{z,w}(h) at (0, 0)."""
    zs = [r * cmath.exp(2j * math.pi * j / N) for j in range(N)]
    F = [[singular(zs[j], zs[l], h) for l in range(N)] for j in range(N)]
    return [[sum(F[j][l] * zs[j] ** -a * zs[l] ** -b for j in range(N) for l in range(N)).real / N ** 2 for b in range(2)] for a in range(2)]


def asym(s, l):
    """[z w](e^{(z+w) l} h(z) h(w) S) / (l + B1)^2, S = sum s_ab z^a w^b."""
    # coefficient of z^1 w^1 of e^{zl} h(z) * e^{wl} h(w) * S
    g = [1.0, l + B1]       # e^{ul} h(u) = 1 + (l + B1) u + ...
    num = g[1] * g[1] * s[0][0] + g[1] * g[0] * (s[0][1] + s[1][0]) + g[0] * g[0] * s[1][1]
    return num / (l + B1) ** 2


if __name__ == '__main__':
    out = sys.argv[1]
    res = json.load(open(out)) if os.path.exists(out) else {'provenance': provenance_line(), 'finite': {}, 'taylor': {}}
    zs, lams = dials()
    finite(zs, lams, res); json.dump(res, open(out, 'w'), indent=1)
    for h in range(1, HMAX + 1):
        if str(h) not in res['taylor']:
            res['taylor'][str(h)] = taylor_S(h); json.dump(res, open(out, 'w'), indent=1)
    print('\n h  S00(HL)   s01      s11     R_asym(1e9) R_asym(1e15) R_asym(1e100)  finite(1e9) finite(1e15)')
    for h in range(1, HMAX + 1):
        s = res['taylor'][str(h)]
        la = [asym(s, math.log(math.log(x))) for x in (1e9, 1e15, 1e100)]
        f = res['finite'][str(h)]
        print(f'{h:2d} {s[0][0]:8.5f} {s[0][1]:8.5f} {s[1][1]:8.5f}   {la[0]:.5f}  {la[1]:.5f}  {la[2]:.5f}   {f["9"]["R"]:.5f}  {f["15"]["R"]:.5f}')
