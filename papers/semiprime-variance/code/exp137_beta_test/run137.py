"""Exp 137: blind predictions and grading (pred137.txt).
usage: python3 run137.py predict              -> predictions with m, D from Selberg–Delange (pred137_values.txt)
       python3 run137.py grade <data dir>     -> measured V (winsum outputs h<e>.*) against V_beta and V_reg (out137.txt)
Line sums (primelab.oneswap, Qmax = 20 Y) are cached in S137_cache.json; lambdas in lambda137.json."""
import os, sys, json
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../lib'))
from primelab import provenance_line
from primelab.oneswap import line_sum
from primelab.sdelange import lambdas
from primelab.zmeasure import Vstar
from primelab.winvar import detrended_V

HERE = os.path.dirname(os.path.abspath(__file__))
DIALS = [0.5, 1j, 0.5 + 0.5j]
HEIGHTS = [10, 12, 14, 16]
THETAS = [0.15, 0.35]
N = 2_000_000_000


def Y_of(e, th):
    return int(round(10 ** (e * th)))


def lam_cache():
    fn = os.path.join(HERE, 'lambda137.json')
    if os.path.exists(fn):
        return {k: [complex(*v) for v in vs] for k, vs in json.load(open(fn)).items()}
    out = {str(z): [complex(l) for l in lambdas(z)] for z in DIALS + [0.25]}
    out['1.0'] = [1, 0, 0, 0]
    json.dump({k: [[complex(c).real, complex(c).imag] for c in v] for k, v in out.items()}, open(fn, 'w'), indent=1)
    return out


def dens(lam, z, L):
    return L ** (z - 1) * sum(l * (L ** -k + (z - 1 - k) * L ** (-k - 1)) for k, l in enumerate(lam))


def sums(z, lam, L, Y, cache):
    out = []
    for beta in (True, False):
        key = f'{z}|{L:.12f}|{Y}|{int(beta)}'
        if key not in cache:
            S = line_sum(z, lam, L, Y, 20 * Y, beta)
            cache[key] = [S[10 * Y], S[20 * Y]]
            json.dump(cache, open(os.path.join(HERE, 'S137_cache.json'), 'w'), indent=0)
        s10, s20 = cache[key]
        out.append(1 + 2 * s20 - s10)
    return out


def main(mode, d=None):
    print(provenance_line(), flush=True)
    lam = lam_cache()
    fn = os.path.join(HERE, 'S137_cache.json')
    cache = json.load(open(fn)) if os.path.exists(fn) else {}
    rows = []
    for e in HEIGHTS:
        x0 = 10.0 ** e; L = np.log(x0 + N / 2)
        tot = open(os.path.join(d, f'h{e}.tot.txt')).read().split('\n') if mode == 'grade' else None
        for th in THETAS:
            Y = Y_of(e, th)
            for k, z in enumerate(DIALS):
                if tot:
                    a, b, s2 = map(float, tot[1 + k].split()); g = abs(complex(a, b)) ** 2 / (s2 * int(tot[0]))
                else:
                    a2 = round(abs(z) ** 2, 12)
                    g = abs(dens(lam[str(z)], z, L)) ** 2 / dens(lam[str(1.0 if a2 == 1 else a2)], a2, L).real
                Sb, Sr = sums(z, lam[str(z)], L, Y, cache)
                Vb, Vr = 1 - g * Sb, 1 - g * Sr
                Vs = float(Vstar(z, complex(z).conjugate(), np.log(Y) / L).real)
                r = dict(e=e, th=th, z=z, Y=Y, Vb=Vb, Vr=Vr, Vs=Vs)
                if tot:
                    W = np.fromfile(os.path.join(d, f'h{e}.Y{Y}.bin'), np.complex128).reshape(-1, 3)[:, k]
                    if isinstance(z, float):
                        W = W.real
                    r['V'], r['err'], r['M'] = detrended_V(W, Y, s2 / int(tot[0]))
                rows.append(r)
                if tot:
                    print(f'1e{e} theta={th} z={z!s:<10} Y={Y:<7d} M={r["M"]:<7d} V={r["V"]:.5f} +- {r["err"]:.5f}  '
                          f'V_beta={Vb:.5f} ({(r["V"] - Vb) / r["err"]:+.2f} sig)  V_reg={Vr:.5f}  V*={Vs:.5f}', flush=True)
                else:
                    print(f'1e{e} theta={th} z={z!s:<10} Y={Y:<7d} V_beta={Vb:.5f}  V_reg={Vr:.5f}  V*={Vs:.5f}', flush=True)
    if mode != 'grade':
        return
    V = np.array([r['V'] for r in rows]); s = np.array([r['err'] for r in rows])
    Vb = np.array([r['Vb'] for r in rows]); Vr = np.array([r['Vr'] for r in rows]); Vs = np.array([r['Vs'] for r in rows])
    n1 = int(np.sum(np.abs(V - Vb) <= 3 * s + 0.001)); chi = np.mean(((V - Vb) / s) ** 2)
    c3 = [abs(r['V'] - r['Vb']) < abs(r['V'] - r['Vr']) for r in rows if r['z'] == 0.5 + 0.5j]
    p3 = np.mean(np.abs(V - Vb)) < np.mean(np.abs(V - Vr)) and all(c3)
    print(f'\nP1 (>= 22/24 within 3 sigma + 0.001): {"pass" if n1 >= 22 else "FAIL"} ({n1}/24)')
    print(f'P2 (chi2/n <= 2.5): {"pass" if chi <= 2.5 else "FAIL"} ({chi:.2f})')
    print(f'P3: {"pass" if p3 else "FAIL"}  mean |V - V_beta| = {np.mean(np.abs(V - Vb)):.5f}, mean |V - V_reg| = '
          f'{np.mean(np.abs(V - Vr)):.5f}; z = 0.5+0.5i closer to V_beta in {sum(c3)}/8;  (mean |V - V*| = {np.mean(np.abs(V - Vs)):.5f})')
    for th in THETAS:
        for z in DIALS:
            sel = [i for i, r in enumerate(rows) if r['th'] == th and r['z'] == z]
            print(f'  theta={th} z={z!s:<10}: mean (V - V_beta)/sigma = {np.mean((V[sel] - Vb[sel]) / s[sel]):+.2f}')


if __name__ == '__main__':
    main(*sys.argv[1:3])
