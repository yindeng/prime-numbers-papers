"""Exp 133 analysis: measured V against the finite-x rule V_pred (pred133.txt), and grades P1-P3.
usage: python3 ana133.py <blind dir (registered N)> <exp130 dir> <blind dir (extended N, post hoc)>
Each dir holds plan.txt (e x0 N Y theta) and winsum outputs h<e>.*.  m and D are the measured region means (registered).
Also printed, not registered: V_pred with the first-order coprimality factor (q133 with Q133_BETA=1)."""
import os, sys, json
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../lib'))
from primelab import provenance_line
from primelab.zmeasure import Vstar
from primelab.winvar import detrended_V
from run133 import DIALS, lam_cache, line_sum

HERE = os.path.dirname(os.path.abspath(__file__))
CACHE = os.path.join(HERE, 'S133_cache.json')


def cells(d):
    out = []
    for e, x0, N, Y, th in (l.split() for l in open(os.path.join(d, 'plan.txt'))):
        x0, N, Y, th = float(x0), int(N), int(Y), float(th)
        L = np.log(x0 + N / 2)
        tot = open(os.path.join(d, f'h{e}.tot.txt')).read().split('\n')
        for k, z in enumerate(DIALS):
            a, b, s2 = map(float, tot[1 + k].split())
            W = np.fromfile(os.path.join(d, f'h{e}.Y{Y}.bin'), np.complex128).reshape(-1, 3)[:, k]
            if isinstance(z, float):
                W = W.real
            V, err, M = detrended_V(W, Y, s2 / N)
            out.append(dict(e=int(e), th=th, z=z, Y=Y, L=L, M=M, V=V, err=err, g=abs(complex(a, b) / N) ** 2 / (s2 / N)))
    return out


def predict(c, lam, cache):
    res = {}
    for beta in (False, True):
        key = f'{c["z"]}|{c["L"]:.12f}|{c["Y"]}|{int(beta)}'
        if key not in cache:
            S = line_sum(complex(c['z']), lam[str(c['z'])], c['L'], c['Y'], beta)
            cache[key] = [S[10 * c['Y']], S[20 * c['Y']], S[40 * c['Y']]]
            json.dump(cache, open(CACHE, 'w'), indent=0)
        s10, s20, s40 = cache[key]
        res[beta] = 1 - c['g'] * (1 + s20 + (s20 - s10))
    c['Vp'], c['Vb'] = res[False], res[True]
    c['Vs'] = float(Vstar(c['z'], complex(c['z']).conjugate(), np.log(c['Y']) / c['L']).real)
    return c


def show(title, cs):
    print(f'\n{title}')
    print('  height  theta  z           M        V_meas            V_pred   dev/sig  ok    V_pred(beta)  V*(theta_eff)')
    for c in cs:
        dev = c['V'] - c['Vp']; ok = abs(dev) <= 3 * c['err'] + 0.005; c['ok'] = ok
        print(f'  1e{c["e"]:<4d} {c["th"]:<5} {str(c["z"]):<10} {c["M"]:<8d} {c["V"]:.5f} +- {c["err"]:.5f}  {c["Vp"]:.5f}  '
              f'{dev / c["err"]:+6.2f}   {"pass" if ok else "FAIL"}  {c["Vb"]:.5f}       {c["Vs"]:.5f}')


def main(dblind, d130, dext):
    print(provenance_line())
    lam = lam_cache()
    cache = json.load(open(CACHE)) if os.path.exists(CACHE) else {}
    B = [predict(c, lam, cache) for c in cells(dblind)]
    O = [predict(c, lam, cache) for c in cells(d130)]
    E = [predict(c, lam, cache) for c in cells(dext)]
    show('BLIND (theta = 0.25, registered N)', B)
    show('NON-BLIND (exp 130 data, theta = 0.2, 0.3)', O)
    show('BLIND HEIGHTS, extended N (post hoc, not graded)', E)
    p1 = all(c['ok'] for c in B); n2 = sum(c['ok'] for c in O)
    allc = B + O
    dp = np.mean([abs(c['V'] - c['Vp']) for c in allc]); ds = np.mean([abs(c['V'] - c['Vs']) for c in allc])
    db = np.mean([abs(c['V'] - c['Vb']) for c in allc])
    print(f'\nP1 (all 12 blind cells within 3 sigma + 0.005): {"pass" if p1 else "FAIL"} ({sum(c["ok"] for c in B)}/12)')
    print(f'P2 (>= 27 of 30 exp-130 cells): {"pass" if n2 >= 27 else "FAIL"} ({n2}/30)')
    print(f'P3 (mean |V - V_pred| < mean |V - V*| over 42 cells): {"pass" if dp < ds else "FAIL"}  ({dp:.5f} vs {ds:.5f})')
    print(f'post hoc: mean |V - V_pred(beta)| = {db:.5f};  extended-N cells: mean |V - V_pred| = '
          f'{np.mean([abs(c["V"] - c["Vp"]) for c in E]):.5f}, with beta {np.mean([abs(c["V"] - c["Vb"]) for c in E]):.5f}, '
          f'mean |V - V*| = {np.mean([abs(c["V"] - c["Vs"]) for c in E]):.5f}')
    for name, cs in (('blind', B), ('exp130', O), ('extended', E)):
        for key in ('Vp', 'Vb'):
            chi = np.array([(c['V'] - c[key]) / c['err'] for c in cs])
            print(f'  {name:9s} {key}: mean (V - pred)/sigma = {chi.mean():+.2f}, chi2/n = {np.mean(chi ** 2):.2f}')


if __name__ == '__main__':
    main(*sys.argv[1:4])
