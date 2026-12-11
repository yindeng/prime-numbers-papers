"""Exp 133: V_pred for each (height, theta, dial) by the registered rule of pred133.txt.
usage: python3 run133.py <plan file: e x0 N Y theta>  <dir with h<e>.tot.txt | --sd>  [--beta]
  --sd: m and D from the Selberg–Delange densities instead of the measured totals (used for the blind predictions,
  committed before the new heights were measured).
  S(Q) from q133 (Q up to 40 Y); registered value uses Q_max = 20 Y plus the tail estimate S(20Y) - S(10Y)
  (a c/Q tail beyond 20 Y); S(40Y) is printed as a check of that estimate.
  --beta: post-hoc variant with the first-order coprimality factor (not registered)."""
import os, sys, json, subprocess
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../lib'))
from primelab import provenance_line
from primelab.zmeasure import Vstar
from sd133 import lambdas

HERE = os.path.dirname(os.path.abspath(__file__))
DIALS = [0.5, 1j, 0.5 + 0.5j]


def lam_cache():
    fn = os.path.join(HERE, 'lambda133.json')
    if os.path.exists(fn):
        return {k: [complex(*v) for v in vs] for k, vs in json.load(open(fn)).items()}
    out = {str(z): [complex(l) for l in lambdas(z)] for z in DIALS + [0.25, 1.0]}
    json.dump({k: [[c.real, c.imag] for c in v] for k, v in out.items()}, open(fn, 'w'), indent=1)
    return out


def sd_density(lam, z, L):
    return L ** (z - 1) * sum(l * (L ** -k + (z - 1 - k) * L ** (-k - 1)) for k, l in enumerate(lam))


def line_sum(z, lam, L, Y, beta):
    args = [os.path.join(HERE, 'q133'), f'{L:.17g}', str(Y), str(40 * Y), f'{z.real:.17g}', f'{z.imag:.17g}']
    args += [f'{v:.17g}' for l in lam for v in (l.real, l.imag)]
    env = dict(os.environ, Q133_BETA='1' if beta else '0')
    out = subprocess.run(args, capture_output=True, text=True, check=True, env=env).stdout
    return {int(a): float(b) for a, b in (l.split() for l in out.strip().split('\n'))}


def main(plan, d, beta=False):
    print(provenance_line())
    lam = lam_cache()
    for e, x0, N, Y, th in (l.split() for l in open(plan)):
        x0, N, Y, th = float(x0), int(N), int(Y), float(th)
        L = np.log(x0 + N / 2)
        tot = None if d == '--sd' else open(os.path.join(d, f'h{e}.tot.txt')).read().split('\n')
        for k, z in enumerate(DIALS):
            if tot:
                a, b, s2 = map(float, tot[1 + k].split())
                mm, D = complex(a, b) / N, s2 / N
            else:
                a2 = round(abs(z) ** 2, 12)
                mm, D = sd_density(lam[str(z)], z, L), sd_density(lam[str(1.0 if a2 == 1 else a2)], a2, L).real
            S = line_sum(complex(z), lam[str(z)], L, Y, beta)
            s10, s20, s40 = S[10 * Y], S[20 * Y], S[40 * Y]
            tail = s20 - s10
            g = abs(mm) ** 2 / D
            V = 1 - g * (1 + s20 + tail)
            Vs = float(Vstar(z, complex(z).conjugate(), np.log(Y) / L).real)
            print(f'h{e} theta={th} z={z}: Y={Y} |m|^2/D={g:.5f} S(10Y)={s10:.6f} S(20Y)={s20:.6f} S(40Y)={s40:.6f}'
                  f' tail={tail:.6f}  V_pred={V:.5f}  [V_pred(40Y,no tail)={1 - g * (1 + s40):.5f}]  V*(theta_eff)={Vs:.5f}', flush=True)


if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2], '--beta' in sys.argv)
