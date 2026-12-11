"""Exp 252 grading: observed tail counts vs models, registered verdicts P0-P5 (pred252.txt).
Usage: python3 grade252.py /path/to/t0.txt.gz > grade252_out.txt
Needs model252_tables.npz (model252.py) and census252_h{11..14}.txt (run252.sh)."""
import gzip, re, sys, os
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../lib'))
from primelab import provenance_line
from model252 import cells, HEIGHTS, D1_TOP

Z = np.load('model252_tables.npz')
TS, A, Q, CN = Z['ts'], Z['A'], Z['Q'], Z['Cn']
ZS = (3, 5, 7, 11, 13, 17, 19)


def lnP(model, t, L):
    """ln P(gap >= t | L) for array L."""
    L = np.asarray(L, float)
    if model == 'naive': return -t / L
    if model == 'parity': return (t / 2 - 1) * np.log1p(-2 / L)
    i = np.searchsorted(TS, t); assert TS[i] == t
    if model == 'M1': return -A[i] / L
    if model == 'M2': return -A[i] / L + 0.5 * (CN[i] - Q[i]) / L ** 2
    if model.startswith('sieve'):
        z = int(model[5:]); th = float(Z[f'sieve{z}_theta']); h = Z[f'sieve{z}_t{t}']
        q = 1 - th / L[:, None]; s = np.arange(h.size)[None, :]
        return np.log(np.sum(h[None, :] * q ** s, axis=1))
    raise ValueError(model)


MODELS = ['naive', 'parity', 'M1', 'M2'] + [f'sieve{z}' for z in ZS]


def model_count_range(model, t, u0, u1, n=2001):
    """sum over primes in [u0,u1) of P, primes with density 1/ln u (trapezoid in v = ln u)."""
    v = np.linspace(np.log(u0), np.log(u1), n)
    y = np.exp(v) / v * np.exp(lnP(model, t, v))
    return float(np.sum((y[1:] + y[:-1]) / 2 * np.diff(v)))


def read_oes(path):
    N = {}
    for line in gzip.open(path, 'rt'):
        m = re.match(r'\s*(\d+)\*?\s+\S+\s+(\d+)', line)
        if m: N[int(m.group(1))] = int(m.group(2))
    g = np.array(sorted(N)); c = np.array([N[k] for k in g])
    return lambda t: int(c[g >= t].sum())


def read_census(h):
    sub = {}
    for line in open(f'census252_h{h}.txt'):
        if line.startswith('S '):
            _, s, g, n = line.split(); sub.setdefault(int(s), {})[int(g)] = int(n)
    return sub


def main(oes_path):
    print(provenance_line())
    obs_D1 = read_oes(oes_path)
    census = {h: read_census(h) for h in HEIGHTS}
    rows = []
    for ds, beta, t in cells():
        if ds == 'D1':
            obs = obs_D1(t)
            mod = {m: model_count_range(m, t, 1e6, D1_TOP, 8001) for m in MODELS}
        else:
            h = int(ds[3:]); x = 10.0 ** h; sw = 1e10
            obs = sum(n for s in census[h].values() for g, n in s.items() if g >= t)
            mod = {m: sum(model_count_range(m, t, x + j * sw, x + (j + 1) * sw, 201) for j in range(10)) for m in MODELS}
        rows.append(dict(ds=ds, beta=beta, t=t, obs=obs, **mod))
    # table
    print("\nds      beta    t        obs      Rnaive  Rparity   R1      R2      lnR2   se    " +
          "  ".join(f"Rs{z}" for z in ZS))
    for r in rows:
        o = r['obs']; se = 1 / np.sqrt(o) if o > 0 else float('nan')
        R = {m: o / r[m] for m in MODELS}
        b = '  -  ' if r['beta'] is None else f"{r['beta']:.1f}"
        print(f"{r['ds']:7s} {b:5s} {r['t']:5d} {o:11d}  {R['naive']:7.4f} {R['parity']:7.4f} {R['M1']:7.4f} "
              f"{R['M2']:7.4f} {np.log(R['M2']) if o else float('nan'):+7.3f} {se:6.3f}  " +
              "  ".join(f"{R[f'sieve{z}']:6.3f}" for z in ZS))
    # verdicts
    graded = [r for r in rows if r['beta'] is not None and r['obs'] >= 30]
    lr = lambda r, m: np.log(r['obs'] / r[m])
    print("\nVERDICTS")
    p0 = [(r['ds'], r['t'], lr(r, 'M2')) for r in rows if r['ds'] != 'D1' and r['beta'] is None]
    print("P0", "PASS" if all(abs(v) <= 0.05 for *_, v in p0) else "FAIL", [f"{d}:{t}:{v:+.4f}" for d, t, v in p0])
    ok1 = True
    for h in HEIGHTS:
        g = [r for r in graded if r['ds'] == f'D2_{h}' and r['beta'] >= 0.2]
        rc = [r['obs'] / r['parity'] for r in g]
        ok1 &= all(v < 1 for v in rc) and all(a > b for a, b in zip(rc, rc[1:]))
        print(f"  P1 D2_{h}: Rc =", [f"{v:.3f}" for v in rc])
    print("P1", "PASS" if ok1 else "FAIL")
    g2 = [r for r in graded if r['beta'] >= 0.3]
    print("P2", "PASS" if all(r['obs'] / r['M1'] < 0.8 for r in g2) else "FAIL",
          [f"{r['ds']}:{r['t']}:{r['obs']/r['M1']:.3f}" for r in g2])
    d1 = [r for r in rows if r['ds'] == 'D1' and r['beta'] is None and r['t'] in (200, 400, 600, 800, 1000)]
    d2 = [r for r in graded if r['ds'] != 'D1' and r['beta'] >= 0.2]
    a = all(abs(lr(r, 'M2')) <= 0.405 for r in d1); frac = np.mean([abs(lr(r, 'M2')) <= 0.405 for r in d2])
    print("P3", "PASS" if (a and frac >= 0.8) else "FAIL", f"D1 all within: {a} {[f'{r['t']}:{lr(r,'M2'):+.3f}' for r in d1]};",
          f"D2 fraction within: {frac:.2f} of {len(d2)}")
    g4 = [r for r in graded if r['beta'] >= 0.2]
    bad = [f"{r['ds']}:{r['t']}" for r in g4 if not abs(lr(r, 'M2')) < abs(lr(r, 'M1'))]
    print("P4", "PASS" if not bad else "FAIL", f"{len(g4)-len(bad)}/{len(g4)}", bad)
    r1000 = [r for r in rows if r['ds'] == 'D1' and r['t'] == 1000][0]
    ratio = r1000['sieve19'] / r1000['sieve3']
    print("P5", "PASS" if not (1 / 1.5 <= ratio <= 1.5) else "FAIL", f"Sieve(19)/Sieve(3) at D1 t=1000: {ratio:.3f}")


if __name__ == '__main__':
    main(sys.argv[1])
