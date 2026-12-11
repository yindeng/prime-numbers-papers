"""Exp 253 grading: M2 (exp 252) and M3 = M2 - K3/(6 L^3) on exp 252's cells; verdicts P0-P4.
Usage: python3 grade253.py /path/to/t0.txt.gz > grade253_out.txt
Needs k3_253.txt (compute253.py) and exp 252's census files (data, read only)."""
import os, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../lib'))
from primelab import provenance_line
from primelab.gaptail import singular_tables, cumulant_sums, model_count_range, read_oes, read_census

E252 = os.path.join(os.path.dirname(os.path.abspath(__file__)), '../exp252_gap_tail_model')
HEIGHTS = (11, 12, 13, 14)
BETAS = (0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7)
D1_TOP = 4e18


def even_near(v): return int(2 * round(v / 2))


def cells():  # exp 252's cells (pred252.txt / model252.cells), restated
    out = [('D1', b, even_near(b * np.log(D1_TOP) ** 2)) for b in BETAS]
    out += [('D1', None, t) for t in (100, 200, 400, 600, 800, 1000, 1200, 1300)]
    for h in HEIGHTS:
        L = h * np.log(10)
        out += [(f'D2_{h}', b, even_near(b * L * L)) for b in BETAS]
        out += [(f'D2_{h}', None, t) for t in (10, 20, 40)]
    return out


C2, C3, ks, S2, S3 = singular_tables(1500, 1500, 2 * 10**8)
TS, A, Q, CN = cumulant_sums(ks, S2, S3)
K3T = {}
for line in open('k3_253.txt'):
    if not line.startswith('#'):
        f = line.split(); K3T[int(f[0])] = float(f[4])


def lnP(model):
    def f(t, L):
        L = np.asarray(L, float); i = np.searchsorted(TS, t); assert TS[i] == t
        v = -A[i] / L + 0.5 * (CN[i] - Q[i]) / L ** 2
        if model == 'M3': v = v - K3T[t] / (6 * L ** 3)
        return v
    return f


def main(oes):
    print(provenance_line())
    obs1 = read_oes(oes)
    cen = {h: read_census(os.path.join(E252, f'census252_h{h}.txt')) for h in HEIGHTS}
    rows = []
    for ds, beta, t in cells():
        if ds == 'D1':
            obs = obs1(t); m = {M: model_count_range(lnP(M), t, 1e6, D1_TOP, 8001) for M in ('M2', 'M3')}; Lref = np.log(D1_TOP)
        else:
            h = int(ds[3:]); x = 10.0 ** h; Lref = h * np.log(10)
            obs = sum(n for s in cen[h].values() for g, n in s.items() if g >= t)
            m = {M: sum(model_count_range(lnP(M), t, x + j * 1e10, x + (j + 1) * 1e10, 201) for j in range(10)) for M in ('M2', 'M3')}
        i = np.searchsorted(TS, t)
        k2h = 0.5 * (CN[i] - Q[i]) / Lref ** 2; k3s = K3T[t] / (6 * Lref ** 3)
        rows.append(dict(ds=ds, beta=beta, t=t, obs=obs, M2=m['M2'], M3=m['M3'], k2h=k2h, k3s=k3s))
    print("\nds      beta    t        obs      R2      R3     lnR2    lnR3    se   kappa2/2  kappa3/6")
    for r in rows:
        o = r['obs']; b = '  -  ' if r['beta'] is None else f"{r['beta']:.1f}"
        if o == 0:
            print(f"{r['ds']:7s} {b:5s} {r['t']:5d} {o:11d}   (no events)"); continue
        print(f"{r['ds']:7s} {b:5s} {r['t']:5d} {o:11d}  {o/r['M2']:6.4f} {o/r['M3']:6.4f} {np.log(o/r['M2']):+7.3f} "
              f"{np.log(o/r['M3']):+7.3f} {1/np.sqrt(o):5.3f} {r['k2h']:+8.3f} {r['k3s']:+8.3f}")
    graded = [r for r in rows if r['beta'] is not None and r['obs'] >= 30]
    l = lambda r, M: np.log(r['obs'] / r[M])
    print("\nVERDICTS")
    neg = [t for t, v in K3T.items() if 20 <= t <= 1300 and v <= 0]
    print("P0", "PASS" if not neg else "FAIL", f"K3 > 0 for t = 20..1300 (non-positive at {neg[:10]})")
    p1 = [r for r in rows if r['ds'] != 'D1' and r['beta'] is None]
    ok = all(abs(l(r, 'M3')) < abs(l(r, 'M2')) and abs(l(r, 'M3')) <= 0.010 for r in p1)
    print("P1", "PASS" if ok else "FAIL", [f"{r['ds']}:{r['t']}:{l(r,'M2'):+.4f}->{l(r,'M3'):+.4f}" for r in p1])
    d1 = [r for r in rows if r['ds'] == 'D1' and r['beta'] is None and r['t'] in (200, 400, 600, 800, 1000)]
    d2 = [r for r in graded if r['ds'] != 'D1' and r['beta'] >= 0.2]
    a = all(abs(l(r, 'M3')) <= 0.20 for r in d1); frac = np.mean([abs(l(r, 'M3')) <= 0.20 for r in d2])
    print("P2", "PASS" if a and frac >= 0.8 else "FAIL", f"D1: {[f'{r['t']}:{l(r,'M3'):+.3f}' for r in d1]};",
          f"D2 within 0.20: {sum(abs(l(r,'M3')) <= 0.20 for r in d2)}/{len(d2)} = {frac:.2f}")
    g = [r for r in graded if r['beta'] >= 0.2]
    nb = sum(abs(l(r, 'M3')) < abs(l(r, 'M2')) for r in g)
    print("P3", "PASS" if nb >= 21 else "FAIL", f"{nb}/{len(g)} closer",
          [f"{r['ds']}:{r['t']}" for r in g if not abs(l(r, 'M3')) < abs(l(r, 'M2'))])
    g4 = [r for r in graded if r['beta'] <= 0.5]
    bad = [f"{r['ds']}:{r['t']}" for r in g4 if not abs(r['k3s']) < abs(r['k2h'])]
    print("P4", "PASS" if not bad else "FAIL", f"{len(g4)-len(bad)}/{len(g4)}", bad)


if __name__ == '__main__':
    main(sys.argv[1])
