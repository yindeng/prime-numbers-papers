"""Exp 220: D4 (and B) statistics from run220 npz with three errors: delete-one N block (as exps 218-219), delete-one gap group
(sums of the kept groups rescaled by G/(G-1); diag unchanged), and their quadrature sum. Usage: python3 grade220.py [tags...]
(default: the three registered heights) -> printed; registered run also writes grade220_out.txt"""
import os, sys, math
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '../../lib'))
from primelab import provenance_line
BANDG = [('[0,.1)', 0, 2), ('[.1,.2)', 2, 4), ('[.2,.3)', 4, 6), ('[.3,.4)', 6, 8), ('[.4,.5)', 8, 10)]
L218 = slice(4, 7)                         # d/N1 in (0.01, 0.1] (exp 218's lobe)
L219 = slice(3, 7)                         # d/N1 in (0.005, 0.1] (exp 219's lobe)
def stat(a, d):
    """a[bands, bins, (M4N, Q, M173)] summed, d = diag. -> named vector."""
    D4 = 2 * (a[..., 0] - a[..., 1]) / d; B = 2 * (a[..., 2] - a[..., 0]) / d
    v = {}
    for i, x in enumerate(D4.sum(0)): v[f'TOTAL bin{i}'] = x
    for i, x in enumerate(D4[:6].sum(0)): v[f'LOW bin{i}'] = x
    for i, x in enumerate(B.sum(0)): v[f'B bin{i}'] = x
    v['TOTAL all d'] = D4.sum(); v['LOW all d'] = D4[:6].sum(); v['UP all d'] = D4[6:].sum()
    v['lobe219'] = D4[:, L219].sum(); v['lobe218'] = D4[:, L218].sum()
    for bn, b0, b1 in BANDG: v[f'lobe218 {bn}'] = D4[b0:b1, L218].sum(); v[f'B218 {bn}'] = B[b0:b1, L218].sum()
    return v
def analyse(tag):
    r = np.load(os.path.join(HERE, f'run220_{tag}.npz')); acc = r['acc']; db = r['diagb']; G, NB = acc.shape[:2]
    tot = acc.sum((0, 1)); full = stat(tot, db.sum()); keys = list(full)
    vec = lambda v: np.array([v[k] for k in keys])
    blk = acc.sum(0); grp = acc.sum(1)
    rb = np.array([vec(stat(tot - blk[b], db.sum() - db[b])) for b in range(NB)])
    rg = np.array([vec(stat((tot - grp[k]) * G / (G - 1), db.sum())) for k in range(G)])
    sb = np.sqrt((NB - 1) / NB * ((rb - rb.mean(0)) ** 2).sum(0)); sg = np.sqrt((G - 1) / G * ((rg - rg.mean(0)) ** 2).sum(0))
    return r, keys, vec(full), sb, sg, np.hypot(sb, sg)
def check219(r):
    p = os.path.join(HERE, f'../exp219_gap_scaling/run219_{int(r["N1"])}.npz')
    if not os.path.exists(p): return 'no exp 219 file'
    from primelab.paracount import I
    z = np.load(p)['acc'][..., [I['M4N'], I['Q'], I['M173']]]; mine = r['acc'].sum(0)
    return f'max |N-block sums - exp 219| / max = {np.abs(mine - z).max() / np.abs(z).max():.1e}'
if __name__ == '__main__':
    tags = sys.argv[1:] or ['500000', '1000000', '2000000']; out = [provenance_line()]; R = {}
    for t in tags:
        r, keys, f, sb, sg, sc = analyse(t); R[t] = dict(zip(keys, zip(f, sb, sg, sc))); nb = len(r['fr']) - 1
        out.append(f'N1 = {int(r["N1"]):.0e} (z = {int(r["z"])}); {check219(r)}; columns: value, se N-block, se gap-group, combined')
        for k in keys:
            v, b, g, c = R[t][k]; out.append(f'  {k:22s} {v:+.5f}  {b:.5f}  {g:.5f}  {c:.5f}')
        T = np.array([R[t][f'TOTAL bin{i}'] for i in range(nb)])
        out.append(f'  chi2/dof of TOTAL bins against 0: N-block {((T[:, 0] / T[:, 1]) ** 2).mean():.1f}, combined {((T[:, 0] / T[:, 3]) ** 2).mean():.2f} (dof {nb})')
    txt = '\n'.join(out); print(txt)
    if not sys.argv[1:]: open(os.path.join(HERE, 'grade220_out.txt'), 'w').write(txt + '\n')
