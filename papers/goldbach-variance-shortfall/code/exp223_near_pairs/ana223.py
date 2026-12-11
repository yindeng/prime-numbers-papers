"""Exp 223: measured D4 against the far-only (exp 222) and far + near predictions, per region and d bin, with a
20-block N jackknife of the remainder R = D4 - pred (R per block computed with that block's own diagonal; the jackknife
deletes one block from numerator and diagonal). Measured counts: exp 222 (run222_{N1}.npz) or exp 220 (run220_{N1}.npz,
summed over gap groups). Usage: python3 ana223.py N1 [N1 ...] -> printed (and ana223_out.txt with --save)"""
import os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '../../lib'))
from primelab import provenance_line
from primelab.paracount import I
SRC = {4000000: ('exp222_pair_predict', 'run222_4000000.npz')}
def measured(N1):
    if N1 in SRC:
        r = np.load(os.path.join(HERE, '..', *SRC[N1])); a = r['acc']; ix = (I['M4N'], I['Q'], I['M173'])
        return a[..., ix[0]], a[..., ix[1]], a[..., ix[2]], r['diagb'], str(r['provenance'])
    for d in ('exp220_gap_groups', 'exp223_near_pairs'):
        f = os.path.join(HERE, '..', d, f'run{d[3:6]}_{N1}.npz')
        if os.path.exists(f):
            r = np.load(f); a = r['acc'];
            if a.ndim == 5: a = a.sum(0)                      # exp 220: (group, block, band, bin, [M4N, Q, M173])
            if a.shape[-1] == 3: return a[..., 0], a[..., 1], a[..., 2], r['diagb'], str(r['provenance'])
            return a[..., I['M4N']], a[..., I['Q']], a[..., I['M173']], r['diagb'], str(r['provenance'])
    raise FileNotFoundError(N1)
REGS = (('TOTAL', slice(None)), ('LOW', slice(0, 6)), ('UP', slice(6, None)))
def analyse(N1, tag=None):
    m4, q, m173, db, mprov = measured(N1); t = np.load(os.path.join(HERE, f'terms223_{tag or N1}.npz')); nb = len(db)
    far = {'TOTAL': t['far_TOTAL'], 'UP': t['far_UP']}; near = {'TOTAL': t['near_TOTAL'], 'UP': t['near_UP']}
    far['LOW'] = far['TOTAL'] - far['UP']; near['LOW'] = near['TOTAL'] - near['UP']
    lines = [f'N1 = {N1}: measured {mprov}; terms {t["provenance"]}', '  per d bin: D4 | far | far+near | B ; remainder R = D4 - (far+near), jackknife se']
    out = {}
    for k, s in REGS:
        num4 = 2 * (m4[:, s] - q[:, s]).sum(1); numB = 2 * (m173[:, s] - m4[:, s]).sum(1)   # (block, bin)
        F, Nn = -2 * far[k], -2 * near[k]
        dg = db.sum(); D4 = num4.sum(0) / dg; pf = F.sum(0) / dg; pfn = (F + Nn).sum(0) / dg; B = numB.sum(0) / dg
        Rn = num4 - F - Nn
        def jk(x):                                          # x: (block, bin) numerators; ratio to diag, delete-one
            tot = x.sum(0); th = np.array([(tot - x[b]) / (dg - db[b]) for b in range(nb)])
            return np.sqrt((nb - 1) / nb * ((th - th.mean(0)) ** 2).sum(0))
        se = jk(Rn); seall = jk(Rn.sum(1, keepdims=True))[0]; seD4 = jk(num4)
        R = D4 - pfn
        lines.append(f'  {k:5s} ' + '  '.join(f'{a:+.4f}|{b:+.4f}|{c:+.4f}|{d:.4f}' for a, b, c, d in zip(D4, pf, pfn, B)))
        lines.append(f'        R  ' + ' '.join(f'{x:+.4f}' for x in R) + f'  all d {R.sum():+.4f} +- {seall:.4f}')
        lines.append(f'        se ' + ' '.join(f'{x:.4f}' for x in se) + f'  (se of D4 itself: ' + ' '.join(f'{x:.4f}' for x in seD4) + ')')
        lines.append(f'        D4 - far, all d {D4.sum() - pf.sum():+.4f}; near, all d {pfn.sum() - pf.sum():+.4f}; B all d {B.sum():.4f}')
        out[k] = dict(D4=D4, far=pf, farnear=pfn, B=B, R=R, se=se, seall=seall, D173=D4 + B, seD4all=jk(num4.sum(1, keepdims=True))[0])
    return lines, out
if __name__ == '__main__':
    args = [a for a in sys.argv[1:] if not a.startswith('--')]; allines = [provenance_line()]; summ = []
    for a in args:
        n, _, tag = a.partition(':'); L, o = analyse(int(float(n)), tag or None); allines += L
        for k in ('TOTAL', 'LOW', 'UP'):
            v = o[k]; summ.append(f'  {n:>8s} {k:5s}  shortfall D173 {v["D173"].sum():+.4f}  = B {v["B"].sum():+.4f}'
                                 f'  + far {v["far"].sum():+.4f}  + near {v["farnear"].sum() - v["far"].sum():+.4f}'
                                 f'  + remainder {v["R"].sum():+.4f} +- {v["seall"]:.4f}   (D4 {v["D4"].sum():+.4f} +- {v["seD4all"]:.4f})')
    allines += ['All-d accounting (units of the diagonal; D173 = B + D4, D4 = far + near + remainder):'] + summ
    txt = '\n'.join(allines); print(txt)
    if '--save' in sys.argv: open(os.path.join(HERE, 'ana223_out.txt'), 'w').write(txt + '\n')
