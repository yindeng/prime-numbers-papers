"""Exp 190 analysis/grading. Reads run190_TAG*.npz (per-n rows W_meas, Bt_meas, W_model, Bt_model, diag; packed here into 400
contiguous blocks and written to run190_TAG_blocks.npz) or, with --blocks, that file.
Per configuration kind_step_nl: D = (model - meas)/diag and its within-label (W) and between-label (Bt) parts, D = D_W + D_Bt.
d = D of the sums' Z split (step 0: random labels, no offsets). The exact-coincidence rule of exp 188 (post hoc there):
pairs whose crossed links coincide contribute Goldbach's rate, all others the opposite rate, so with within-label share
f = 1/nl:  D_W = f d;  D_Bt = (1 - f) d for step 0 (between-label pairs still coincide) and -(1 - f) d for offset classes;
for mode 'one' rows (no split) D = (2f - 1) d. Joint 20-block jackknife (same n in every configuration).
Registered criteria when TAG = reg (pred190.txt). Usage: python3 grade190.py TAG [--blocks] -> grade190_TAG_out.txt"""
import os, sys, math, glob
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); NB = 20; NBLK = 400

def load(tag, blocks):
    if blocks:
        z = np.load(os.path.join(HERE, f'run190_{tag}_blocks.npz'))
        return {k: z[k] for k in z.files if k.startswith(('sum_', 'diff_'))}, [str(x) for x in z['provenance']], z['n0']
    R, prov, n0 = {}, set(), None
    for f in sorted(glob.glob(os.path.join(HERE, f'run190_{tag}*.npz'))):
        if f.endswith('_blocks.npz'): continue
        z = np.load(f); prov.add(str(z['provenance'])); n0 = z['n0']
        for k in z.files:
            if k.startswith(('sum_', 'diff_')):
                r = z[k]; R[k] = np.array([r[i].sum(0) for i in np.array_split(np.arange(len(r)), NBLK)])
    np.savez(os.path.join(HERE, f'run190_{tag}_blocks.npz'), provenance=sorted(prov), n0=n0, **R)
    return R, sorted(prov), n0

def jk(fn, *Xs):
    idx = np.array_split(np.arange(len(Xs[0])), NB); tot = [X.sum(0) for X in Xs]
    v = fn(*tot); vs = np.array([fn(*[t - X[i].sum(0) for t, X in zip(tot, Xs)]) for i in idx])
    return v, math.sqrt((NB - 1) / NB * ((vs - vs.mean())**2).sum())

D = lambda t: (t[2] + t[3] - t[0] - t[1]) / t[4]
DW = lambda t: (t[2] - t[0]) / t[4]
DB = lambda t: (t[3] - t[1]) / t[4]
fmt = lambda v, s: f'{v:+.4f} +- {s:.4f}'
st_nl = lambda k: (int(k.split('_')[1]), int(k.split('_')[2]))
is_split = lambda X: np.any(X[:, 1] != 0)

def rule(k, X, d_fn):
    """functions of (arm totals, Z totals) giving residuals from the rule: total, W, Bt"""
    step, nl = st_nl(k); f = 1.0 / nl; sg = 1.0 if step == 0 else -1.0
    rt = lambda a, g: D(a) - (f + sg * (1 - f)) * d_fn(g)
    rw = lambda a, g: DW(a) - f * d_fn(g)
    rb = lambda a, g: DB(a) - sg * (1 - f) * d_fn(g)
    return rt, rw, rb

if __name__ == '__main__':
    tag = sys.argv[1]; R, prov, n0 = load(tag, '--blocks' in sys.argv)
    out = prov + [f'sampled n: {int(n0[0])} .. {int(n0[-1])}, {len(n0)} per configuration; D = (model - meas)/diag = D_W + D_Bt', '']
    keys = sorted(R, key=lambda k: (k.split('_')[0] != 'sum', st_nl(k)[0] != 0, st_nl(k)[1], st_nl(k)[0]))
    for k in keys:
        X = R[k]; line = f'{k:13s} D {fmt(*jk(D, X))}'
        if is_split(X): line += f'   within {fmt(*jk(DW, X))}   between {fmt(*jk(DB, X))}'
        out.append(line)
    out.append('')
    for kind in ('sum', 'diff'):
        z = f'{kind}_0_2'
        if z not in R: continue
        out.append(f'{kind}: residuals from the rule (d = D of {z})')
        for k in keys:
            if not k.startswith(kind + '_'): continue
            rt, rw, rb = rule(k, R[k], D)
            line = f'  {k:13s} total {fmt(*jk(rt, R[k], R[z]))}'
            if is_split(R[k]): line += f'   within {fmt(*jk(rw, R[k], R[z]))}   between {fmt(*jk(rb, R[k], R[z]))}'
            out.append(line)
    if tag == 'reg':
        z = R['sum_0_2']; d0, s0 = jk(D, z)
        off_arms = [k for k in ('sum_6_2', 'sum_210_2', 'sum_2_3', 'sum_30_3') if k in R]
        def pooled(fn_of_k):
            return jk(lambda *T: np.mean([fn_of_k(k)(a, T[-1]) for k, a in zip(off_arms, T[:-1])]), *[R[k] for k in off_arms], z)
        out += ['', f'P1 Goldbach (Z split) D = d = {fmt(d0, s0)} > 3 se: {"pass" if d0 > 3 * s0 else "FAIL"}']
        c, sc = jk(lambda t: DB(t) - DW(t), z)
        out.append(f'P2 control, Z split: between - within = {fmt(c, sc)} within 2 se of 0: {"pass" if abs(c) <= 2 * sc else "FAIL"}')
        rb, srb = pooled(lambda k: rule(k, R[k], D)[2])
        b, sb = pooled(lambda k: (lambda a, g: DB(a)))
        if abs(rb) <= 2 * srb and b < -2 * sb: dec = 'flip confirmed (between-class pairs at minus Goldbach\'s rate)'
        elif abs(b) <= 2 * sb and rb > 3 * srb: dec = 'fade without flip (between-class pairs contribute ~0)'
        elif b > 2 * sb: dec = 'kept (between-class pairs keep a shortfall)'
        else: dec = 'undecided'
        out.append(f'P3 (decision) offset arms pooled: between D_Bt = {fmt(b, sb)}; residual from -(1-f) d = {fmt(rb, srb)} '
                   f'({rb / srb:+.1f} se) -> {dec}')
        rw, srw = pooled(lambda k: rule(k, R[k], D)[1])
        out.append(f'P4 offset arms pooled: within residual D_W - f d = {fmt(rw, srw)} within 2 se: {"pass" if abs(rw) <= 2 * srw else "FAIL"}')
        if 'sum_2_1001' in R:
            r5, s5 = jk(rule('sum_2_1001', R['sum_2_1001'], D)[0], R['sum_2_1001'], z)
            out.append(f'P5 f ~ 0 (step 2, 1001 classes): D - (2f-1) d = {fmt(r5, s5)} within 2 se: {"pass" if abs(r5) <= 2 * s5 else "FAIL"}')
        p6 = []
        if 'diff_0_2' in R:
            dd, sdd = jk(D, R['diff_0_2']); p6.append(abs(dd) <= 3 * sdd); out.append(f'P6a differences Z split: D = {fmt(dd, sdd)}')
        if 'diff_6_2' in R:
            db, sdb = jk(DB, R['diff_6_2']); p6.append(abs(db) <= 3 * sdb); out.append(f'P6b differences step 6: between = {fmt(db, sdb)}')
        out.append(f'P6 differences within 3 se of 0: {sum(p6)}/{len(p6)} -> {"pass" if all(p6) else "FAIL"}')
    fn = os.path.join(HERE, f'grade190_{tag}_out.txt'); open(fn, 'w').write('\n'.join(out) + '\n'); print('\n'.join(out))
