"""Exp 210 grading. Usage: python3 grade210.py OUTTAG TAG_LO TAG_HI Z1,Z2,...  -> grade210_OUTTAG_out.txt
Reads run210_{TAG}_z{z}.npz for both heights. Per height and z: B in TOTAL, UP, LOW (primelab.bsample.b_parts).
Within a height (one shared gap sample): B(z) / B(zmax) and B(z) - B(zmax), jackknifed directly over the shared groups.
Across heights (independent samples): R(z) = B_hi(z) / B_lo(z), and the same for the z-dependent part B(z) - B(zmax),
with the two jackknife errors in quadrature."""
import os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '../../lib'))
from primelab.paracount import jk
from primelab.bsample import b_parts, b_num, b_den, b_masks

KEYS = ('TOTAL', 'UP', 'LOW')

def load(tag, z):
    return np.load(os.path.join(HERE, f'run210_{tag}_z{z}.npz'))

def jk_fn(f, cols):
    """value of f(sums) and its delete-one-group jackknife se; cols: list of arrays over groups."""
    S = [c.sum() for c in cols]; G = len(cols[0]); th = f(*S)
    t = np.array([f(*[s - c[j] for s, c in zip(S, cols)]) for j in range(G)])
    return th, float(np.sqrt((G - 1) / G * ((t - t.mean()) ** 2).sum()))

def within(a, b, key):
    """B_a / B_b and B_a - B_b for two runs on the same gap sample (same groups)."""
    assert int(a['seed']) == int(b['seed']) and float(a['gfrac']) == float(b['gfrac']) and int(a['N2']) == int(b['N2'])
    m = b_masks(a)[key]
    na, nb_ = b_num(a['acc'], m), b_num(b['acc'], m); da, db = b_den(a), b_den(b)
    ratio = jk_fn(lambda x, y, u, v: (x / u) / (y / v), [na, nb_, da, db])
    diff = jk_fn(lambda x, y, u, v: x / u - y / v, [na, nb_, da, db])   # sum(den) = diag f / 2, so x / u is B
    return ratio, diff

def qratio(a, b):
    (x, sx), (y, sy) = a, b
    r = y / x; return r, abs(r) * np.hypot(sx / x, sy / y)

def grade(tag_lo, tag_hi, zs):
    zmax = max(zs); res = {}
    for t in (tag_lo, tag_hi):
        for z in zs:
            res[t, z] = b_parts(load(t, z))
    W = {}
    for t in (tag_lo, tag_hi):
        ref = load(t, zmax)
        for z in zs:
            if z != zmax:
                for k in KEYS: W[t, z, k] = within(load(t, z), ref, k)
    return res, W

if __name__ == '__main__':
    outtag, tlo, thi = sys.argv[1:4]; zs = [int(x) for x in sys.argv[4].split(',')]; zmax = max(zs)
    res, W = grade(tlo, thi, zs)
    lines = []; say = lines.append
    for t in (tlo, thi):
        for z in zs:
            r = load(t, z)
            say(f'run210_{t}_z{z}.npz: {str(r["provenance"])}; N in [{int(r["N1"])}, {int(r["N2"])}), gfrac {float(r["gfrac"])}, '
                f'seed {int(r["seed"])}, gaps {int(r["ngaps_done"])}/{int(r["ngaps"])}, diag {float(r["diag"]):.6e}')
    say('\nB by z (jackknife over 40 gap groups):')
    say(f'  {"z":>3s}  ' + '  '.join(f'{k + " " + h:>22s}' for k in KEYS for h in ('lo', 'hi')))
    for z in zs:
        say(f'  {z:3d}  ' + '  '.join(f'{res[t, z][k][0][0]:+.5f} ± {res[t, z][k][0][1]:.5f}'.rjust(22) for k in KEYS for t in (tlo, thi)))
    say(f'\nheight ratio R(z) = B_hi / B_lo (independent samples, quadrature):')
    for z in zs:
        say(f'  z = {z:3d}  ' + '  '.join(f'{k} {qratio(res[tlo, z][k][0], res[thi, z][k][0])[0]:.4f} ± {qratio(res[tlo, z][k][0], res[thi, z][k][0])[1]:.4f}' for k in KEYS))
    say(f'\nwithin a height, against z = {zmax} (shared sample, direct jackknife): B(z)/B({zmax}) and B(z) - B({zmax})')
    for t in (tlo, thi):
        for z in zs:
            if z == zmax: continue
            say(f'  {t} z = {z:3d}  ' + '  '.join(f'{k} {W[t, z, k][0][0]:.4f} ± {W[t, z, k][0][1]:.4f} ({W[t, z, k][1][0]:+.5f} ± {W[t, z, k][1][1]:.5f})' for k in KEYS))
    say(f'\nheight ratio of the z-dependent part [B(z) - B({zmax})]_hi / [..]_lo:')
    for z in zs:
        if z == zmax: continue
        say(f'  z = {z:3d}  ' + '  '.join(f'{k} {qratio(W[tlo, z, k][1], W[thi, z, k][1])[0]:.3f} ± {qratio(W[tlo, z, k][1], W[thi, z, k][1])[1]:.3f}' for k in KEYS))
    txt = '\n'.join(lines); print(txt); open(os.path.join(HERE, f'grade210_{outtag}_out.txt'), 'w').write(txt + '\n')
