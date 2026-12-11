"""Exp 227: the shortfall account pooled over bands. Per band [N1, 1.1 N1) and region (TOTAL: near prime p < N/2, far
window (N/2, N); UP: p >= 0.3N, window (N/2, 0.7N]; LOW: p < 0.3N, window (0.7N, N)), all d:
  D173 (shortfall) = B (HL's 4-point term) + far + near + R        (primelab.pairterms.band_accounting; exp 223's split)
  steady = closed-form long-range part (primelab.windowvar.steady, e from 3000 zeros); lag = far - steady.
Pooled over the 12 new bands, the 6 earlier bands and all 18 (plain means; se_jk = sqrt(sum se^2)/n from the per-band
20-block jackknives, se_sc = sd/sqrt(n) from the scatter). Then grades pred227.txt.
Usage: python3 pool227.py -> pool227_out.txt"""
import os, sys, glob
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '../../lib'))
from primelab import provenance_line
from primelab.paracount import I
from primelab.pairterms import band_accounting
from primelab.windowvar import steady
gam = np.load(os.path.join(HERE, '../exp193_zeros_dial/zeros193.npy'))
OLD = {500000: ('../exp220_gap_groups/run220_500000.npz', '../exp223_near_pairs/terms223_500000.npz'),
       1000000: ('../exp220_gap_groups/run220_1000000.npz', '../exp223_near_pairs/terms223_1000000.npz'),
       2000000: ('../exp220_gap_groups/run220_2000000.npz', '../exp223_near_pairs/terms223_2000000.npz'),
       3000000: ('../exp223_near_pairs/run223_3000000.npz', '../exp223_near_pairs/terms223_3000000.npz'),
       4000000: ('../exp222_pair_predict/run222_4000000.npz', '../exp223_near_pairs/terms223_4000000.npz'),
       6000000: ('../exp226_shortfall_forecast/run226_6000000.npz', 'terms227_6000000.npz')}
NEW = [550000, 605000, 665500, 732050, 805256, 885780, 1100000, 1210000, 1331000, 1464100, 1610510, 1771562]
REG = {'TOTAL': (slice(None), (0.5, 1.0)), 'UP': (slice(6, None), (0.5, 0.7)), 'LOW': (slice(0, 6), None)}  # LOW steady = TOTAL - UP

def counts(f):
    r = np.load(os.path.join(HERE, f)); a = r['acc']
    if a.ndim == 5: a = a.sum(0)                                   # exp 220: (group, block, band, bin, [M4N, Q, M173])
    if a.shape[-1] == 3: m4, q, m173 = a[..., 0], a[..., 1], a[..., 2]
    else: m4, q, m173 = a[..., I['M4N']], a[..., I['Q']], a[..., I['M173']]
    return m4, q, m173, r['diagb'], str(r['provenance'])

def band(N1, fc, ft):
    m4, q, m173, db, prov = counts(fc); t = np.load(os.path.join(HERE, ft)); N2 = N1 + N1 // 10
    far = {'TOTAL': t['far_TOTAL'], 'UP': t['far_UP']}; near = {'TOTAL': t['near_TOTAL'], 'UP': t['near_UP']}
    far['LOW'] = far['TOTAL'] - far['UP']; near['LOW'] = near['TOTAL'] - near['UP']
    out = {}
    for k, (s, w) in REG.items():
        o = band_accounting(m4[:, s].sum(1), q[:, s].sum(1), m173[:, s].sum(1), db, far[k], near[k])
        if k == 'LOW':      # LOW's far pairs (m in (N/2, u), u in (0.7N, N)) are not the pairs inside one window: TOTAL - UP
            fs, e = out['TOTAL']['steady'] - out['UP']['steady'], float('nan')
        else: fs, e = steady(N1, N2, *w, gam=gam)
        out[k] = dict(D173=o['D173'].sum(), B=o['B'].sum(), D4=o['D4'].sum(), far=o['far'].sum(), near=o['near'].sum(),
                      R=o['R'].sum(), seR=o['se_R_all'], seD4=o['se_D4_all'], steady=fs, e=e, lag=o['far'].sum() - fs)
    return out, prov, str(t['provenance'])

def pool(rows, key):
    v = np.array([r[key] for r in rows]); return v.mean(), v.std(ddof=1) / np.sqrt(len(v)) if len(v) > 1 else np.nan
def se_jk(rows, key): return np.sqrt(sum(r[key] ** 2 for r in rows)) / len(rows)

def main():
    out = [provenance_line()]
    data = {}; miss = []
    for N1, (fc, ft) in OLD.items():
        if os.path.exists(os.path.join(HERE, fc)) and os.path.exists(os.path.join(HERE, ft)): data[N1] = band(N1, fc, ft) + ('old',)
        else: miss.append(N1)
    extra = sorted(int(os.path.basename(f)[7:-4]) for f in glob.glob(os.path.join(HERE, 'run227_*.npz')) if 'ckpt' not in f)
    for N1 in extra:
        fc, ft = f'run227_{N1}.npz', f'terms227_{N1}.npz'
        if os.path.exists(os.path.join(HERE, ft)): data[N1] = band(N1, fc, ft) + ('new' if N1 in NEW else 'extra',)
        else: miss.append(N1)
    if miss: out.append(f'missing (not pooled): {miss}')
    out.append('Per band, all d, units of the diagonal.  D173 = B + far + near + R;  lag = far - steady')
    for k in REG:
        out.append(f'  {k}: N1 | D173 | B | far | near | R +- se_jk | D4 = D173-B +- se_jk | steady (e) | lag | set')
        for N1 in sorted(data):
            r = data[N1][0][k]; out.append(f'  {N1:>8d} | {r["D173"]:+.4f} | {r["B"]:.4f} | {r["far"]:+.4f} | {r["near"]:+.4f} | {r["R"]:+.4f} +- {r["seR"]:.4f}'
                                          f' | {r["D4"]:+.4f} +- {r["seD4"]:.4f} | {r["steady"]:+.4f} ({r["e"]:.3f}) | {r["lag"]:+.4f} | {data[N1][3]}')
    sets = {'new (12)': [n for n in sorted(data) if data[n][3] == 'new'], 'old (6)': [n for n in sorted(data) if data[n][3] == 'old']}
    sets['new + old'] = sets['new (12)'] + sets['old (6)']
    if any(data[n][3] == 'extra' for n in data): sets['all available'] = sorted(data)
    P = {}
    for k in REG:
        out.append(f'Pooled {k} (mean; se_jk from per-band jackknives; se_sc from scatter):')
        for name, ns in sets.items():
            if len(ns) < 2: continue
            rows = [data[n][0][k] for n in ns]
            mR, scR = pool(rows, 'R'); jR = se_jk(rows, 'seR'); mD4, scD4 = pool(rows, 'D4'); jD4 = se_jk(rows, 'seD4')
            mS, _ = pool(rows, 'steady'); mN, _ = pool(rows, 'near'); mL, scL = pool(rows, 'lag'); mB, _ = pool(rows, 'B'); mF, _ = pool(rows, 'far')
            se = max(jD4, scD4); neg = sum(r['D4'] < 0 for r in rows)
            out.append(f'  {name:14s} n={len(ns):2d}: D173-B {mD4:+.4f} (se_jk {jD4:.4f}, se_sc {scD4:.4f}; {mD4 / se:+.1f} se from 0; {neg}/{len(ns)} negative)'
                       f' | steady {mS:+.4f} + near {mN:+.4f} = {mS + mN:+.4f} | D173-B-(steady+near) {mD4 - mS - mN:+.4f} ({(mD4 - mS - mN) / se:+.1f} se)'
                       f' | R {mR:+.4f} (se_jk {jR:.4f}, se_sc {scR:.4f}; {mR / jR:+.1f} se) | far {mF:+.4f}, lag = far - steady {mL:+.4f} (se_sc {scL:.4f}) | B {mB:.4f}')
            P[(k, name)] = dict(mR=mR, jR=jR, mD4=mD4, se=se, mS=mS, mN=mN, mL=mL, scL=scL, n=len(ns))
    # grading (pred227.txt)
    out.append('Grading (pred227.txt):')
    def g(cond, label): out.append(f'  {label} -> ' + ('PASS' if cond else 'FAIL'))
    for k, tag in (('TOTAL', ''), ('UP', ' (UP analogue, descriptive)')):
        a = P.get((k, 'new (12)')); b = P.get((k, 'new + old'))
        if a is None or b is None or a['n'] < 12 or b['n'] < 18: out.append(f'  {k}: bands incomplete ({a and a["n"]}, {b and b["n"]}); no grade'); continue
        g(abs(a['mR']) <= 2 * a['jR'], f'P1{tag}: |mean R over the 12 new bands| = {abs(a["mR"]):.4f} <= 2 se_jk = {2 * a["jR"]:.4f}')
        g(b['mD4'] <= -2 * b['se'], f'P2{tag}: mean D173-B over 18 bands = {b["mD4"]:+.4f} <= -2 se = {-2 * b["se"]:+.4f}')
        g(abs(a['mL']) <= 0.004, f'P3{tag}: |mean (far - steady) over the 12 new bands| = {abs(a["mL"]):.4f} <= 0.004')
        g(abs(b['mD4'] - b['mS'] - b['mN']) <= 2 * b['se'], f'P4{tag}: |mean D173-B - mean(steady+near)| = {abs(b["mD4"] - b["mS"] - b["mN"]):.4f} <= 2 se = {2 * b["se"]:.4f}')
    f7 = os.path.join(HERE, 'far227_1e7_out.txt')
    if os.path.exists(f7):
        L = [l for l in open(f7).read().splitlines() if 'exp 225 P1' in l]; out.append('  P5 (exp 225 P1 at 1e7): ' + (L[0].strip() if L else 'no line'))
    else: out.append('  P5: far227_1e7_out.txt not present')
    txt = '\n'.join(out); print(txt); open(os.path.join(HERE, 'pool227_out.txt'), 'w').write(txt + '\n')
if __name__ == '__main__': main()
