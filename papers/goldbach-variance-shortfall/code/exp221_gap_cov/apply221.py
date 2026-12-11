"""Exp 221: calibrated errors for exp 219/220's fine-d bins. Per bin and height: error^2 = kappa * HL variance of the
gap-level D4 term from the far window's empirical spectrum (t1_221_{N1}.npz, 'ev') + N-block se^2 (exp 220's grade220.analyse). kappa = mean of T2's empirical / empirical-spectrum
variance ratios (win221_a, _b, _c). Unions of bins (exp 218's lobe = bins 4-6, all d) use the HL variance of the union
(covariances included), recomputed here with t1_221's weights. 'all d' is reported only: its Gaussian variance
rests on the single f = 0 periodogram value (the far window's squared prime-count error). -> apply221_out.txt"""
import os, sys, math
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, '../../lib'))
sys.path.insert(0, os.path.join(HERE, '../exp220_gap_groups'))
from primelab import provenance_line
from grade220 import analyse
from t1_221 import union_hl
HS = [500000, 1000000, 2000000]
def main():
    W = [np.load(os.path.join(HERE, f'win221_{t}.npz')) for t in ('a', 'b', 'c')]
    rat = np.concatenate([w['T'].var(0, ddof=1) / w['Ve'].mean(0) for w in W]); kappa = rat.mean()
    out = [provenance_line(), f'kappa (T2 empirical / empirical-spectrum, mean of {len(rat)} bins) = {kappa:.3f} (range {rat.min():.3f}-{rat.max():.3f})']
    chi = []; vals = []; errs = []
    for N1 in HS:
        r, keys, f, sb, sg, sc = analyse(str(N1)); t = np.load(os.path.join(HERE, f't1_221_{N1}.npz')); dg = float(t['diag'])
        hl_sd = 2 * np.sqrt(t['ev']) / dg
        idx = [keys.index(f'TOTAL bin{i}') for i in range(9)]
        v = f[idx]; e = np.sqrt(kappa * hl_sd ** 2 + sb[idx] ** 2); vals.append(v); errs.append(e); chi += list((v / e) ** 2)
        out.append(f'N1 = {N1:.0e}: TOTAL D4 (calibrated se) by bin: ' + '  '.join(f'{a:+.4f}({b:.4f})' for a, b in zip(v, e)))
        out.append('   gap-level share of error^2: ' + ' '.join(f'{kappa * h ** 2 / x ** 2:.2f}' for h, x in zip(hl_sd, e)))
        for name, bins, key in (('lobe218 (bins 4-6)', [4, 5, 6], 'lobe218'), ('all d', list(range(9)), 'TOTAL all d')):
            u = union_hl(str(N1), bins, 'Se'); i = keys.index(key)
            se = math.sqrt(kappa * (2 * math.sqrt(u) / dg) ** 2 + sb[i] ** 2)
            out.append(f'   {name}: {f[i]:+.5f} +- {se:.5f} ({f[i] / se:+.2f} se); gap-level sd {2 * math.sqrt(u) / dg:.5f}, N-block {sb[i]:.5f}')
            if key == 'lobe218': chi_l = getattr(main, 'lobe', []); chi_l.append(abs(f[i]) < 2 * se); main.lobe = chi_l
    c2 = float(np.mean(chi))
    dec = 'errors calibrated, the fine-d profile is consistent with noise' if 0.5 <= c2 <= 2 else ('d-structure beyond the noise, or the formula fails' if c2 > 2 else 'overstated')
    out.append(f'P3 (decision): chi2/dof of 27 TOTAL bins against 0 = {c2:.2f} -> {dec}')
    out.append(f'P4: exp 218 lobe within 2 calibrated se at all heights: {"pass" if all(main.lobe) else "FAIL"}')
    V = np.array(vals); Er = np.array(errs); ratio = V.var(0, ddof=1).mean() / (Er ** 2).mean()
    out.append(f'P5: cross-height variance / mean calibrated error^2, pooled over 9 bins = {ratio:.2f} -> {"pass" if 0.4 <= ratio <= 2.5 else "FAIL"}')
    txt = '\n'.join(out); print(txt); open(os.path.join(HERE, 'apply221_out.txt'), 'w').write(txt + '\n')
if __name__ == '__main__': main()
