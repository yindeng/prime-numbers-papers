"""Exp 219: D4(d) profiles (TOTAL and LOW) at three narrow bands; location of the negative lobe
d_c = exp( sum_{bins with D4 < 0} |D4| ln d_mid / sum |D4| ) (TOTAL), d_mid the geometric bin midpoint (first bin 0.0005 N1);
joint delete-one-N-block replicates (selection of bins redone in each replicate). -> grade219_out.txt"""
import os, sys, math
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '../../lib'))
from primelab import provenance_line
from primelab.paracount import I
HS = (500000, 10 ** 6, 2 * 10 ** 6)
def analyse(N1):
    r = np.load(os.path.join(HERE, f'run219_{N1}.npz')); acc = r['acc']; db = r['diagb']; de = r['dedges'].astype(float); G = len(db)
    mid = np.sqrt(np.maximum(de[:-1], 0.0005 * N1) * de[1:])
    def st(rows):
        d = db[rows].sum(); a = acc[rows].sum(0)                 # bands x bins x stats
        D4 = 2 * (a[..., I['M4N']] - a[..., I['Q']]) / d; B = 2 * (a[..., I['M173']] - a[..., I['M4N']]) / d
        tot, low = D4.sum(0), D4[:6].sum(0); neg = tot < 0
        dc = math.exp((np.abs(tot[neg]) * np.log(mid[neg])).sum() / np.abs(tot[neg]).sum()) if neg.any() else float('nan')
        lobe = tot[(r['fr'][1:] > 0.005) & (r['fr'][1:] <= 0.1)].sum()
        return np.concatenate([tot, low, B.sum(0), [math.log(dc), lobe]])
    full = st(np.arange(G)); reps = np.array([st(np.setdiff1d(np.arange(G), [k])) for k in range(G)])
    return full, np.sqrt((G - 1) / G * ((reps - reps.mean(0)) ** 2).sum(0)), r['fr']
out = [provenance_line()]; R = {}
for N1 in HS:
    f, s, fr = analyse(N1); R[N1] = (f, s); nb = len(fr) - 1
    out.append(f'N1 = {N1:.0e} (N in [N1, 1.1 N1)), bins d/N1: ' + ' '.join(f'({fr[i]:g},{fr[i + 1]:g}]' for i in range(nb)))
    out.append('  TOTAL D4: ' + '  '.join(f'{f[i]:+.4f}({s[i]:.4f})' for i in range(nb)))
    out.append('  LOW   D4: ' + '  '.join(f'{f[nb + i]:+.4f}({s[nb + i]:.4f})' for i in range(nb)))
    out.append('  B       : ' + '  '.join(f'{f[2 * nb + i]:.4f}' for i in range(nb)))
    out.append(f'  lobe location d_c = {math.exp(f[-2]):.0f} (d_c/N1 = {math.exp(f[-2]) / N1:.4f}), ln d_c se {s[-2]:.3f}; TOTAL D4 over d/N1 in (0.005, 0.1]: {f[-1]:+.5f} +- {s[-1]:.5f}')
lr = R[2 * 10 ** 6][0][-2] - R[500000][0][-2]; lse = math.hypot(R[2 * 10 ** 6][1][-2], R[500000][1][-2]); ratio = math.exp(lr)
if 2.5 <= ratio <= 6.4 and abs(lr - math.log(4)) <= 2 * lse: dec = 'scales with N'
elif 0.62 <= ratio <= 1.6 and abs(lr) <= 2 * lse: dec = 'fixed d'
else: dec = 'unclear'
out.append(f'P1 (decision): d_c(2e6) / d_c(5e5) = {ratio:.2f} (ln ratio {lr:+.2f} +- {lse:.2f}; 4 = scales with N, 1 = fixed d) -> {dec}')
p2 = all(R[N1][0][-1] < -2 * R[N1][1][-1] for N1 in HS)
out.append(f'P2 (TOTAL D4 over d/N1 in (0.005, 0.1] below 0 by 2 se at all three heights): {"pass" if p2 else "FAIL"}')
txt = '\n'.join(out); print(txt); open(os.path.join(HERE, 'grade219_out.txt'), 'w').write(txt + '\n')
