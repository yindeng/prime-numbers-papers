"""Exp 173 analysis: grade P1-P3 of pred173.txt. Writes ana173_out.txt."""
import os, json, math
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
G = 20
model = json.load(open(os.path.join(HERE, 'model173.json')))
prov = open(os.path.join(HERE, 'counts173.tsv')).readline().strip()
rows = {}
for l in open(os.path.join(HERE, 'counts173.tsv')):
    if l.startswith('#'): continue
    f = l.rstrip('\n').split('\t')
    rows.setdefault(f[0], []).append(f[1:])

def jack(num, den):
    num, den = np.asarray(num), np.asarray(den)
    blk = (np.arange(len(num)) * G) // len(num)
    sn = np.bincount(blk, num, G); sd = np.bincount(blk, den, G)
    v = sn.sum() / sd.sum()
    jk = (sn.sum() - sn) / (sd.sum() - sd)
    return v, math.sqrt((G - 1) / G * ((jk - jk.mean())**2).sum())

out = [prov.replace('# ', '# counts from '), '']
p1 = []; ratios_g = []
for wkey in ('3e6', '3e7', '1e8'):
    r = rows[wkey]
    N = np.array([int(x[0]) for x in r], float); Rp = np.array([float(x[1]) for x in r]); Rg = np.array([float(x[2]) for x in r])
    S = np.array([float(x[3]) for x in r]); Dp = np.array([float(x[4]) for x in r]); Dg = np.array([float(x[5]) for x in r])
    for fam, R, D in (('pairs', Rp, Dp), ('goldbach', Rg, Dg)):
        E2 = (R - S * N)**2
        v, se = jack(E2, S * D); vp = model[f'{fam}_{wkey}']['V_pred']
        line = f'{wkey} {fam:8s}: V_meas = {v:.4f} +- {se:.4f}  V_pred = {vp:.4f}  ratio {v / vp:.4f}  z = {(v - vp) / se:+.2f}'
        if fam == 'pairs':
            ok = abs(v - vp) <= 3 * se; p1.append(ok); line += f'  [P1 {"pass" if ok else "FAIL"}]'
        else:
            ratios_g.append(v / vp); ok = 0.85 <= v / vp <= 0.97; line += f'  [P2 interval {"pass" if ok else "FAIL"}]'
        out.append(line)
inc = all(b > a for a, b in zip(ratios_g, ratios_g[1:]))
p2 = all(0.85 <= x <= 0.97 for x in ratios_g) and inc
out.append(f'\nP1 (pairs within 3 se): {sum(p1)}/3   P2 (Goldbach ratio in [0.85, 0.97], increasing): '
           f'{", ".join(f"{x:.4f}" for x in ratios_g)} -> {"pass" if p2 else "FAIL"}')
# P3 split
r = rows[model.get('split_window', '3e6') if 'split_window' in model else '3e6']
N = np.array([int(x[0]) for x in r], float); S = np.array([float(x[3]) for x in r])
sp = model['split_3e6']; rat = {}
for j, key in enumerate(('g_low', 'g_high', 'p_low', 'p_high')):
    part = np.array([float(x[6 + j]) for x in r]); E2 = (part - S * N / 4)**2
    rat[key] = E2.mean() / sp[key]
    out.append(f'split {key}: <E^2> measured {E2.mean():.4e}  predicted {sp[key]:.4e}  ratio {rat[key]:.4f}')
p3 = rat['g_high'] < rat['g_low'] - 0.05 and rat['g_high'] < rat['p_high'] - 0.05
out.append(f'P3 (Goldbach-high ratio below Goldbach-low and pair-high by > 0.05): {"pass" if p3 else "FAIL"}')
open(os.path.join(HERE, 'ana173_out.txt'), 'w').write('\n'.join(out) + '\n')
print('\n'.join(out))
