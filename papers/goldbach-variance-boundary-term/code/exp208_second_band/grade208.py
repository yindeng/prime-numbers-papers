"""Exp 208 grading: pred208.txt's criteria on run208_reg.npz, with exp 207's R1 (z = 13, N = 1-2e6) for the combined values.
Usage: python3 grade208.py [TAG=reg] -> grade208_TAG_out.txt"""
import os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '../../lib'))
from primelab.paracount import I, regions, jk

def stats(z, tail=None):
    acc, accs, dgb = z['acc'], z['accs'], z['diagb']
    if tail is not None:          # review: gaps d in (1e6, N2/2] (run208_tail.py), one extra d-bin; no fully random pass
        assert int(tail['done']) == int(tail['nchunks'])
        acc = np.concatenate([acc, tail['acc']], axis=2); accs = np.concatenate([accs, np.zeros_like(tail['acc'])], axis=2)
    R = regions(acc.shape[1], acc.shape[2]); out = {}
    for name, m in R.items():
        Q = acc[:, m, I['Q']].sum(1); M1 = acc[:, m, I['M173']].sum(1); M4 = acc[:, m, I['M4N']].sum(1); den = dgb / 2.0
        d = dict(D173=jk(M1 - Q, den), D4=jk(M4 - Q, den), B=jk(M1 - M4, den))
        d['a'] = jk(accs[:, m, I['RAW']].sum(1), accs[:, m, I['S4R']].sum(1))
        d['b'] = jk(acc[:, m, I['RAW']].sum(1), acc[:, m, I['S2N']].sum(1))
        d['frac'] = abs((M1 - Q).sum()) / acc[:, m, I['RAW']].sum()
        h = acc.shape[0] // 2
        d['halves'] = [jk((acc[sl][:, m, I['M4N']] - acc[sl][:, m, I['Q']]).sum(1), dgb[sl] / 2.0) for sl in (slice(0, h), slice(h, None))]
        out[name] = d
    return out

def rule(D, se):
    if D < -3 * se: return 'overshoot'
    if abs(D) <= 2 * se: return 'fits'
    return 'undecided'

def comb(a, b):
    w1, w2 = 1 / a[1] ** 2, 1 / b[1] ** 2
    return ((a[0] * w1 + b[0] * w2) / (w1 + w2), (w1 + w2) ** -0.5)

if __name__ == '__main__':
    tag = sys.argv[1] if len(sys.argv) > 1 else 'reg'
    z8 = np.load(os.path.join(HERE, f'run208_{tag}.npz'))
    z7 = np.load(os.path.join(HERE, '../exp207_parallelogram_count/run207_reg13.npz'))    # data file, read only
    f = open(os.path.join(HERE, f'grade208_{tag}_out.txt'), 'w')
    def say(s=''): print(s); f.write(s + '\n')
    say(f'exp 208 {tag}: {str(z8["provenance"])}; N in [{int(z8["N1"])}, {int(z8["N2"])}), z = {int(z8["z"])}, '
        f'chunks {int(z8["done"])}/{int(z8["nchunks"])}')
    say(f'exp 207 R1: {str(z7["provenance"])}; N in [{int(z7["N1"])}, {int(z7["N2"])}), z = {int(z7["z"])}')
    tp = os.path.join(HERE, 'run208_tail.npz')
    tail = np.load(tp) if os.path.exists(tp) else None
    if tail is not None and int(tail['done']) < int(tail['nchunks']): tail = None
    say('supplement run208_tail.npz (d in (1e6, 2e6]): ' + (f'{str(tail["provenance"])}, included in LOW/TOTAL' if tail is not None
        else 'NOT included (missing or unfinished): LOW and TOTAL omit d > 1e6'))
    S8, S7 = stats(z8, tail), stats(z7)
    say('\n| region | D173 (208) | B (208) | D4 (208) | D4 (207 R1) | D4 combined | (a) 208 | (b) 208 | deficit/RAW 208 |')
    say('|---|---|---|---|---|---|---|---|---|')
    for r in ('UP', 'CELL', 'TOP', 'LOW', 'TOTAL', 'SHORT', 'UP_d>1e4', 'UP_d<=1e4'):
        a, b = S8[r], S7[r]; c = comb(a['D4'], b['D4'])
        say(f'| {r} | {a["D173"][0]:+.4f} ± {a["D173"][1]:.4f} | {a["B"][0]:+.4f} | {a["D4"][0]:+.4f} ± {a["D4"][1]:.4f} | '
            f'{b["D4"][0]:+.4f} ± {b["D4"][1]:.4f} | {c[0]:+.4f} ± {c[1]:.4f} | {a["a"][0]:.5f} ± {a["a"][1]:.5f} | '
            f'{a["b"][0]:.5f} ± {a["b"][1]:.5f} | {a["frac"]:.2e} |')
    u = S8['UP']; h = u['halves']
    say(f'\nhalves of N (UP, D4): {h[0][0]:+.4f} ± {h[0][1]:.4f}, {h[1][0]:+.4f} ± {h[1][1]:.4f}')
    say('\nP1 (D173(UP) > 3 se): ' + ('pass' if u['D173'][0] > 3 * u['D173'][1] else 'FAIL'))
    say(f'P2 (decision, exp 208 alone, D4(UP)): "{rule(*u["D4"])}"  ({u["D4"][0]:+.4f} ± {u["D4"][1]:.4f}, {u["D4"][0] / u["D4"][1]:+.1f} se)')
    c = comb(u['D4'], S7['UP']['D4'])
    say(f'P3 (combined with exp 207 R1, D4(UP)): "{rule(*c)}"  ({c[0]:+.4f} ± {c[1]:.4f}, {c[0] / c[1]:+.1f} se)')
    t = S8['TOTAL']['D4']; ct = comb(t, S7['TOTAL']['D4'])
    say(f'P4 (descriptive, TOTAL): exp 208 "{rule(*t)}" ({t[0]:+.4f} ± {t[1]:.4f}); combined "{rule(*ct)}" ({ct[0]:+.4f} ± {ct[1]:.4f})')
    say(f'P5 (B(UP) > 0 and D173(UP) > 0): ' + ('pass' if u['B'][0] > 0 and u['D173'][0] > 0 else 'FAIL') +
        f'  (B/D173 = {u["B"][0] / u["D173"][0]:.2f}; exp 207: {S7["UP"]["B"][0] / S7["UP"]["D173"][0]:.2f})')
    f.close()
