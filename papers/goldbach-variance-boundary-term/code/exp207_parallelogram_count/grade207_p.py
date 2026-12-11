"""Exp 207: apply pred207.txt's criteria P2-P7 to the registered runs (written after R1 finished, before R2/R3 were graded;
it only applies pred207's definitions). Usage: python3 grade207_p.py -> grade207_p_out.txt"""
import os
import numpy as np
from common207 import I, HERE
from grade207 import regions, jk

def load(tag):
    z = np.load(os.path.join(HERE, f'run207_{tag}.npz'))
    assert int(z['done']) == int(z['nchunks']), tag
    return z

def stats(z):
    acc, accs, dgb = z['acc'], z['accs'], z['diagb']
    R = regions(acc.shape[1], acc.shape[2]); out = {}
    for name, m in R.items():
        Q = acc[:, m, I['Q']].sum(1); M1 = acc[:, m, I['M173']].sum(1); M4 = acc[:, m, I['M4N']].sum(1); den = dgb / 2.0
        d = dict(D173=jk(M1 - Q, den), D4=jk(M4 - Q, den), B=jk(M1 - M4, den))
        d['a'] = jk(accs[:, m, I['RAW']].sum(1), accs[:, m, I['S4R']].sum(1))
        d['b'] = jk(acc[:, m, I['RAW']].sum(1), acc[:, m, I['S2N']].sum(1))
        d['c'] = jk(accs[:, m, I['NEAR']].sum(1), accs[:, m, I['S2CNT']].sum(1))
        d['frac'] = abs((M1 - Q).sum()) / acc[:, m, I['RAW']].sum()
        out[name] = d
    return out

def decision(s):
    D4, se4 = s['UP']['D4']; D1, se1 = s['UP']['D173']
    if D4 > 3 * se4: return 'primes'
    if abs(D4) <= 2 * se4 and D1 > 3 * se1: return 'bookkeeping'
    if D4 < -3 * se4: return 'overshoot'
    return 'mixed'

if __name__ == '__main__':
    f = open(os.path.join(HERE, 'grade207_p_out.txt'), 'w')
    def say(s=''): print(s); f.write(s + '\n')
    S = {}
    for tag in ('reg13', 'reg7', 'regS'):
        try: z = load(tag)
        except (FileNotFoundError, AssertionError): say(f'{tag}: not available'); continue
        say(f'{tag}: {str(z["provenance"])}; z = {int(z["z"])}, mode {int(z["mode"])}, N in [{int(z["N1"])}, {int(z["N2"])})')
        S[tag] = stats(z)
        for r in ('UP', 'LOW', 'TOTAL', 'SHORT', 'CELL'):
            d = S[tag][r]
            say(f'  {r:6s} D173 {d["D173"][0]:+.4f} ± {d["D173"][1]:.4f} ({d["D173"][0] / d["D173"][1]:+.1f} se)   '
                f'D4 {d["D4"][0]:+.4f} ± {d["D4"][1]:.4f} ({d["D4"][0] / d["D4"][1]:+.1f} se)   B {d["B"][0]:+.4f}')
        say(f'  decision rule on UP: {decision(S[tag])}')
        acc, dgb = z['acc'], z['diagb']; R = regions(acc.shape[1], acc.shape[2]); h = acc.shape[0] // 2
        for lab, sl in (('first half of N', slice(0, h)), ('second half of N', slice(h, None))):
            m = R['UP']; a = acc[sl]; Q = a[:, m, I['Q']].sum(1); den = dgb[sl] / 2.0
            d1 = jk(a[:, m, I['M173']].sum(1) - Q, den); d4 = jk(a[:, m, I['M4N']].sum(1) - Q, den)
            say(f'  x-range: UP, {lab}: D173 {d1[0]:+.4f} ± {d1[1]:.4f}, D4 {d4[0]:+.4f} ± {d4[1]:.4f}')
    if 'reg13' in S:
        s = S['reg13']; u = s['UP']
        say('\nP2 (R1 D173(UP) > 3 se): ' + ('pass' if u['D173'][0] > 3 * u['D173'][1] else 'FAIL') +
            f'  ({u["D173"][0]:+.4f} ± {u["D173"][1]:.4f})')
        say(f'P3 (decision, R1): "{decision(s)}"  (expected "bookkeeping")')
        ok = all(abs(u[k][0] - 1) < 3 * u[k][1] for k in ('a', 'b', 'c')) and u['frac'] < u['a'][1] / 10
        say('P5 ((a), (b), (c) within 3 se of 1; deficit fraction < se(a)/10): ' + ('pass' if ok else 'FAIL') +
            f'  (a) {u["a"][0]:.5f} ± {u["a"][1]:.5f}, (b) {u["b"][0]:.5f} ± {u["b"][1]:.5f}, (c) {u["c"][0]:.5f} ± {u["c"][1]:.5f}, '
            f'fraction {u["frac"]:.2e} vs {u["a"][1] / 10:.2e}')
        l = s['LOW']['D4']
        say('P6 (R1 D4(LOW) < 0 at > 2 se): ' + ('pass' if l[0] < -2 * l[1] else 'FAIL') + f'  ({l[0]:+.4f} ± {l[1]:.4f})')
    if 'reg13' in S and 'reg7' in S:
        say('P4 (R2 same decision as R1): ' + ('pass' if decision(S['reg7']) == decision(S['reg13']) else 'FAIL') +
            f'  (R2 "{decision(S["reg7"])}")')
    if 'regS' in S:
        u = S['regS']['UP']['D4']
        say('P7 (R3 D4(UP) within 3 se of 0): ' + ('pass' if abs(u[0]) <= 3 * u[1] else 'FAIL') + f'  ({u[0]:+.4f} ± {u[1]:.4f})')
    f.close()
