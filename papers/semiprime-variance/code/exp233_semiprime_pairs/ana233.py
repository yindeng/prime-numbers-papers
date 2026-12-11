"""Exp 233: measured R(h) with 20-block jackknife against pred233.json (registered P1-P4).  usage: python3 ana233.py <data dir>"""
import os, sys, json, math
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../lib'))
from primelab import provenance_line

d = sys.argv[1]; pred = json.load(open('pred233.json'))
HN = {9: 2e8, 11: 1e9, 13: 1e9, 15: 1e9}
print(provenance_line())


def jack(C, N):
    """R(h) and jackknife errors; C: [NB, 31] counts."""
    NB = len(C); tot = C.sum(0); blk = N / NB
    R = tot[1:] / (N * (tot[0] / N) ** 2)
    Rj = np.array([(tot - C[b])[1:] / ((N - blk) * ((tot - C[b])[0] / (N - blk)) ** 2) for b in range(NB)])
    return R, Rj


meas = {}
for e, N in HN.items():
    C = np.loadtxt(os.path.join(d, f'h{e}.txt'), dtype=np.int64)[:, 1:].astype(float)
    meas[e] = jack(C, N)
print(' h  ' + '  '.join(f'{"1e%d meas" % e:>16s} {"pred":>7s} {"ratio-1":>8s}' for e in HN))
ok = 0; cells = 0; rows = []
for h in range(1, 31):
    line = f'{h:2d}  '
    for e in HN:
        R, Rj = meas[e]; NB = len(Rj)
        s = math.sqrt((NB - 1) / NB * ((Rj[:, h - 1] - Rj[:, h - 1].mean()) ** 2).sum())
        p = pred['finite'][str(h)][str(e)]['R']; dev = R[h - 1] / p - 1
        good = abs(dev) <= 0.015; ok += good; cells += 1
        rows.append(dict(h=h, e=e, R=R[h - 1], s=s, pred=p, dev=dev, ok=bool(good)))
        line += f'{R[h - 1]:9.5f}({s * 1e5:4.0f}) {p:7.4f} {dev:+8.4f}{"" if good else "*"}  '
    print(line)
print(f'\nP1: {ok}/{cells} cells within 1.5% (registered: >= 108/120)')
dmax = max(abs(r['dev']) for r in rows); print(f'    max |ratio-1| = {dmax:.4f}; mean |ratio-1| = {np.mean([abs(r["dev"]) for r in rows]):.4f}')
R9, R15 = meas[9][0], meas[15][0]
p2 = [R15[h - 1] < R9[h - 1] for h in range(1, 30, 2)] + [R15[h - 1] > R9[h - 1] for h in (6, 12, 18, 24, 30)]
print(f'P2: {sum(p2)}/{len(p2)} direction checks')
nP3 = 0; tot3 = 0
for e in HN:
    R, Rj = meas[e]; NB = len(Rj)
    for a, b in ((4, 8), (8, 16), (3, 9), (9, 27), (5, 25), (12, 24)):
        dj = Rj[:, a - 1] - Rj[:, b - 1]; s = math.sqrt((NB - 1) / NB * ((dj - dj.mean()) ** 2).sum())
        dd = R[a - 1] - R[b - 1]; g = abs(dd) <= 3 * s; nP3 += g; tot3 += 1
        print(f'P3 1e{e} R({a})-R({b}) = {dd:+.5f} +- {s:.5f} {"pass" if g else "FAIL"}')
print(f'P3: {nP3}/{tot3}')
json.dump(rows, open('ana233.json', 'w'), indent=1)
