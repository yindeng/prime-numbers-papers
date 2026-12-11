"""Exp 229: measured V_k and comparison with the registered predictions.
usage: python3 ana229.py A <data dir>   (files h<e>.Y<Y>.bin, h<e>.tot.txt from cnt229)
       python3 ana229.py B <data dir>   (files B.Y<H>.bin, B.tot.txt; X = 2^34, N = 2^34)"""
import os, sys, json
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../lib'))
from primelab import provenance_line
from primelab.winvar import detrended_V
from values229 import setA, setB

CHANNEL = {10: 0.610, 13: 0.584, 16: 0.556, 19: 0.503}      # exp 27 table 1, k = 2 model
EXP27 = {10: (0.652, 0.573), 13: (0.565, 0.540), 16: (0.479, 0.510), 19: (0.394, 0.478)}   # exp 27 data k = 1, 2


def tol(dev, s):
    return abs(dev) <= 3 * s + 0.005


def runA(d):
    pred = setA(); rows = []
    for l in open('planA.txt'):
        e, x0, N, th = l.split(); th = float(th)
        a = pred[f'A h{e} th{th}']; Y = a['Y']
        tot = [int(v) for v in open(os.path.join(d, f'h{e}.tot.txt')).read().split()]
        Ntot = tot[0]
        W = np.fromfile(os.path.join(d, f'h{e}.Y{Y}.bin'), dtype=np.uint32).reshape(-1, 4).astype(float)
        for k in range(4):
            mh = tot[1 + k] / Ntot
            V, s, M = detrended_V(W[:, k], Y, mh)
            Vp = 1 - mh * (1 + a['c'][k])
            rows.append(dict(e=int(e), th=th, Y=Y, M=M, k=k + 1, V=V, s=s, Vp=Vp, Vpure=a['V'][k], mh=mh, m=a['m'][k],
                             ok=bool(tol(V - Vp, s))))
    return rows


def runB(d):
    pred = setB(); X = 2 ** 34; rows = []
    tot = [int(v) for v in open(os.path.join(d, 'B.tot.txt')).read().split()]
    for i in range(10, 20):
        H = 2 ** i; p = pred[f'B i{i}']
        W = np.fromfile(os.path.join(d, f'B.Y{H}.bin'), dtype=np.uint32).reshape(-1, 4).astype(float)
        M = len(W); x = (np.arange(M) + 0.5) / M
        A = np.vstack([x ** j for j in range(4)]).T
        for k in range(4):
            mean = tot[1 + k] / tot[0]
            res = W[:, k] - A @ np.linalg.lstsq(A, W[:, k], rcond=None)[0]
            r2 = res ** 2
            V = r2.sum() / (M - 4) / (H * mean)
            g = np.array([b.mean() for b in np.array_split(r2, 20)]) / (H * mean)
            s = g.std(ddof=1) / np.sqrt(20)
            rows.append(dict(i=i, th=i / 34, H=H, M=M, k=k + 1, V=V, s=s, Vp=p['V'][k], ok=bool(tol(V - p['V'][k], s))))
    return rows


if __name__ == '__main__':
    which, d = sys.argv[1], sys.argv[2]
    print(provenance_line())
    rows = runA(d) if which == 'A' else runB(d)
    json.dump(rows, open(f'ana{which}.json', 'w'), indent=1)
    if which == 'A':
        print(f'{"h":>3s} {"theta":>5s} {"Y":>8s} {"M":>7s} k  {"V_meas":>17s} {"V_pred":>8s} {"dev/sig":>8s} ok    V_pure   mhat/m-1')
        for r in rows:
            print(f'{r["e"]:3d} {r["th"]:5.2f} {r["Y"]:8d} {r["M"]:7d} {r["k"]}  {r["V"]:.5f} +- {r["s"]:.5f} {r["Vp"]:8.5f}'
                  f' {(r["V"] - r["Vp"]) / r["s"]:+8.2f} {"pass" if r["ok"] else "FAIL"}  {r["Vpure"]:.5f}  {r["mh"] / r["m"] - 1:+.5f}')
        for k in range(1, 5):
            c = [r for r in rows if r['k'] == k and r['th'] <= 0.4]; c5 = [r for r in rows if r['k'] == k and r['th'] == 0.5]
            print(f'k={k}: theta<=0.4 pass {sum(r["ok"] for r in c)}/{len(c)};  theta=0.5 pass {sum(r["ok"] for r in c5)}/{len(c5)}')
    else:
        print(f'{"i":>3s} {"theta":>6s} {"M":>8s} k  {"V_meas":>17s} {"V_pred":>8s} {"dev/sig":>8s} ok')
        for r in rows:
            print(f'{r["i"]:3d} {r["th"]:6.3f} {r["M"]:8d} {r["k"]}  {r["V"]:.5f} +- {r["s"]:.5f} {r["Vp"]:8.5f} {(r["V"] - r["Vp"]) / r["s"]:+8.2f} {"pass" if r["ok"] else "FAIL"}')
        print('\nP2: k = 2 vs exp 27 channel model')
        for i in (10, 13, 16, 19):
            r = [x for x in rows if x['i'] == i and x['k'] == 2][0]
            print(f'  i={i}: data {r["V"]:.4f} (exp 27: {EXP27[i][1]})  dial {r["Vp"]:.4f} (|dev| {abs(r["V"] - r["Vp"]):.4f})'
                  f'  channel {CHANNEL[i]} (|dev| {abs(r["V"] - CHANNEL[i]):.4f})  closer: {abs(r["V"] - r["Vp"]) < abs(r["V"] - CHANNEL[i])}')
        r1 = [x for x in rows if x['i'] == 10 and x['k'] == 1][0]
        print(f'P3 (k=1, i=10): data {r1["V"]:.4f} (exp 27: 0.652), dial {r1["Vp"]:.4f}, exp 27 HL 0.693')
        print('\nP4: differences')
        for i in range(10, 20):
            R = {x['k']: x for x in rows if x['i'] == i}
            for a, b in ((2, 3), (3, 4)):
                dm = R[a]['V'] - R[b]['V']; dp = R[a]['Vp'] - R[b]['Vp']; s = np.hypot(R[a]['s'], R[b]['s'])
                print(f'  i={i} V{a}-V{b}: data {dm:+.4f} +- {s:.4f}  pred {dp:+.4f}  {"pass" if tol(dm - dp, s) else "FAIL"}')
