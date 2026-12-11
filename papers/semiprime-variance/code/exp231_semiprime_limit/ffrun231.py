"""Exp 231 P1: exact large-q function-field V_k (ff231) against the law (law231.V_ff).  usage: python3 ffrun231.py"""
import os, sys, subprocess, math
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../lib'))
from primelab import provenance_line
from law231 import load, V_ff, stirling_row

V = load(); print(provenance_line())
print(' theta   n    h  partitions   k  V_exact     V_law      d=exact-law   n*d')
rows = {}
for th, ns in ((0.2, (50, 100, 200, 300)), (0.3, (50, 100, 200)), (0.5, (50, 100))):
    for n in ns:
        h = round(th * n) - 1; r0 = n - h - 1
        out = subprocess.run(['./ff231', str(n), str(r0)], capture_output=True, text=True, check=True).stdout.split()
        cnt, acc = int(out[2]), [float(v) for v in out[3:]]
        c = stirling_row(n)
        for k in range(1, 5):
            Ve = 1 - acc[k - 1] / c[k]; Vl = V_ff(V[th], k, n); d = Ve - Vl
            rows[(th, n, k)] = d
            print(f' {th:.1f} {n:4d} {h:4d} {cnt:10d}   {k}  {Ve:.6f}  {Vl:.6f}  {d:+.6f}   {n * d:+.4f}', flush=True)
print('\nP1(a) k=1: d_1 = -1/n?', all(abs(rows[(th, n, 1)] + 1 / n) < 1e-9 for (th, n, k) in rows if k == 1))
for th in (0.2, 0.3):
    for k in (2, 3):
        d1, d2 = rows[(th, 100, k)], rows[(th, 200, k)]
        print(f'P1(b) theta={th} k={k}: |d(200)|={abs(d2):.5f} (<0.02: {abs(d2) < 0.02});  n*d 100 -> 200: {100 * d1:+.4f} -> {200 * d2:+.4f}'
              f'  change {abs(200 * d2 - 100 * d1) / abs(100 * d1):.1%} (<25%: {abs(200 * d2 - 100 * d1) < 0.25 * abs(100 * d1)})')
print(f'P1(c) theta=0.5 k=2: |d(100)| = {abs(rows[(0.5, 100, 2)]):.5f} (<0.02: {abs(rows[(0.5, 100, 2)]) < 0.02})')
Ve = V_ff(V[0.3], 2, 200) + rows[(0.3, 200, 2)]
print(f'P1(d) V_2^FF(200, 0.3) = {Ve:.5f} < 0.7: {Ve < 0.7}')
