"""Exp 278: grade pred278.txt against count278_*.txt.  Usage: python3 grade278.py"""
import re
C = {'4_3': [0, .0488, .2117, .0565, .0887, .0564], '5_4': [.0962, .1303, 0, .0830, .0621, .0548]}
P = [2, 3, 5, 7, 11, 13]
def load(tag):
    d, N = {}, None
    for line in open(f'count278_{tag}.txt'):
        m = re.match(r'c=\S+ N=(\d+) guard=(\d+)', line)
        if m: N = int(m[1]); d[N] = {'guard': int(m[2])}; continue
        m = re.match(r'\s+p=\s*(\d+) count=\d+ D=(\S+) D/N\^\(c/2\)=(\S+) D/N\^\(1/2\)=(\S+)', line)
        if m: d[N][int(m[1])] = (float(m[2]), float(m[3]), float(m[4]))
    return d
res = {}
for tag in ['3_2', '4_3', '5_4', '5_3', '7_4', '0_1']:
    try: d = load(tag)
    except FileNotFoundError: continue
    print(f'== c = {tag.replace("_", "/") if tag != "0_1" else "sqrt2"}')
    for N in sorted(d):
        print(f'  N={N:.0e} guard={d[N]["guard"]:6d}  D/N^(c/2): ' + ' '.join(f'{d[N][p][1]:+.4f}' for p in P if p in d[N])
              + '   D/sqrt(N): ' + ' '.join(f'{d[N][p][2]:+7.2f}' for p in P if p in d[N]))
    res[tag] = d
def ok(b): return 'PASS' if b else 'FAIL'
if '4_3' in res and 10**9 in res['4_3']:
    d = res['4_3']; dev = [abs(d[10**9][p][1] - c) for p, c in zip(P, C['4_3'])]; drift = [abs(d[10**9][p][1] - d[10**7][p][1]) for p in P]
    print(f'P1 (4/3): max |ratio - C_p| = {max(dev):.4f} (<= 0.01), max drift 1e7->1e9 = {max(drift):.4f} (<= 0.01): {ok(max(dev) <= .01 and max(drift) <= .01)}')
if '5_4' in res and 10**9 in res['5_4']:
    d = res['5_4']; dev = [abs(d[10**9][p][1] - c) for p, c in zip(P, C['5_4'])]
    print(f'P2 (5/4): max |ratio - C_p| = {max(dev):.4f} (<= 0.015): {ok(max(dev) <= .015)}')
if '4_3' in res and '5_4' in res:
    v = [abs(res['4_3'][N][2][2]) for N in res['4_3'] if N >= 10**6] + [abs(res['5_4'][N][5][2]) for N in res['5_4'] if N >= 10**6]
    print(f'P3 (zero rule): max |D|/sqrt(N) = {max(v):.2f} (<= 10): {ok(max(v) <= 10)}')
inc = [t for t in ['5_3', '7_4', '0_1'] if t in res]
if inc:
    v = max(abs(res[t][N][p][2]) for t in inc for N in res[t] if N >= 10**6 for p in P)
    print(f'P4 (incoherent {inc}): max |D|/sqrt(N) = {v:.2f} (<= 20): {ok(v <= 20)}')
