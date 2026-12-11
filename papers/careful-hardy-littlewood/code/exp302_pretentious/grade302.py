"""Exp 302: grade pred302.txt from fam302_1e8.txt, predict302.txt and measure302.txt.  Usage: python3 grade302.py > grade302_out.txt"""
import math, re
import numpy as np
P = lambda ok: 'PASS' if ok else 'FAIL'
NAMES = ['lambda', 'lambda*chi_-4', 'random mult 1', 'random mult 2', 'random mult 3', 'g5 (pretentious)', 'iid coins']
T, R = {}, {}
for l in open('fam302_1e8.txt'):
    t = l.split()
    if t[0] == 'T':
        k = int(t[1]); v = t[2:]; d = {'all': int(v[1]), 'C1': int(v[3]), 'C2': int(v[5])}
        S = [(int(v[6 + 2*i]), int(v[7 + 2*i])) for i in range(6)]; e = v[v.index('E') + 1:]
        T[k] = (d, S, [int(x) for x in e])
    elif t[0] == 'R':
        k, q = int(t[1]), int(t[2]); R.setdefault(k, {})[q] = [int(x) for x in t[3:]]
N = 10 ** 8 - 1
def stats(k):
    d, S, e = T[k]
    ind = [d['all'] / math.sqrt(N), d['C1'] / math.sqrt(N), d['C2'] / math.sqrt(N)] + [s / math.sqrt(n) for s, n in S]
    res = []
    for q in range(2, 13):
        for r in range(q):
            first = r if r >= 2 else r + q          # smallest n >= 2 with n = r mod q
            cnt = len(range(first, 10 ** 8 + 1, q))
            res.append((q, r, R[k][q][r] / math.sqrt(cnt)))
    return ind, res, e
print("A: family check (N = 1e8)")
okA1 = okA3 = True; okA2 = False
for k in range(7):
    ind, res, e = stats(k); mres = max(abs(x[2]) for x in res); mind = max(map(abs, ind)); s1, s2 = e[1] / e[0], e[2] / e[0]
    print(f"  {NAMES[k]:18s} max|z| residue {mres:8.2f}   independence: " + " ".join(f"{x:+.2f}" for x in ind) + f"   exception shares {s1:.4f} {s2:.4f}")
    if k <= 4: okA1 &= mres <= 4.5 and mind <= 4 and s1 == 1 and s2 == 1
    if k == 5:
        m510 = max(abs(x[2]) for x in res if x[0] in (5, 10)); okA2 = m510 >= 10 and abs(ind[0]) <= 4 and max(map(abs, ind)) >= 5
        print(f"     g5: max residue |z| over q = 5, 10: {m510:.1f}; worst classes: " + ", ".join(f"q={q} r={r} z={z:+.1f}" for q, r, z in sorted(res, key=lambda x: -abs(x[2]))[:4]))
    if k == 6: okA3 = mres <= 4.5 and mind <= 4 and 0.49 <= s1 <= 0.51 and 0.49 <= s2 <= 0.51
print(f"A1 non-pretentious multiplicative pass all -> {P(okA1)}")
print(f"A2 pretentious g5 fails blind-to-residues (and independence), mean ~ 0 -> {P(okA2)}")
print(f"A3 coins pass randomness, fail the exception clause -> {P(okA3)}")
def blocks(fn, tag):
    out = []; cur = None
    for l in open(fn):
        if l.startswith('# echo302'):
            t = l.split(); cur = (int(t[3].split('=')[1]), int(t[4].split('=')[1]), int(t[5].split('=')[1])); out.append([cur, {}])
        elif l.startswith(tag + ' '):
            a, n, x = map(int, l.split()[1:]); out[-1][1][a] = (n, x)
    return {c: d for c, d in out}
Pp, Mm = blocks('predict302.txt', 'P'), blocks('measure302.txt', 'S')
print("B: echo prediction; per (f, window): T_pred = sum S^2/V, T_naive = sum S^2/N, and per-class z (S/sqrt V)")
out = 0; beat_p = beat_n = 0.0; odd = even = 0.0
for key in Mm:
    f = key[0]; V = {a: Pp[key][a][0] + 2 * Pp[key][a][1] for a in range(1, 9)}
    assert all(Pp[key][a][0] == Mm[key][a][0] for a in range(1, 9))
    Tp = sum(Mm[key][a][1] ** 2 / V[a] for a in range(1, 9)); Tn = sum(Mm[key][a][1] ** 2 / Mm[key][a][0] for a in range(1, 9))
    out += not (1.34 <= Tp <= 21.95)
    if f < 2: beat_p += Tp; beat_n += Tn
    if f == 2:
        odd += sum(Mm[key][a][1] ** 2 / V[a] for a in (1, 3, 5, 7)); even += sum(Mm[key][a][1] ** 2 / V[a] for a in (2, 4, 6, 8))
    print(f"  f={f} [{key[1]:.0e},{key[2]:.0e}): T_pred {Tp:6.2f}  T_naive {Tn:6.2f}   z: " + " ".join(f"{Mm[key][a][1]/math.sqrt(V[a]):+.2f}" for a in range(1, 9)))
print(f"B1 {10-out}/10 (f, window) values T_pred in [1.34, 21.95] (at most one outside) -> {P(out <= 1)}")
print(f"B2 Beatty pooled: T_pred {beat_p:.2f} in [16.36, 53.49]; T_naive {beat_n:.2f} > 46.19 -> {P(16.36 <= beat_p <= 53.49 and beat_n > 46.19)}")
print(f"B3 n^(3/2): T_pred odd a {odd:.2f}, even a {even:.2f}, both in [3.57, 26.22] -> {P(3.57 <= odd <= 26.22 and 3.57 <= even <= 26.22)}")
