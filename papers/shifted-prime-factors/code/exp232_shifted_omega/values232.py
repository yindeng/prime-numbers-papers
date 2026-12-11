"""Exp 232: tabulate predictions (model and analytic) and, given a data file, grade P1-P4.
usage: python3 values232.py model232.txt theory232.json [data232.txt]"""
import sys, json, math
from collections import defaultdict

HE = [10 ** 9, 10 ** 10, 10 ** 11]
X0 = 10 ** 8


def load(fn):
    """returns {band: {k: row}} with row = [MO, Mw, BO, Bw, (PO, Pw)]"""
    t = defaultdict(dict)
    for line in open(fn):
        if line.startswith('#') or not line.strip(): continue
        a = line.split()
        t[int(a[0])][int(a[1])] = [float(v) for v in a[2:]]
    return t


def cum(t, x, col, lo=0):
    out = defaultdict(float)
    for b, rows in t.items():
        if lo < b <= x:
            for k, r in rows.items(): out[k] += r[col]
    return out


def mean(d):
    s = sum(d.values()); return sum(k * v for k, v in d.items()) / s


model = load(sys.argv[1]); th = json.load(open(sys.argv[2]))
data = load(sys.argv[3]) if len(sys.argv) > 3 else None
print('# Exp 232 values. columns per k: M (model)  base (random odd m)' + ('  P (data)  (P-M)/sqrt(M)' if data else ''))
fails = []
for x in HE:
    for name, cm, cb, cp in (('Omega', 0, 2, 4), ('omega', 1, 3, 5)):
        M = cum(model, x, cm); Bs = cum(model, x, cb)
        print(f'\n## x = {x:.0e}, {name}:  model mean {mean(M):.5f}  base mean {mean(Bs):.5f}  model total {sum(M.values()):.1f}  base total {sum(Bs.values()):.1f}')
        if data:
            P = cum(data, x, cp)
            dm = mean(P) - mean(M)
            print(f'   data mean {mean(P):.5f}  data total {sum(P.values()):.0f}  mean diff {dm:+.5f}  P2 {"pass" if abs(dm) <= 0.001 else "FAIL"}')
            if abs(dm) > 0.001: fails.append(('P2', x, name))
        for k in sorted(M):
            if M[k] < 1: continue
            line = f'  k={k:2d}  M={M[k]:14.1f}  base={Bs[k]:14.1f}'
            if data:
                z = (P[k] - M[k]) / math.sqrt(M[k])
                ok = abs(z) <= 4 or M[k] < 100
                line += f'  P={P[k]:12.0f}  z={z:+6.2f}' + ('' if ok else '  P1 FAIL')
                if not ok: fails.append(('P1', x, name, k))
            print(line)
# analytic band (1e8, x]
print('\n## band (1e8, x], Omega: model M vs analytic A (Selberg-Delange type), Erdos-Kac EK, Poisson POI' + (', data P' if data else ''))
for x in HE:
    v = th['vals'][str(x)]
    M = cum(model, x, 0, lo=X0); P = cum(data, x, 4, lo=X0) if data else None
    print(f'x = {x:.0e}  (DFT imag check {v["imag_check"]:.2e}; analytic total at w=1 {v["total_w1"]:.1f}, model total {sum(M.values()):.1f})')
    for k in range(1, 11):
        s = f'  k={k:2d}  M={M[k]:13.1f}  A={v["A"][k]:13.1f} (A/M-1 {v["A"][k]/M[k]-1:+.4f})  EK/M-1 {v["EK"][k]/M[k]-1:+.3f}  POI/M-1 {v["POI"][k]/M[k]-1:+.3f}'
        if data:
            s += f'  P={P[k]:12.0f}  A/P-1 {v["A"][k]/P[k]-1:+.4f}  EK/P-1 {v["EK"][k]/P[k]-1:+.3f}  POI/P-1 {v["POI"][k]/P[k]-1:+.3f}'
        print(s)
if data:
    print('\nfails:', fails if fails else 'none (P1, P2)')
