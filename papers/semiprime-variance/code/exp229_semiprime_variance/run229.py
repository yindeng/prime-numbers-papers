"""Exp 229: one-swap line sums S_k (k = 1..4) and extracted densities m_k for every cell of a plan (registered rule, pred229.txt).
usage: python3 run229.py A|B out.json [dials file, default dials24.txt]
  plan A (planA.txt: e x0 N theta): one point L = log(x0 + N/2), Y = round(x0^theta).
  plan B (exp 27's range [X, 2X), X = 2^34, H = 2^i, i = 10..19): L at X, 1.5X, 2X (Simpson).
  Qmax = 10 Y; S = S(10Y) + [S(10Y) - S(5Y)] (tail estimate); beta = 1 (exp 133's coprimality factor, confirmed in exp 137).
Uses ext229t (Taylor version of ext229; amendment in pred229.txt). Results are cached in out.json (one entry per (L, Y))."""
import os, sys, json, math, subprocess
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../lib'))
from primelab import provenance_line

HERE = os.path.dirname(os.path.abspath(__file__))


def ext(L, Y, dials):
    with open(os.path.join(HERE, dials)) as f:
        out = subprocess.run([os.path.join(HERE, 'ext229t'), f'{L:.17g}', str(Y), str(10 * Y), '1'], stdin=f,
                             capture_output=True, text=True, check=True).stdout.strip().split('\n')
    m = [float(v) for v in out[0].split()[1:]]
    rows = {int(l.split()[0]): [float(v) for v in l.split()[1:]] for l in out[1:]}
    s5, s10 = rows[5 * Y], rows[10 * Y]
    return {'L': L, 'Y': Y, 'm': m, 'S5': s5, 'S10': s10, 'S': [b + (b - a) for a, b in zip(s5, s10)]}


def cells(plan):
    if plan == 'A':
        for l in open(os.path.join(HERE, 'planA.txt')):
            e, x0, N, th = l.split()
            x0, N, th = float(x0), int(N), float(th)
            yield f'A h{e} th{th}', [(math.log(x0 + N / 2), round(x0 ** th), 1.0)]
    else:
        X = 2.0 ** 34
        for i in range(10, 20):
            yield f'B i{i}', [(math.log(c * X), 2 ** i, w) for c, w in ((1, 1 / 6), (1.5, 4 / 6), (2, 1 / 6))]


def main(plan, out, dials='dials24.txt'):
    res = json.load(open(out)) if os.path.exists(out) else {'provenance': provenance_line(), 'dials': dials, 'cells': {}}
    for name, pts in cells(plan):
        for L, Y, w in pts:
            key = f'{L:.12f} {Y}'
            if key not in res['cells']:
                r = ext(L, Y, dials); r['name'] = name; r['w'] = w
                res['cells'][key] = r
                json.dump(res, open(out, 'w'), indent=1)
                print(name, key, r['m'], r['S'], flush=True)


if __name__ == '__main__':
    main(*sys.argv[1:])
