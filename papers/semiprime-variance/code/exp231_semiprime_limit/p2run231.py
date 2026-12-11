"""Exp 231 P2: finite-x z^k extraction (primelab.zkext, exp 229's rule: S(10Y) + [S(10Y)-S(5Y)], beta = 1, L = log x,
pure-model density) against the large-x law (law231.V_int).  usage: python3 p2run231.py out.json"""
import os, sys, json, math
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../lib'))
from primelab import provenance_line
from primelab.zkext import line_sums
from law231 import load, V_int

V = load(); out = sys.argv[1]
res = json.load(open(out)) if os.path.exists(out) else {'provenance': provenance_line(), 'cells': {}}
for th, es in ((0.2, (9, 12, 15, 20, 25, 30, 35, 40)), (0.25, (9, 12, 15, 20, 25, 30))):
    for e in es:
        key = f'{th} {e}'
        if key in res['cells']: continue
        L = e * math.log(10); Y = round(10 ** (e * th))
        m, S = line_sums(L, Y, 10 * Y)
        Sinf = [2 * b - a for a, b in zip(S[5 * Y], S[10 * Y])]
        Vf = [1 - mk - s / mk for mk, s in zip(m, Sinf)]
        Vl = [V_int(V[th], k, math.log(L)) for k in (1, 2, 3, 4)]
        res['cells'][key] = {'theta': th, 'e': e, 'Y': Y, 'm': m, 'Vfin': Vf, 'Vlaw': Vl, 'D': [a - b for a, b in zip(Vf, Vl)]}
        json.dump(res, open(out, 'w'), indent=1)
        print(key, 'D =', [f'{d:+.5f}' for d in res['cells'][key]['D']], ' D*L =', [f'{d * L:+.3f}' for d in res['cells'][key]['D']], flush=True)
