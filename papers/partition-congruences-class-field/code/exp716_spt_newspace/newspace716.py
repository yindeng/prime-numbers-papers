"""Exp 716: characteristic polynomials of chi12(Q)*a_Q on the weight-2 newspace of level 6l with Atkin-Lehner signs
w2 = w3 = wl = -1, reduced mod l, from LMFDB newform traces (JSON from the LMFDB API, one file per level).
usage: newspace716.py JSONDIR l,...   prints per l: dim d, then per Q in 5,7,11,13 the char poly mod l (coefficients, leading first)
or 'n/a' when Q^d exceeds the 1000 stored traces."""
import json, os, sys
from fractions import Fraction
QS = (5, 7, 11, 13)
def chi12(q): return 1 if q % 12 in (1, 11) else -1
def load(jdir, l):
    f = os.path.join(jdir, f'n{6 * l}.json')
    d = json.load(open(f))['data']
    return [y for y in d if all(e == -1 for p, e in y['atkin_lehner_eigenvals'])]
def polymul(a, b, l):
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b): r[i + j] = (r[i + j] + x * y) % l
    return r
def charpoly_orbit(f, q, l):
    """prod over the Galois orbit of (x - chi12(q) a_q), mod l, from traces of a_{q^k}; None if q^d > 1000."""
    d = int(f['dim']); t = f['traces']
    if q ** d > len(t): return None
    s = [d]; comb = {0: 1}
    for k in range(1, d + 1):
        new = {}
        for j, c in comb.items():   # a_q * a_{q^j} = a_{q^{j+1}} + q a_{q^{j-1}}
            new[j + 1] = new.get(j + 1, 0) + c
            if j >= 1: new[j - 1] = new.get(j - 1, 0) + q * c
        comb = new
        s.append(sum(c * (d if j == 0 else t[q ** j - 1]) for j, c in comb.items()))
    e = [Fraction(1)]
    for k in range(1, d + 1): e.append(sum((-1) ** (i - 1) * e[k - i] * s[i] for i in range(1, k + 1)) / k)
    ch = chi12(q)   # roots chi*a_i: coefficients (-1)^k e_k chi^k
    out = []
    for k in range(d + 1):
        v = (-1) ** k * e[k] * ch ** k; assert v.denominator == 1; out.append(int(v) % l)
    return out
def charpoly(forms, q, l):
    P = [1]
    for f in forms:
        c = charpoly_orbit(f, q, l)
        if c is None: return None
        P = polymul(P, c, l)
    return P
if __name__ == '__main__':
    jdir = sys.argv[1]
    for l in [int(x) for x in sys.argv[2].split(',')]:
        try: F = load(jdir, l)
        except Exception as ex: print(f"l={l} missing ({type(ex).__name__})"); continue
        print(f"l={l} d={sum(int(f['dim']) for f in F)} forms={[(f['label'], int(f['dim'])) for f in F]}")
        for q in QS:
            if q == l: continue
            P = charpoly(F, q, l); print(f"l={l} Q={q} lmfdb_charpoly {'n/a' if P is None else P}")
