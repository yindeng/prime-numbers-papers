"""lib level6k: moved from exp717 spt717.py (2026-12-06, exp720); cp_weight and scale_roots unchanged, only this docstring is new.
cp_weight(f, q, l, k): characteristic polynomial mod l (leading coefficient first) of a_q over the Galois orbit of an LMFDB
newform record f of weight k (fields 'dim', 'traces'), via Newton's identities; None if q^dim exceeds the stored traces.
scale_roots(P, c, l): the polynomial whose roots are c times the roots of the monic P."""
from fractions import Fraction
def cp_weight(f, q, l, k):
    """char poly (leading first) of a_q over the orbit of f, weight k, from traces; None if q^d > len(traces)."""
    d = int(f['dim']); t = f['traces']
    if q ** d > len(t): return None
    s = [d]; comb = {0: 1}
    for kk in range(1, d + 1):
        new = {}
        for j, c in comb.items():
            new[j + 1] = new.get(j + 1, 0) + c
            if j >= 1: new[j - 1] = new.get(j - 1, 0) + q ** (k - 1) * c
        comb = new; s.append(sum(c * (d if j == 0 else t[q ** j - 1]) for j, c in comb.items()))
    e = [Fraction(1)]
    for kk in range(1, d + 1): e.append(sum((-1) ** (i - 1) * e[kk - i] * s[i] for i in range(1, kk + 1)) / kk)
    return [int((-1) ** kk * e[kk]) % l for kk in range(d + 1)]
def scale_roots(P, c, l):
    """polynomial whose roots are c * (roots of P), P monic leading first."""
    d = len(P) - 1; return [(P[i] * pow(c, i, l)) % l for i in range(d + 1)]
