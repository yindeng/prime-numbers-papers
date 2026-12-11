"""Exp 212: per-shape local factors (average over x only) for the five terms, by relation pattern of (d, e) mod l:
P0 none, Pd l|d, Pe l|e, Pm l|e-d, Pp l|e+d, Pall l|d and l|e. Closed forms by exact enumeration + interpolation (as
closed212.py), checked on held-out primes. Then a brute-force 2D sum num = sum_{d<e} Fbar(d,e) w(d+e) for small bands, to
check the one-dimensional reduction in exp 197's centring. Usage: python3 shape212.py N1 N2 -> stdout"""
import sys, math
import numpy as np
import sympy as sp
from fractions import Fraction as Fr
sys.path.insert(0, '../../lib')
from primelab.sieve import primes_upto
L = sp.symbols('l')
REP = {'P0': lambda l: (1, 3), 'Pd': lambda l: (0, 1), 'Pe': lambda l: (1, 0), 'Pm': lambda l: (1, 1), 'Pp': lambda l: (1, l - 1), 'Pall': lambda l: (0, 0)}
TERMS = ('b', '4', '3a', '3b', '2')
def avgx(l, d, e, term):
    tot = Fr(0); Lf = Fr(l, l - 1)
    for x in range(l):
        s = [x % l, (x + d) % l, (x + e) % l, (x + d + e) % l]; c = (2 * x + d + e) % l == 0
        mu = Lf if c else Fr(l * (l - 2), (l - 1) ** 2)
        if term == '4': v = Lf ** 4 if all(s) else 0
        elif term == '3a': v = Lf ** 3 * mu if s[0] and s[1] and s[2] else 0
        elif term == '3b': v = Lf ** 3 * mu if s[0] and s[1] and s[3] else 0
        elif term == '2': v = Lf ** 2 * mu * mu if s[0] and s[1] else 0
        else:
            n = 1 if d % l == 0 else 2; Rb = Lf ** 2 if c else Lf ** 2 * Fr(l - 1 - n, l - 1)
            v = Lf ** 2 * Rb if s[0] and s[1] else 0
        tot += v
    return tot / l
FORM = {}
PR = [11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59]
for pat, rep in REP.items():
    for term in TERMS:
        pts = [(l, avgx(l, *rep(l), term) * l * (l - 1) ** 8) for l in PR]
        expr = sp.simplify(sp.interpolate([(sp.Integer(a), sp.Rational(b.numerator, b.denominator)) for a, b in pts], L) / (L * (L - 1) ** 8))
        for l in (61, 67, 101, 7):
            v = avgx(l, *rep(l), term); assert sp.Rational(v.numerator, v.denominator) == expr.subs(L, l), (pat, term, l)
        FORM[pat, term] = sp.lambdify(L, expr, 'numpy')

def Fbar_tables(M):
    """multiplicative tables over m <= M for each term: ratio to generic of the factor at primes l >= 5 dividing m in each
    role, plus generic logs; l = 3 is handled exactly per shape (d, e mod 3)."""
    ps = primes_upto(M)[3:].astype(float)                        # l >= 7 (3 and 5 exact per shape)
    gen = {t: float(np.log(FORM['P0', t](ps)).sum()) for t in TERMS}   # products over 5 <= l <= M (finite: tail ~ 1/(M ln M))
    tabs = {}
    for t in TERMS:
        for pat in ('Pd', 'Pe', 'Pm', 'Pp'):
            a = np.ones(M + 1)
            r = FORM[pat, t](ps) / FORM['P0', t](ps)
            for l, rv in zip(ps.astype(int), r): a[::l] *= rv
            tabs[t, pat] = a
        # correction for l dividing both d and e (then all four relations hold)
        a = np.ones(M + 1); r = FORM['Pall', t](ps) / (FORM['Pd', t](ps) * FORM['Pe', t](ps) * FORM['Pm', t](ps) * FORM['Pp', t](ps) / FORM['P0', t](ps) ** 3)
        for l, rv in zip(ps.astype(int), r): a[::l] *= rv
        tabs[t, 'g'] = a
    return gen, tabs

V35 = {(l, t): np.array([[float(avgx(l, dm, em, t)) for em in range(l)] for dm in range(l)]) for l in (3, 5) for t in TERMS}
def l35(t, d, e):
    """exact factors at l = 3 and 5 (x averaged) for d (int) and array e."""
    return V35[3, t][d % 3][e % 3] * V35[5, t][d % 5][e % 5]

if __name__ == '__main__':
    N1, N2 = int(float(sys.argv[1])), int(float(sys.argv[2]))
    sys.path.insert(0, '../exp211_b_asymptotic')
    M = N2 + 2; gen, tabs = Fbar_tables(M)
    # w(s): number of odd x >= 1 with N1 <= 2x + s < N2
    def w(s):
        lo = np.maximum((N1 - s + 1) // 2, 1); hi = (N2 - 1 - s) // 2
        lo = lo + (lo % 2 == 0); hi = hi - (hi % 2 == 0); return np.where(hi >= lo, (hi - lo) // 2 + 1, 0).astype(float)
    sign = {'b': 1, '4': -1, '3a': 1, '3b': 1, '2': -2}
    num = 0.0
    for d in range(2, N2 // 2, 2):
        e = np.arange(d + 2, N2 - d, 2)
        if len(e) == 0: break
        g = np.gcd(d, e); wt = w(d + e)
        tot = np.zeros(len(e))
        for t in TERMS:
            f = math.exp(gen[t]) * tabs[t, 'Pd'][d] * tabs[t, 'Pe'][e] * tabs[t, 'Pm'][e - d] * tabs[t, 'Pp'][e + d] * tabs[t, 'g'][g] * l35(t, d, e)
            tot += sign[t] * f
        num += 16 * float((tot * wt).sum())
    print(f'brute-force 2D: N in [{N1}, {N2}): num = {num:.6e}, num/N1^2 = {num / N1 ** 2:+.6f}')
