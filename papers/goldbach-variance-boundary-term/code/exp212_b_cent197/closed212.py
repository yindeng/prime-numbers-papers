"""Exp 212: closed forms (rational in l) of the local averages of local212.py, by exact enumeration with Fractions at
primes 11..113 and polynomial interpolation of A * l^2 (l-1)^8; verified exactly at 127..199 and at l = 3, 5, 7.
Writes closed212_forms.py (sympy expressions as strings) and prints them."""
import sympy as sp
from fractions import Fraction as Fr
L = sp.symbols('l')

def avg_exact(l, prof, yes, term):
    tot = Fr(0); Lf = Fr(l, l - 1)
    for x in range(l):
        for d in range(l):
            e = (0 if yes else 1) if prof == 'e' else (d + (0 if yes else 2)) % l
            s = [x % l, (x + d) % l, (x + e) % l, (x + d + e) % l]; c = (2 * x + d + e) % l == 0
            mu = Lf if c else Fr(l * (l - 2), (l - 1) ** 2)
            if term == '4': v = Lf ** 4 if all(s) else 0
            elif term == '3a': v = Lf ** 3 * mu if s[0] and s[1] and s[2] else 0
            elif term == '3b': v = Lf ** 3 * mu if s[0] and s[1] and s[3] else 0
            elif term == '2': v = Lf ** 2 * mu * mu if s[0] and s[1] else 0
            else:
                n = 1 if d % l == 0 else 2
                Rb = Lf ** 2 if c else Lf ** 2 * Fr(l - 1 - n, l - 1)
                v = Lf ** 2 * Rb if s[0] and s[1] else 0
            tot += v
    return tot / (l * l)

PR = [11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67]
forms = {}
for prof in ('e', 'd'):
    for yes in (False, True):
        for term in ('b', '4', '3a', '3b', '2'):
            pts = [(l, avg_exact(l, prof, yes, term) * l ** 2 * (l - 1) ** 8) for l in PR]
            poly = sp.interpolate([(sp.Integer(a), sp.Rational(b.numerator, b.denominator)) for a, b in pts], L)
            expr = sp.simplify(poly / (L ** 2 * (L - 1) ** 8))
            for l in (71, 73, 101, 127, 199, 3, 5, 7):
                v = avg_exact(l, prof, yes, term)
                assert sp.Rational(v.numerator, v.denominator) == expr.subs(L, l), (prof, yes, term, l)
            forms[(prof, yes, term)] = sp.factor(expr)
            print(prof, 'yes' if yes else 'no ', term, ':', forms[(prof, yes, term)])
open('closed212_forms.py', 'w').write('FORMS = {\n' + ''.join(f'    {k!r}: {str(v)!r},\n' for k, v in forms.items()) + '}\n')
