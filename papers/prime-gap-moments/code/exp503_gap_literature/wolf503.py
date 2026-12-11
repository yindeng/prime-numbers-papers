"""Exp 503: compare Wolf's conjecture M_2(x) = 2x^2/pi(x) - A x (arXiv 1705.10766, eq. 13, 20; A_2^(3) = 5.624 fitted
at the single point x = 4e18; Table I: M_2 / (2x^2/pi(x)) = 0.9327 there) with the HL form of exps 36/497:
  M_2(x) = 2x ln x - x ln ln x + C(x) x,  C(x) -> -2 - ln 2pi = -3.838, measured cumulative C = -3.932 at 1e12 (exp 36).
Wolf's prefactor implied by the HL form:  A(x) = 2x/pi(x) - 2 ln x + ln ln x - C(x), which grows like ln ln x.
pi(x) from the Riemann R function (mpmath), checked against the exact pi(1e12) = 37607912018."""
import mpmath as mp
mp.mp.dps = 30
print('# R(1e12) = %.1f  (exact pi(1e12) = 37607912018)' % float(mp.riemannr(mp.mpf(10)**12)))
rows = [  # x, cumulative C(x): exp 36 table (measured) up to 1e12; beyond, C = c_V - 2 + 0.036 with exp 499's c_V
    ('10^7.5', mp.mpf(10)**7.5, -3.952, 'exp 36 measured'),
    ('10^9.5', mp.mpf(10)**9.5, -3.937, 'exp 36 measured'),
    ('10^12', mp.mpf(10)**12, -3.932, 'exp 36 measured'),
    ('4e18', 4*mp.mpf(10)**18, -1.9408 - 2 + 0.036, 'local c_V(1e18) - 2 + 0.036 (offset of exp 36 at 1e12)'),
    ('limit', None, None, ''),
]
for name, x, C, src in rows:
    if x is None: break
    L = mp.log(x); pi = mp.riemannr(x)
    wolf = 2*x/pi                                    # 2x^2/pi(x) divided by x
    hl = 2*L - mp.log(L) + C                         # HL form divided by x
    print('x=%-7s 2x/pi=%.4f HL M2/x=%.4f ratio M2/Wolf=%.4f implied A=%.3f  [C=%.3f: %s]' % (name, wolf, hl, hl/wolf, wolf - hl, C, src))
print('Wolf (1705.10766): A_2^(3)(4e18) = 5.624, ratio 0.9327 (Table I)')
for e in (30, 100, 1000):
    x = mp.mpf(10)**e; L = mp.log(x); pi = mp.riemannr(x)
    print('x=1e%d implied A = %.3f (C = -2 - ln 2pi)' % (e, 2*x/pi - 2*L + mp.log(L) + 2 + mp.log(2*mp.pi)))
