# Exp 370 post hoc: decay exponent fitted from the exact sums C_a(2^L) themselves (L = 60..120), against the
# automaton's effective rate (theory370_out.txt 'eff'), which follows the state vector before the final projection.
import math, re
from tm370 import exact_dyadic
eff = {}
for l in open('theory370_out.txt'):
    if l.startswith('RATE'): d = dict(re.findall(r'(\w+)=([^ ]+)', l)); eff[int(d['a'])] = float(d['eff'])
def fitted(a, L0=60, L1=120, step=6):
    # growth of max |sum| over blocks of L (robust to oscillating signs), log2 per bit
    pts = []
    for L in range(L0, L1 + 1, step):
        m = max(abs(exact_dyadic(a, k)) for k in range(L, L + step))
        pts.append((L, math.log2(m) if m else float('nan')))
    (x0, y0), (x1, y1) = pts[0], pts[-1]
    return (y1 - y0) / (x1 - x0)
out = []
for a in list(range(3, 102, 2)) + [241, 205, 167, 745, 479, 961]:
    f = fitted(a); out.append((a, f, eff[a]))
    print('a=%d fitted_log2_growth=%.4f eff=%.4f diff=%+.4f exponent_fitted=%.4f' % (a, f, eff[a], f - eff[a], f - 1))
diffs = [abs(f - e) for a, f, e in out]
print('max |fitted - eff| = %.4f over %d values of a' % (max(diffs), len(out)))
