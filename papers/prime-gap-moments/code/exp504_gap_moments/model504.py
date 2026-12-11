"""Exp 504: no-fit HL forward-distance model (lib gapmodel, orders R = 2..5) for e_k, k = 2, 3, 4:
m_k = E g^k / (k! L^k) from gap_moment, e_k = (1 - m_k) 2L/(k-1) - ln L.
Usage: python3 model504.py L1 L2 ... [--hmult=25]"""
import sys, math
from primelab import provenance_line
from primelab import gapmodel as gm
Ls = [float(a) for a in sys.argv[1:] if not a.startswith('--')]
hm = 25.0
for a in sys.argv[1:]:
    if a.startswith('--hmult'): hm = float(a.split('=')[1])
kmax = int(hm*max(Ls)) + 12
t4 = gm.tables(kmax); t5 = gm.tables5(kmax)
print(provenance_line()); print('# kmax=%d hmult=%g' % (kmax, hm))
for L in Ls:
    for R in (2, 3, 4, 5):
        P0 = gm.P_full(L, R, 0, t4, hm, t5)[0]
        e = [(1 - gm.gap_moment(k, L, P0))*2*L/(k - 1) - math.log(L) for k in (2, 3, 4)]
        print('L=%.3f R=%d ' % (L, R) + ' '.join('e%d=%.5f' % (k, x) for k, x in zip((2, 3, 4), e)) + ' P0(hmax)=%.1e' % float(P0[-1]), flush=True)
