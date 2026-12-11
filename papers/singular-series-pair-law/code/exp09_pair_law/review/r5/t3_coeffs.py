# Referee R5: closed forms of Prop md:prop:poly vs table in Remark md:rem:num vs independent contour evaluation.
import sys, time; sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from common import *
t0 = time.time()
P8 = primes_upto(10 ** 8); print("primes <=1e8:", len(P8), "t=%.1f" % (time.time() - t0))
P6 = P8[P8 <= 2 * 10 ** 6]
table = {2: (1.32032363, 2.68545558, 2.93767436), 4: (1.32032363, 2.68545558, 2.93767436), 6: (2.64064726, 7.56437990, 10.19999140),
         10: (1.76043151, 3.08781505, 5.20733580), 30: (3.52086302, 10.13154846, 14.12684547)}
for d in (2, 4, 6, 10, 30, 14, 42):
    cf = closed_form(d, P8)
    print("\nd=%d  closed forms: S(D)=%.8f c_D=%.8f K_D=%.8f  K_0=%.8f e_d=%.8f f_d=%.8f Pi_d=%.8f lam_d=%.8f" %
          (d, cf['S'], cf['cD'], cf['KD'], cf['K0'], cf['e_d'], cf['f_d'], cf['Pi_d'], cf['lam']))
    if d in table: print("      table       : S(D)=%.8f c_D=%.8f K_D=%.8f" % table[d])
    a0, a1, a2, im0 = contour_Q(d, True, P6)
    b0, b1, b2, im1 = contour_Q(d, False, P6)
    S = cf['S']
    print("      contour Q_0 : -S*Q_0 = %.8f L^2 + %.8f L + %.8f   (closed: 0.5, %.8f, %.8f)" % (-S * a2, -S * a1, -S * a0, cf['c0'], cf['K0']))
    print("      contour Q_d : %.8f L^2 + %.8f L + %.8f   (closed: 0, %.8f, %.8f)" % (b2, b1, b0, cf['Qd'](1.0) - cf['Qd'](0.0), cf['Qd'](0.0)))
    print("      contour     : c_D=%.8f K_D=%.8f lead=%.8f   [imag parts < %.1e]" % (-S * (a1 + 2 * b1), -S * (a0 + 2 * b0), -S * (a2 + 2 * b2), max(im0, im1)))
print("t=%.1f" % (time.time() - t0))
