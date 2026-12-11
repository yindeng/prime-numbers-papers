# Referee R5: extra H values (d=2) and small/non-integer H, H<d sanity (d=10), using t4_brute functions.
import sys, math; sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from t4_brute import *
for d, Hs in ((2, [2e5, 5e5, 7.5e5, 2e6, 3e6 + 0.25]), (10, [2, 2.5, 7.3, 10, 15.5, 40])):
    cf = closed_form(d, P8); s, th0, thd = arrays(d, int(max(Hs)) + 2)
    for H in Hs:
        F, R, V0, Vd, wx = evaluate(d, float(H), s, th0, thd); L = math.log(H)
        print("d=%d H=%.2f  F-Q_D=%.4e  R_D=%.4e  F-Q_D-R_D=%.3e  [(V0-1-Q0)=%.3e (Vd-w(d)-Qd)=%.3e]  H^(1/8)*(F-Q-R)=%.3f" %
              (d, H, F - cf['QD'](L), R, F - cf['QD'](L) - R, V0 - 1 - cf['Q0'](L), Vd - wx[d] - cf['Qd'](L), H ** 0.125 * (F - cf['QD'](L) - R)))
