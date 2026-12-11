"""Referee R4: check of Lemma mw:lem:geom by (a) linear programming in logarithmic
coordinates (unit = ln lambda) and (b) exhaustive enumeration of dyadic boxes for mock
parameters.  Variables: a=log U_min, b=log U_max, e=log E_min, E=log E_max, S=log H.
Slack: product UVE2E3 in (H/(16 delta Lm), H Lp]  ->  a+b+e+E in [S-s1, S+s2], 0<=s1,s2<=1
(valid once 16 delta Lm <= lambda, Lp <= lambda)."""
import numpy as np, itertools, math
from scipy.optimize import linprog

def lp(obj, extra_A, extra_b, S, sense="min"):
    # x = (a,b,e,E)
    A = [[1,-1,0,0],      # a<=b
         [0,0,1,-1],      # e<=E
         [-.5,-.5,-.5,1], # not W1 (closure): E <= 2+(a+b+e)/2
         [0,1,-.5,-.5],   # not W2/W2': b <= 2+(e+E)/2
         [1,1,1,1],       # sum <= S+1
         [-1,-1,-1,-1]]   # sum >= S-1
    b = [0,0,2,2,S+1,-(S-1)]
    A += extra_A; b += extra_b
    c = np.array(obj, float) * (1 if sense=="min" else -1)
    r = linprog(c, A_ub=A, b_ub=b, bounds=[(0,None)]*4, method="highs")
    if r.status != 0: return None
    return r.fun * (1 if sense=="min" else -1), r.x

S = 2000.0
print("LP check, S = log_lambda H =", S)
v,x = lp([0,1,1,0], [], [], S); print("  (i)  min (b+e) over non-Weil boxes = %.3f  vs S/4 = %.3f ; formula (S-1-2)/3 = %.3f" % (v, S/4, (S-3)/3))
v,x = lp([0,0,0,1], [], [], S); print("  (i)  min E_max                       = %.3f  vs S/5 = %.3f ; formula (S-1-4)/4 = %.3f" % (v, S/5, (S-5)/4))
# W4 = not far: (A) a >= E-3   or (B) b+e >= 2E-6   (closures)
for name, exA, exb in [("A: a>=E-3", [[-1,0,0,1]], [3]), ("B: b+e>=2E-6", [[0,-1,-1,2]], [6])]:
    v1,_ = lp([0,0,1,-1], exA, exb, S)      # min e-E   (claim > -10)
    v2,_ = lp([0,1,0,-1], exA, exb, S)      # min b-E   (claim > -6)
    v3,_ = lp([0,1,0,-1], exA, exb, S, "max")  # max b-E (claim < 2)
    print("  (ii) W4 case %-14s min(e-E) = %.3f (claim >-10)  min(b-E) = %.3f (claim >-6)  max(b-E) = %.3f (claim <2)" % (name, v1, v2, v3))
# W3: the two requirements used in Prop far are literally the definition; check consistency: min(b+e) in W3
v,_ = lp([0,1,1,0], [[1,0,0,-1],[0,1,1,-2]], [-3,-6], S); print("  W3: min (b+e) = %.3f (q0 >= H^{1/4} needs >= %.1f)" % (v, S/4))

# (b) exhaustive enumeration, mock parameters: lambda = 2^ell, H = 2^h, product window 2^(h-w1) < UVE2E3 <= 2^(h+w2)
def enum(h, ell, w1, w2):
    n = h + w2 + 1
    cnt = dict(W1=0, W2=0, W3=0, W4=0); bad = 0
    ex = np.arange(n)
    U, V, E2 = np.meshgrid(ex, ex, ex, indexing="ij")
    for s in range(h - w1 + 1, h + w2 + 1):      # log2 of product
        E3 = s - U - V - E2
        ok = E3 >= 0
        u, v, e2, e3 = U[ok], V[ok], E2[ok], E3[ok]
        w1m = (2*e2 >= 4*ell + u + v + e3) | (2*e3 >= 4*ell + u + v + e2)
        w2m = ~w1m & ((2*u >= 4*ell + e2 + e3) | (2*v >= 4*ell + e2 + e3))
        rest = ~w1m & ~w2m
        Emax = np.maximum(e2, e3); Emin = np.minimum(e2, e3); Umax = np.maximum(u, v); Umin = np.minimum(u, v)
        far = rest & (Umin <= Emax - 3*ell) & (Umax + Emin <= 2*Emax - 6*ell)
        near = rest & ~far
        cnt["W1"] += int(w1m.sum()); cnt["W2"] += int(w2m.sum()); cnt["W3"] += int(far.sum()); cnt["W4"] += int(near.sum())
        # claims
        bad += int((rest & (4*(Umax + Emin) < h)).sum())                      # (i) U_max E_min >= H^{1/4}
        bad += int((rest & (5*Emax < h)).sum())                               # (i) E_max >= H^{1/5}
        bad += int((near & ~((Emin > Emax - 10*ell) & (Umax > Emax - 6*ell) & (Umax < Emax + 2*ell))).sum())  # (ii)
    return cnt, bad
for (h, ell, w1, w2) in [(120, 2, 3, 2), (180, 2, 3, 2), (240, 2, 3, 2), (180, 3, 3, 2), (240, 3, 4, 3)]:
    cnt, bad = enum(h, ell, w1, w2)
    tot = sum(cnt.values())
    print("  enum h=log2H=%d ell=log2(lambda)=%d window=%d: boxes %d  W1/W1' %d  W2/W2' %d  W3 %d  W4 %d  violations of Lemma geom: %d ;  W4/(h*ell^2*window) = %.2f"
          % (h, ell, w1+w2, tot, cnt["W1"], cnt["W2"], cnt["W3"], cnt["W4"], bad, cnt["W4"]/(h*ell*ell*(w1+w2))))
