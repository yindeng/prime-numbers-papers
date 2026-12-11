"""Referee R4: (a) exponent bookkeeping for the box bounds of main4/main5 with the paper's parameters
lambda = L0^40, M0 = lambda, Z0 = L0^60, Lm = L0^5, Lp = L0^13, J = L0^20  (exponents of L0 = ln H);
(b) how large H must be for the 'H >= c' steps of Lemma mw:lem:geom / mw:lem:cov."""
import math
lam, M0, Z0, Lm, Lp, J = 40, 40, 60, 5, 13, 20
print("(a) exponents of L0 (per box, before multiplying by the number of boxes)")
W1 = {"Lp*J/Z0": Lp+J-Z0, "Lp*J^.5*L0*lam^-1 * avg 2^omega (L0^3)": Lp+J/2+1-lam+3, "M0^(-1/3)": -M0/3, "Lp/J": Lp-J}
W2 = {"Lp*J/Z0": Lp+J-Z0, "Lp*L0*lam^-1 * avg 2^omega (L0^3)": Lp+1-lam+3, "M0^(-1/3)": -M0/3, "Lp/J": Lp-J}
W3 = {"Lp/lam": Lp-lam, "Lp*(L0^10*L0^11*lam^-2)^(1/2)": Lp+(10+11-2*lam)/2, "M0^(-1/3)": -M0/3, "Lp/J": Lp-J}
W4 = {"Lp*lam^(-10/16)": Lp-10*lam/16, "M0^(-1/3)": -M0/3, "Lp/J": Lp-J}
for name, d, boxes in [("W1", W1, 3), ("W2", W2, 3), ("W3", W3, 3), ("W4 covered", W4, 1)]:
    worst = max(d.values())
    print("  %-11s %s  -> per box L0^%.2f ; times #boxes ~ L0^%d (up to ln L0 powers): L0^%.2f" % (name, {k: round(v, 2) for k, v in d.items()}, worst, boxes, worst+boxes))
print("  W4 exceptional: per box (ln L0)^2 L0^-2, #near boxes L0 (ln L0)^3  ->  (ln L0)^5 / L0   [the final bound]")
print("(b) thresholds (L0 = ln H), solving the stated inequalities with delta = 1:")
def solve(f, lo=10.0, hi=1e12):
    # smallest L0 in [lo,hi] beyond which f(L0) >= 0 (f increasing eventually); bisection on the last sign change
    for _ in range(200):
        mid = math.sqrt(lo*hi)
        if f(mid) >= 0: hi = mid
        else: lo = mid
    return hi
print("  E_max >= H^(1/5):   H^(1/5) >= 16 L0^165        L0 >= %.3g" % solve(lambda L: L/5 - math.log(16) - 165*math.log(L)))
print("  UmaxEmin >= H^(1/4): H^(1/12) >= (16 L0^85)^(1/3) L0 >= %.3g" % solve(lambda L: L/12 - (math.log(16)+85*math.log(L))/3))
print("  Z > H^(1/6):        H^(1/30) >= L0^480          L0 >= %.3g" % solve(lambda L: L/30 - 480*math.log(L)))
print("  lam^6 E2^(-1/2) <= H^(-1/11) (E2=H^(1/5)): H^(1/110) >= L0^240   L0 >= %.3g" % solve(lambda L: L/110 - 240*math.log(L)))
print("  [6 L0^11 H^(1/200-1/11)]^(1/16) <= H^(-1/200):  L0 >= %.3g" % solve(lambda L: -(math.log(6)+11*math.log(L)+L*(1/200-1/11))/16 - L/200))
print("  2 H^(-1/200) <= L0^(-25):                        L0 >= %.3g" % solve(lambda L: L/200 - math.log(2) - 25*math.log(L)))
# omega: need 128^omega(q0) <= H^(1/200) for ALL q0 up to ~H^(1/3) (near boxes with a small U_min have large variables ~ H^(1/3))
# worst case q0 = primorial: sum_{p<=P} ln p ~ P <= L0/3, omega = pi(P) ~ P/ln P * (1 + 1/ln P)
def f(L):
    P = L/3; om = P/math.log(P)*(1+1/math.log(P)); return L/200 - 7*math.log(2)*om
L = solve(f, 1e3, 1e300)
print("  128^omega(q0) <= H^(1/200) for all q0 <= H^(1/3):  L0 = ln H >= %.3g, i.e. ln ln H >= %.0f" % (L, math.log(L)))
