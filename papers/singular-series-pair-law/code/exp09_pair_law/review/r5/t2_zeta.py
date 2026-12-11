# Referee R5: numerical test of Lemma md:lem:zeta (i),(ii) and the chi bound.
import mpmath as mp, numpy as np
mp.mp.dps = 20
worst = 0; arg = None
ts = list(np.concatenate([np.arange(1, 30, 0.25), np.arange(30, 300, 3.1), np.geomspace(300, 1e5, 60)]))
for u in [0.5, 0.55, 0.6, 0.75, 0.875, 0.95, 1.0, 1.05, 1.125, 1.5, 2, 3]:
    for t in ts:
        tau = t + 4
        r = abs(mp.zeta(mp.mpc(u, t))) / (5 * tau ** max(0, 1 - u) * mp.log(tau))
        if r > worst: worst, arg = r, (u, t)
print("(i): max |zeta|/(5 tau^beta ln tau) =", float(worst), "at", arg)
# (ii): ratio |zeta(s)|/(tau^{5/8} ln tau) on -1/8<=u<=1/2 and |chi|/tau^{1/2-u}
worst = 0; worstchi = 0
def chi(s): return 2 ** s * mp.pi ** (s - 1) * mp.sin(mp.pi * s / 2) * mp.gamma(1 - s)
for u in [-0.125, -0.1, -0.05, 0, 0.1, 0.25, 0.4, 0.5]:
    for t in ts:
        if t > 2e4: continue
        tau = t + 4; s = mp.mpc(u, t)
        r = abs(mp.zeta(s)) / (tau ** 0.625 * mp.log(tau))
        if r > worst: worst, a1 = r, (u, t)
        c = abs(chi(s)) / tau ** (0.5 - u)
        if c > worstchi: worstchi, a2 = c, (u, t)
print("(ii): max |zeta|/(tau^{5/8} ln tau) =", float(worst), "at", a1)
print("      max |chi|/tau^{1/2-u} =", float(worstchi), "at", a2)
# check Stirling form |chi(u+it)| ~ (t/2pi)^{1/2-u}
for t in [10, 100, 1000]:
    for u in [-0.125, 0.25]:
        print("chi check", u, t, float(abs(chi(mp.mpc(u, t))) / (t / (2 * mp.pi)) ** (0.5 - u)))
# kernel identity
for y in [0.3, 1.0, 1.7, 25.0]:
    f = lambda t: (mp.mpf(y) ** mp.mpc(2, t) / (mp.mpc(2, t) * mp.mpc(3, t))).real
    val = mp.quad(f, mp.linspace(-400, 400, 801)) / (2 * mp.pi)
    print("kernel y=%g: integral(|t|<400) %.6f  claimed %.6f" % (y, val, max(0, 1 - 1 / y)))
# constants
print("zeta(0)", mp.zeta(0), "zeta'(0)", mp.zeta(0, derivative=1), "-ln(2pi)/2", -mp.log(2 * mp.pi) / 2)
print("zeta''(0)", mp.zeta(0, derivative=2), " stieltjes(1)", mp.stieltjes(1))
