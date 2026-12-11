# Referee R5: brute-force evaluation of F_D(H), V_x(H), R_D(H) from the definitions (md:sM),(md:F),(md:V),(md:R)
# and comparison with Q_D(ln H), w_H(x)+Q_x(ln H).
import sys, time, math; sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from common import *
t0 = time.time()
P8 = primes_upto(10 ** 8)
p8 = P8.astype(np.float64)
tail2 = E1(math.log(1e8))

def arrays(d, N):
    """s_D(h) for 0<=h<=N (entries at h in {0,d} meaningless), theta_0(n), theta_d(n) for 0<=n<=N+d (entry 0 meaningless)."""
    M = N + d + 1
    Pm = P8[P8 <= M + d]
    # generic constants (infinite products)
    gen = np.array([(q >= 5) and (d % q != 0) for q in P8[:300]]); m = np.ones(len(P8), bool); m[:300] = gen
    Kgen = float(np.exp(np.sum(np.log1p(-4 / (p8[m] - 2) ** 2)))) * math.exp(-4 * tail2)
    s = np.full(M, Kgen); th0 = np.ones(M); thd = np.ones(M)
    idx = np.arange(M)
    B0 = 1.0; Bd = 1.0   # prod of gbar over primes with gbar != 0 (finite part; tail below)
    for q in Pm:
        q = int(q)
        if q == 2:
            s[1::2] = 0; s[0::2] *= 2
            th0[1::2] = 0; th0[0::2] *= 2; thd[1::2] = 0; thd[0::2] *= 2
            continue
        if d % q == 0:
            g0 = q / (q - 1); gen_ = q * (q - 2) / (q - 1) ** 2
            mult = np.full(q, gen_); mult[0] = g0
            s *= mult[idx % q] if q < 50 else 1.0
            if q >= 50: raise SystemExit("d too large")
            for th in (th0, thd):
                gb = (q - g0) / (q - 1); th *= gb; th[0::q] *= g0 / gb
            continue
        g0 = q / (q - 2); g1 = q * (q - 3) / (q - 2) ** 2
        if q == 3:
            r = idx % 3
            s[r == 0] *= 3; s[r != 0] = 0          # classes +-d are the two nonzero classes
            th0[r != 0] = 0; th0[r == 0] *= 3      # gbar_3(0)=0, gamma_3(0)=3
            thd *= 1.5; thd[r == 0] = 0            # gamma_3(d)=0, gbar_3(d)=3/2
            continue
        G = q * (q - 4) / (q - 2) ** 2
        s[0::q] *= g0 / G
        s[d % q::q] *= g1 / G
        s[(-d) % q::q] *= g1 / G
        gb0 = (q - g0) / (q - 1); gbd = (q - g1) / (q - 1)
        th0[0::q] *= g0 / gb0; thd[0::q] *= g1 / gbd
    # prod of gbar_p over all p>=5, p not| d, computed with log1p (a naive running product has a rounding bias
    # of order 1e-10, which is visible at H=1e7):  gbar-1 = -(gamma-1)/(p-1), gamma_p(0)-1=2/(p-2), gamma_p(d)-1=(p-4)/(p-2)^2
    pg = p8[m]
    B0 = math.exp(float(np.sum(np.log1p(-2 / ((pg - 2) * (pg - 1))))) - 2 * tail2)
    Bd = math.exp(float(np.sum(np.log1p(-(pg - 4) / ((pg - 2) ** 2 * (pg - 1))))) - 1 * tail2)
    return s, th0 * B0, thd * Bd

def evaluate(d, H, s, th0, thd):
    K = int(math.ceil(H)) - 1                      # integers |h|<H are |h|<=K
    w = lambda a: np.maximum(0.0, 1 - np.abs(a) / H)
    h = np.arange(1, K + 1)
    term = w(h) * (s[1:K + 1] - 1)
    if d <= K: term[d - 1] = 0
    Ssum = 2 * math.fsum(term)                      # h=0 excluded, s_D even in h
    wx = {0: 1.0, d: max(0.0, 1 - d / H), -d: max(0.0, 1 - d / H)}
    # V_0
    V0 = 2 * math.fsum(w(h) * (th0[1:K + 1] - 1))
    # V_d: h != d, |h|<H ; theta_d(|h-d|)
    hh = np.arange(-K, K + 1); n = np.abs(hh - d); msk = n != 0
    Vd = math.fsum((w(hh) * (thd[n] - 1))[msk])
    F = Ssum - sum(wx.values()); R = Ssum - V0 - 2 * Vd
    return F, R, V0, Vd, wx

if __name__ == '__main__':
    for d in (2, 6, 10):
        cf = closed_form(d, P8)
        Hs = [100, 316.2278, 1000, 3162.2777, 10 ** 4, 31622.7766, 10 ** 5, 10 ** 5 + 0.5, 316227.766, 10 ** 6, 10 ** 6 + 1 / 3, 4 * 10 ** 6, 10 ** 7]
        s, th0, thd = arrays(d, int(max(Hs)) + 2)
        print("\nd=%d   (t=%.0fs)" % (d, time.time() - t0))
        print("%14s %12s %12s %12s | %12s %12s | %10s %10s" % ("H", "F_D(H)", "Q_D(lnH)", "F-Q", "R_D(H)", "F-Q-R", "V0-1-Q0", "Vd-wd-Qd"))
        for H in Hs:
            F, R, V0, Vd, wx = evaluate(d, float(H), s, th0, thd)
            L = math.log(H)
            e0 = V0 - 1 - cf['Q0'](L); ed = Vd - wx[d] - cf['Qd'](L)
            print("%14.4f %12.6f %12.6f %12.3e | %12.3e %12.3e | %10.2e %10.2e   sqrt(H)*(e0,ed)=(%.3f,%.3f)" %
                  (H, F, cf['QD'](L), F - cf['QD'](L), R, F - cf['QD'](L) - R, e0, ed, e0 * H ** 0.5, ed * H ** 0.5))
    print("t=%.0f" % (time.time() - t0))
