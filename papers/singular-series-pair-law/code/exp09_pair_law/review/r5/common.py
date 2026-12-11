# Referee R5 common code: sieve, local factors, closed-form coefficients (Prop md:prop:poly),
# and an independent contour-integral evaluation of Q_x from the Euler product of Z_x.
import numpy as np, mpmath as mp, math
mp.mp.dps = 30
EUL = float(mp.euler); G1 = float(mp.stieltjes(1)); L2PI = math.log(2 * math.pi); Z2 = float(mp.zeta(0, derivative=2))

def primes_upto(n):
    n = int(n)
    sieve = np.ones((n + 1) // 2, dtype=bool); sieve[0] = False  # index i <-> 2i+1
    for i in range(1, int(n ** 0.5) // 2 + 1):
        if sieve[i]:
            sieve[2 * i * (i + 1)::2 * i + 1] = False
    return np.concatenate(([2], 2 * np.nonzero(sieve)[0] + 1))

def E1(x): return float(mp.e1(x))

def gam(p, x_is_zero, d):
    """gamma_p(x) at a cusp x in {0, +-d}, from Lemma md:lem:local / (md:gcusp) (verified in t1_local.py)."""
    if p == 2: return 2.0
    if d % p == 0: return p / (p - 1)
    return p / (p - 2) if x_is_zero else p * (p - 3) / (p - 2) ** 2

def closed_form(d, P):
    """c_D, K_D and pieces from the closed forms of Prop md:prop:poly; P = array of primes <= Pmax, tails by integrals."""
    Pmax = float(P[-1]); p = P.astype(np.float64); lp = np.log(p)
    odd = p > 2
    nd = (np.array([d % int(q) for q in P[:200]]) != 0)
    ndiv = np.ones(len(P), bool); ndiv[:200] = nd  # primes > P[199]=1223 don't divide d (d small)
    assert d < 1223
    tail2 = E1(math.log(Pmax))            # sum_{p>P} p^-2 ~ int dx/(x^2 ln x)
    C2 = float(np.exp(np.sum(np.log1p(-1 / (p[odd] - 1) ** 2)))) * math.exp(-tail2)
    S = 2 * C2
    for q in P[:200]:
        q = int(q)
        if q > 2 and d % q == 0: S *= (q - 1) / (q - 2)
    div = ~ndiv
    e_d = float(np.sum(lp[div] / (p[div] - 1)))
    tail_l2 = (math.log(Pmax) + 1) / Pmax  # sum_{p>P} ln^2 p/p^2 ~ int ln x/x^2 dx
    f_d = float(np.sum((p[div] + 2) * lp[div] ** 2 / (2 * (p[div] - 1) ** 2))) + 3 * (float(np.sum(lp[ndiv] ** 2 / (p[ndiv] - 1) ** 2)) + tail_l2)
    m5 = ndiv & (p >= 5)
    Pi_d = float(np.exp(np.sum(np.log1p(-1 / (p[m5] - 2) ** 2)))) * math.exp(-tail2)
    lam = float(np.sum(lp[m5] / ((p[m5] - 1) * (p[m5] - 3)))) + 1 / Pmax
    a = [L2PI, 2 * EUL, -1.0, e_d]
    sig2 = sum(a[i] * a[j] for i in range(4) for j in range(i + 1, 4))
    K0 = 1 - Z2 + EUL ** 2 - 2 * G1 + 0.5 * e_d ** 2 - f_d + sig2
    c0 = 2 * EUL + L2PI - 1 + e_d
    if d % 3:
        cD = c0; KD = K0 + 2 * S * Pi_d * math.log(3)
        Qd = lambda L: -Pi_d * math.log(3) + 0 * L
    else:
        cD = c0 + 2 * S * Pi_d; KD = K0 + 2 * S * Pi_d * (EUL + L2PI - 1 + lam)
        Qd = lambda L: -Pi_d * (L + EUL + L2PI - 1 + lam)
    Q0 = lambda L: -(0.5 * L * L + c0 * L + K0) / S
    QD = lambda L: -(0.5 * L * L + cD * L + KD) / S
    return dict(C2=C2, S=S, e_d=e_d, f_d=f_d, Pi_d=Pi_d, lam=lam, K0=K0, c0=c0, cD=cD, KD=KD, Q0=Q0, Qd=Qd, QD=QD)

def contour_Q(d, x_is_zero, P, r=0.1, N=64):
    """Independent: Laurent coefficients at 0 of Z_x(s)/(s(s+1)), Z_x = zeta(s) * prod_p L_{x,p}(s), computed from
    the Euler product directly: prod_p L_{x,p}(s)(1-p^{-1-s})^kappa over p<=Pmax (exact), tail via prime zeta function.
    Returns (q0,q1,q2) with Q_x(L) = q0 + q1 L + q2 L^2."""
    kap = 2 if x_is_zero else 1
    p = P.astype(np.float64); lp = np.log(p)
    g = np.array([gam(int(q), x_is_zero, d) for q in P[:2000]] )
    gfull = (p / (p - 2) if x_is_zero else p * (p - 3) / (p - 2) ** 2); gfull[:2000] = g
    gb = (p - gfull) / (p - 1)
    A, B, C = (-3.0, 6.0, -2.0) if x_is_zero else (-1.0, 1.0, -1.0)
    Wv = []
    for j in range(N):
        s = r * np.exp(2j * np.pi * (j + 0.5) / N)
        ps = np.exp(-s * lp)
        Lf = gb + (gfull - gb) * ps
        Phi = Lf * (1 - ps / p) ** kap
        logG = np.sum(np.log(Phi[2000:])) ; G = np.prod(Phi[:2000]) * np.exp(logG)
        # tail p > Pmax:  ln Phi_p ~ A p^{-2-2s} + B p^{-2-s} + C p^{-2}
        sm = mp.mpc(s.real, s.imag)
        t = 0
        for coef, ex, arr in ((A, 2 + 2 * sm, ps * ps / p ** 2), (B, 2 + sm, ps / p ** 2), (C, mp.mpf(2), 1 / p ** 2)):
            t += coef * (complex(mp.primezeta(ex)) - complex(np.sum(arr)))
        G *= np.exp(t)
        Z = complex(mp.zeta(sm)) * complex(mp.zeta(sm + 1)) ** kap * G
        Wv.append((s, Z / (s * (s + 1))))
    z = {}
    for k in (-3, -2, -1):
        z[k] = sum(w * s ** (-k) for s, w in Wv) / N
    return (2 * z[-1]).real, (2 * z[-2]).real, (z[-3]).real, max(abs(z[k].imag) for k in z)
