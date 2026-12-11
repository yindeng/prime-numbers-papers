"""The z-measure one-point law and the size-complete one-swap variance curve (H15).

Moved from exp129 (`series129.py`: Vstar, one_minus_F; logic unchanged). Exp126 has the real-z special case (`hlstar126.py`).

  Vstar(z, zp, theta): the limit of Var_W / diagonal for windows Y = x^theta from the one-swap (circle-method) heuristic with
      size-complete amplitudes, two dials z, z' (z' = conj z for complex z^Omega); a double power series.
  one_minus_F(z, zp, theta): 1 - F_{z,z'}(1 - theta) from Olshanski's one-point density (math/9804086 Thm 5.10), exact for
      theta <= 1/2.  Exp129 proves the two series agree term by term, so Vstar = F_{z,z'}(1 - theta) for theta <= 1/2.
"""
import mpmath as mp

mp.mp.dps = 40


def Vstar(z, zp, theta, N=120, M=400):
    z = mp.mpc(z); zp = mp.mpc(zp); th = mp.mpf(theta)
    t = z * zp; c = (1 - z) * (1 - zp)
    a = [mp.binomial(z - 1, j) * mp.rf(-z, j) for j in range(N + 1)]
    ap = [mp.binomial(zp - 1, k) * mp.rf(-zp, k) for k in range(N + 1)]
    tot = mp.mpc(0)
    for n in range(N + 1):
        b = mp.fsum(a[j] * ap[n - j] for j in range(n + 1))
        if b == 0:
            continue
        beta = z + zp - 2 - n
        pref = b * (-1) ** n * th ** n
        for m in range(M + 1):
            cm = mp.binomial(beta, m)
            if cm == 0:
                break
            term = pref * cm * (-1) ** m * mp.exp(mp.loggamma(t + m) - mp.loggamma(t + m + n + 2 - z - zp)) * th ** m
            tot += term
            # stop on the fully scaled term (review): testing the inner sum alone truncated rows early above 1/2)
            if m > 10 and abs(term) < mp.mpf(10) ** -30 * (1 + abs(tot)):
                break
    return 1 - tot * th ** c / (mp.gamma(z) * mp.gamma(zp))


def one_minus_F(z, zp, theta, M=80):
    z = mp.mpc(z); zp = mp.mpc(zp); th = mp.mpf(theta)
    t = z * zp; c = (1 - z) * (1 - zp)
    pre = mp.gamma(t + 1) / (mp.gamma(z + 1) * mp.gamma(zp + 1) * mp.gamma(c))
    A = [mp.rf(1 - z, m) * mp.rf(-z, m) / mp.factorial(m) for m in range(M)]
    B = [mp.rf(1 - zp, m) * mp.rf(-zp, m) / mp.factorial(m) for m in range(M)]
    tot = mp.mpc(0)
    for m1 in range(M):
        for m2 in range(M - m1):
            for m3 in range(M - m1 - m2):
                m = m1 + m2 + m3
                tot += (A[m1] * B[m2] * mp.rf(t, m3) * mp.rf(2 - z - zp + m1 + m2, m3) / mp.factorial(m3)
                        / mp.rf(c, m) * th ** (c + m) / (c + m))
    return pre * tot


# --- moved from exp138 theory138.py (logic unchanged), exp142 ---
# rho_z(t) = 1 - V*_{z,z'}(t) as a series t^kappa sum_j a_j t^j; conv(cz, cw, th) = P(Abar_z + Abar_w <= th) for
# independent levels with distribution functions rho_z, rho_w (the exp138 convolution law: V2 = 1 - conv);
# laws(z, w, th) returns the convolution, max and plain predictions for the pair window variance.
def rho_coeffs(z, zp, J=60, M=400):
    """(kappa, [a_0..a_J]) with rho(t) = t^kappa sum_j a_j t^j; same series as primelab.zmeasure.Vstar."""
    z = mp.mpc(z); zp = mp.mpc(zp)
    t = z * zp; c = (1 - z) * (1 - zp)
    a = [mp.binomial(z - 1, j) * mp.rf(-z, j) for j in range(J + 1)]
    ap = [mp.binomial(zp - 1, k) * mp.rf(-zp, k) for k in range(J + 1)]
    out = [mp.mpc(0)] * (J + 1)
    for n in range(J + 1):
        b = mp.fsum(a[j] * ap[n - j] for j in range(n + 1))
        if b == 0:
            continue
        beta = z + zp - 2 - n
        for m in range(J + 1 - n):
            cm = mp.binomial(beta, m)
            out[n + m] += b * (-1) ** (n + m) * cm * mp.exp(mp.loggamma(t + m) - mp.loggamma(t + m + n + 2 - z - zp))
    g = mp.gamma(z) * mp.gamma(zp)
    return c, [x / g for x in out]


def rho(coef, th):
    k, a = coef
    th = mp.mpf(th)
    return th ** k * mp.fsum(aj * th ** j for j, aj in enumerate(a))


def conv(cz, cw, th):
    """P(Abar_z + Abar_w <= th) from the two series."""
    kz, a = cz; kw, b = cw
    th = mp.mpf(th); tot = mp.mpc(0)
    for j, aj in enumerate(a):
        for k, bk in enumerate(b):
            al = kz + j; be = kw + k
            tot += aj * bk * mp.exp(mp.loggamma(al + 1) + mp.loggamma(be + 1) - mp.loggamma(al + be + 1)) * th ** (al + be)
    return tot


def laws(z, w, th, J=60):
    """Pair (z, w) at window exponent th: dict of conv / max / plain predictions for V2 (real parts)."""
    cz = rho_coeffs(z, mp.conj(z), J); cw = rho_coeffs(w, mp.conj(w), J)
    rz, rw = rho(cz, th), rho(cw, th)
    pl_z = (cz[0], cz[1][:1]); pl_w = (cw[0], cw[1][:1])
    return dict(conv=float(mp.re(1 - conv(cz, cw, th))), maxlaw=float(mp.re(1 - rz * rw)),
                plain=float(mp.re(1 - conv(pl_z, pl_w, th))),
                Vz=float(mp.re(1 - rz)), Vw=float(mp.re(1 - rw)))
