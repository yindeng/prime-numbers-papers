"""Exp 129: V*_{z,z'}(theta) (exp 126's size-complete one-swap curve with two dials) and Olshanski's one-point integral,
both as power series in theta (complex z, z').  Exp 126's real-z code is the case z' = z.

  V*_{z,z'} = 1 - [Gamma(z)Gamma(z')]^-1 sum_{n,m} b_n C(z+z'-2-n, m) (-1)^(m+n) Gamma(t+m)/Gamma(t+m+n+2-z-z') theta^(c+n+m),
  b_n = sum_{j+k=n} C(z-1,j) C(z'-1,k) (-z)_j (-z')_k,   t = zz',  c = (1-z)(1-z').
  1 - F(1-theta) = Gamma(t+1)/(Gamma(z+1)Gamma(z'+1)Gamma(c)) sum_{m1,m2,m3} (1-z)_m1(-z)_m1/m1! (1-z')_m2(-z')_m2/m2!
                   (t)_m3 (2-z-z'+m1+m2)_m3/m3! / (c)_m * theta^(c+m)/(c+m),     m = m1+m2+m3   (exact for theta <= 1/2).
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
