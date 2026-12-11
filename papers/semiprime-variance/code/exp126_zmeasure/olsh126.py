"""Exp 126: exact 1 - F_z(1 - theta) for theta <= 1/2 from Olshanski's one-point density of the Thoma process
(math/9804086, Thm 5.10, z' = z), expanded as a series (literature agent's expansion, Oct 28):
  rho_1(x) = Gamma(z^2+1)/(Gamma(z+1)^2 Gamma(c)) y^(c-1) sum_{m1,m2,m3} (-z)_{m1}(1-z)_{m1}(-z)_{m2}(1-z)_{m2}(z^2)_{m3}
             (2-2z+m1+m2)_{m3} / (m1! m2! m3! (c)_m) y^m,   y = 1 - x,  c = (1-z)^2,  m = m1+m2+m3,
so 1 - F_z(1 - theta) = int_0^theta rho_1 dy = prefactor * sum T theta^(c+m)/(c+m).  Exact for theta <= 1/2."""
import mpmath as mp
mp.mp.dps = 30


def one_minus_F(z, theta, M=80):
    z = mp.mpf(z); th = mp.mpf(theta); c = (1 - z) ** 2
    pre = mp.gamma(z * z + 1) / (mp.gamma(z + 1) ** 2 * mp.gamma(c))
    tot = mp.mpf(0)
    for m1 in range(M):
        a1 = mp.rf(-z, m1) * mp.rf(1 - z, m1) / mp.factorial(m1)
        if a1 == 0 and m1 > 0: break
        for m2 in range(M - m1):
            a2 = mp.rf(-z, m2) * mp.rf(1 - z, m2) / mp.factorial(m2)
            if a2 == 0 and m2 > 0: break
            for m3 in range(M - m1 - m2):
                m = m1 + m2 + m3
                t = a1 * a2 * mp.rf(z * z, m3) * mp.rf(2 - 2 * z + m1 + m2, m3) / (mp.factorial(m3) * mp.rf(c, m)) \
                    * th ** (c + m) / (c + m)
                tot += t
    return pre * tot
