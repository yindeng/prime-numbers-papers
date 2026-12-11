"""Exp 126: the size-complete HL (one-swap) curve V*(theta) for real z.

Lines a/q, amplitude A_q/mean = (1/q) sum_{d|q} z^{omega(d)} mu(q/d) (1 - log d/log x)_+^{z-1}.  In the limit x -> oo the
prime sizes u = log p/log x of q form a Poisson process (intensity du/u) with four weights per prime (in d and d': z^2,
in one only: -z, in neither: 1); the resolved line mass up to q = x^theta, divided by the diagonal (Selberg–Delange ratio
Gamma(z)^2/Gamma(z^2)), is a convolution of power-law measures t^{w-1}/Gamma(w) (w = z^2, -z, -z, 1).  Evaluating the
finite-part (Hadamard) integrals in closed form (Beta functions) gives a double power series:
  V*(theta) = 1 - Gamma(z)^-2 sum_{n,m>=0} b_n C(2z-2-n, m) (-1)^(m+n) Gamma(z^2+m)/Gamma(z^2+m+n+2-2z) theta^(kappa+n+m),
  b_n = sum_{j+k=n} C(z-1,j) C(z-1,k) (-z)_j (-z)_k,   kappa = (z-1)^2.
Check: z = 2 gives 1 - (1 - 2 theta)^3 (the classical d_2 answer).  Derived for theta <= 1/2 (lines resolved up to
q ~ sqrt x); values beyond are an extrapolation.
"""
import sys
import mpmath as mp

mp.mp.dps = 40


def Vstar(z, theta, N=120, M=400):
    z = mp.mpf(z); th = mp.mpf(theta); kap = (z - 1) ** 2
    a = [mp.binomial(z - 1, j) * mp.rf(-z, j) for j in range(N + 1)]
    b = [mp.fsum(a[j] * a[n - j] for j in range(n + 1)) for n in range(N + 1)]
    tot = mp.mpf(0)
    for n in range(N + 1):
        if b[n] == 0:
            continue
        beta = 2 * z - 2 - n
        pref = b[n] * (-1) ** n * th ** n
        for m in range(M + 1):
            cm = mp.binomial(beta, m)
            if cm == 0:
                break
            t = pref * cm * (-1) ** m * mp.exp(mp.loggamma(z * z + m) - mp.loggamma(z * z + m + n + 2 - 2 * z)) * th ** m
            tot += t
            # stop on the fully scaled term (code review: testing the inner sum alone truncated rows early above theta = 1/2)
            if m > 10 and abs(t) < mp.mpf(10) ** -30 * (1 + abs(tot)):
                break
    return 1 - tot * th ** kap / mp.gamma(z) ** 2


if __name__ == '__main__':
    for th in [0.1, 0.25, 0.4, 0.5]:
        print('z=2 check', th, mp.nstr(Vstar(2, th), 12), (1 - 2 * th) ** 3)
    for z in [float(v) for v in sys.argv[1:]] or [0.75, 1.25]:
        for N in (60, 120):
            print(z, N, [mp.nstr(Vstar(z, th, N=N), 8) for th in [0.1, 0.2, 0.3, 0.4, 0.5, 0.6]])
