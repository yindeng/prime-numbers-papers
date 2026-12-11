"""Check for the proof of Theorem (function fields) in semiprime_variance_draft2.tex: on |t| = 1/2,
F_n(t) = (1/n) sum_{r=h+2}^{n-1} P_r(t),  P_r(t) = prod_{j<n-r} (1 + t/j) prod_{i<=r} (1 - t/i)
       = (sin pi t/pi t) * Gamma(n-r+t)/Gamma(n-r) * Gamma(r+1-t)/Gamma(r+1)   (exact),
converges uniformly to G(t) = (sin pi t/pi t) int_theta^1 ((1-u)/u)^t du, h + 1 = theta n.  Prints sup |F_n - G| over 16 points.
usage: python3 semiprime_fflimit_check.py"""
import mpmath as mp
mp.mp.dps = 20


def P_prod(n, r, t):
    p = mp.mpf(1)
    for j in range(1, n - r): p *= 1 + t / j
    for i in range(1, r + 1): p *= 1 - t / i
    return p


def P_gamma(n, r, t):
    return mp.sinc(mp.pi * t) * mp.exp(mp.loggamma(n - r + t) - mp.loggamma(n - r) + mp.loggamma(r + 1 - t) - mp.loggamma(r + 1))


def G(t, th):
    return mp.sinc(mp.pi * t) * mp.quad(lambda u: ((1 - u) / u) ** t, [th, 1])


ts = [0.5 * mp.expjpi(2 * j / 16) for j in range(16)]
print('identity check (product vs Gamma form), n = 30:', mp.nstr(max(abs(P_prod(30, r, t) - P_gamma(30, r, t)) for r in range(8, 30) for t in ts), 3))
for th in (0.2, 0.5):
    Gs = [G(t, th) for t in ts]
    for n in (100, 1000, 10000, 100000):
        h = int(round(th * n)) - 1
        sup = max(abs(mp.fsum(P_gamma(n, r, t) for r in range(h + 2, n)) / n - g) for t, g in zip(ts, Gs))
        print(f'theta={th} n={n:6d}  sup|F_n - G| = {mp.nstr(sup, 4)}   n*sup = {mp.nstr(n * sup, 4)}   sqrt(n)*sup = {mp.nstr(mp.sqrt(n) * sup, 4)}', flush=True)
