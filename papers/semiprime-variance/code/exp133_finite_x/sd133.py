"""Exp 133: Selberg–Delange coefficients for f(n) = z^Omega(n) and the 4-term mean density m(y).

  sum_{n<=y} z^Omega(n) = y sum_k lambda_k (log y)^(z-1-k),
  lambda_k = (1/Gamma(z-k)) (1/k!) d^k/ds^k [ (s-1)^z F(s)/s ] at s = 1,  F(s) = prod_p (1 - z p^-s)^-1,
  m(y) = d/dy of that = (log y)^(z-1) sum_k lambda_k [ (log y)^-k + (z-1-k) (log y)^(-k-1) ].
(s-1)^z F(s) = ((s-1) zeta(s))^z H(s),  log H(s) = sum_{m>=2} (z^m - z)/m * P(m s)  (P = prime zeta)."""
import mpmath as mp

mp.mp.dps = 30


def G(s, z):
    if s == 1:
        u = mp.mpf(1)
    else:
        u = (s - 1) * mp.zeta(s)
    logH = mp.fsum((z ** m - z) / m * mp.primezeta(m * s) for m in range(2, 120))
    return mp.exp(z * mp.log(u) + logH) / s


def lambdas(z, K=4):
    z = mp.mpmathify(z)
    c = mp.taylor(lambda s: G(s, z), 1, K - 1, singular=True)
    return [c[k] * mp.rgamma(z - k) for k in range(K)]


def density(lam, z, y):
    z = mp.mpmathify(z); L = mp.log(y)
    return L ** (z - 1) * mp.fsum(l * (L ** -k + (z - 1 - k) * L ** (-k - 1)) for k, l in enumerate(lam))


if __name__ == '__main__':
    import sys, os
    run = os.path.join(os.path.dirname(os.path.abspath(__file__)), '../exp130_integer_limit/runinfo')
    for k, z in enumerate([0.5, 1j, 0.5 + 0.5j]):
        lam = lambdas(z); lam2 = lambdas(abs(z) ** 2)
        print('z =', z, ' lambda =', [mp.nstr(l, 10) for l in lam])
        for e, x, N, _ in (l.split() for l in open(os.path.join(run, 'plan.txt'))):
            tot = open(os.path.join(run, f'h{e}.tot.txt')).read().split('\n')
            a, b, s2 = map(float, tot[1 + k].split()); N = int(N)
            xm = int(x) + N / 2
            print(f'  1e{e}: mean = {complex(a, b) / N:.6f}  SD m = {complex(density(lam, z, xm)):.6f}'
                  f'   D = {s2 / N:.6f}  SD = {complex(density(lam2, abs(z) ** 2, xm)).real:.6f}')
