"""Exp 231: v_11(theta) = d^2 V*_{z,w}/dz dw at (0,0) as the one-dimensional series derived in the note (section 2):
  v_11 = -{ theta [L + (gamma - L)^2] + 2 theta (gamma - L)(1 - gamma - S_1) + theta (-gamma + T_zw - M) },
  L = ln theta, M = ln(1-theta), S_1 = sum_{n>=1} theta^n/(n(n+1)),
  T_zw = c_0 + sum_{n>=1} theta^n [ (sum_{j=1}^{n-1} (j-1)!(n-j-1)!)/(n+1)! - 2 psi(n+2)/(n(n+1)) ],
  c_0 = -psi(2) + psi(2)^2 - psi'(2).        usage: python3 v11series231.py"""
import mpmath as mp
mp.mp.dps = 30


def v11(th, N=None):
    th = mp.mpf(th); L = mp.log(th); M = mp.log(1 - th); g = mp.euler
    N = N or int(60 / -mp.log10(th)) + 20
    S1 = mp.fsum(th ** n / (n * (n + 1)) for n in range(1, N))
    c0 = -mp.psi(0, 2) + mp.psi(0, 2) ** 2 - mp.psi(1, 2)
    f = [mp.factorial(i) for i in range(N + 2)]
    T = c0 + mp.fsum(th ** n * (mp.fsum(f[j - 1] * f[n - j - 1] for j in range(1, n)) / f[n + 1]
                                - 2 * mp.psi(0, n + 2) / (n * (n + 1))) for n in range(1, N))
    return -(th * (L + (g - L) ** 2) + 2 * th * (g - L) * (1 - g - S1) + th * (-g + T - M))


if __name__ == '__main__':
    import json
    r = json.load(open('coef231.json'))['v']
    for t in sorted(r, key=float):
        print(t, mp.nstr(v11(t), 14), f'{r[t][1][1]:.14f}', mp.nstr(v11(t) - r[t][1][1], 3))
    print('zero of v_11:', mp.nstr(mp.findroot(v11, 0.48), 12))
