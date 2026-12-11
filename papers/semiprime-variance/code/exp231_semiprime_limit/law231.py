"""Exp 231: the large-x law for the window variance of N_k = #{Omega(n) = k} (k = 1..4), from the Taylor coefficients
v_ab(theta) of V*_{z,w}(theta) at (0, 0) (coef231.json).

Integers: Cov_W(sum z^Omega, sum w^Omega)/Y = D_zw(x) V*_{z,w}(theta) (1 + O(1/log x)), D_zw = (log x)^{zw-1} Lambda(zw),
  Lambda(u) = u h(u), h(u) = prod_p (1 - u/p)^-1 (1 - 1/p)^u / Gamma(1 + u), so with l = log log x
  V_k = sum_{j<k} l^j/j! [z^(k-1-j) w^(k-1-j)] (h(zw) V*)  /  sum_{j<k} l^j/j! [u^(k-1-j)] h(u)     (+ O(1/log x)),
  and Cov(N_1, N_2)/Y = v_01(theta) / log x.   k = 2:  V_2 = 1 - theta + v_11 / (l + B_1).
Function field (large q, degree n): (zw)_n/n! replaces D_zw, c_i = |s(n, i)|/n!:
  V_k^FF = sum_i c_i v_{k-i,k-i} / c_k   (+ the finite-n correction of the z-measure).   k = 2:  1 - theta + v_11 / H_{n-1}."""
import json, math
import mpmath as mp

mp.mp.dps = 30


def h_coeffs(K=4):
    """Taylor coefficients h_0..h_{K-1} of h(u): log h = B1 u + sum_{m>=2} (P(m) - (-1)^m zeta(m)) u^m / m."""
    B1 = mp.mpf('0.2614972128476427837554268386')
    g = [mp.mpf(0), B1] + [(mp.primezeta(m) - (-1) ** m * mp.zeta(m)) / m for m in range(2, K)]
    # exp of a power series
    h = [mp.mpf(1)] + [mp.mpf(0)] * (K - 1)
    for n in range(1, K):
        h[n] = sum(k * g[k] * h[n - k] for k in range(1, n + 1)) / n
    return [float(x) for x in h]


H = h_coeffs()


def load(fn='coef231.json'):
    return {float(t): v for t, v in json.load(open(fn))['v'].items()}


def V_int(v, k, l):
    """Integer law at l = log log x; v = 4x4 coefficient table."""
    num = den = 0.0
    for j in range(k):
        a = k - 1 - j
        num += l ** j / math.factorial(j) * sum(H[i] * v[a - i][a - i] for i in range(a + 1))
        den += l ** j / math.factorial(j) * H[a]
    return num / den


def stirling_row(n, K=5):
    """c_i = |s(n, i)| / n!, i = 0..K-1: coefficients of (u)_n / n! = prod_{j<n} (u + j) / n!."""
    c = [mp.mpf(1)] + [mp.mpf(0)] * (K - 1)
    for j in range(n):
        c = [c[i] * j + (c[i - 1] if i else 0) for i in range(K)]
    f = mp.factorial(n)
    return [float(x / f) for x in c]


def V_ff(v, k, n):
    c = stirling_row(n)
    return sum(c[i] * v[k - i][k - i] for i in range(1, k + 1)) / c[k]


def cov_int(v, L):
    """Cov(N_1, N_2) / Y at L = log x (leading order)."""
    return v[0][1] / L


def entropy(t):
    return -t * math.log(t) - (1 - t) * math.log(1 - t)


if __name__ == '__main__':
    print('h coefficients', H)
    V = load()
    print('theta   v00-(1-t)   -v01        H(theta)     v11          v22          V2(2^34)  V2(1e100) V3(2^34) V4(2^34)')
    l34 = math.log(math.log(1.5 * 2 ** 34)); l100 = math.log(100 * math.log(10))
    for t, v in sorted(V.items()):
        print(f'{t:.2f}  {v[0][0] - (1 - t):+.1e}  {-v[0][1]:.10f} {entropy(t):.10f} {v[1][1]:+.10f} {v[2][2]:+.10f}'
              f'  {V_int(v, 2, l34):.5f}  {V_int(v, 2, l100):.5f}  {V_int(v, 3, l34):.5f}  {V_int(v, 4, l34):.5f}')
