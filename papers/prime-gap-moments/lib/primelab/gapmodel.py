"""Hardy-Littlewood model of gap moments through forward distances (exps 497, 499).

Moved from exp 499 (`exp499_gap_covariance/model499.py`: tables, ordered_sums, fact_cumulants, P_table,
moments, tables5, fact_cumulants5) by exp 504. Logic unchanged; only the imports are made package-relative.
New in exp 504: `P_full` and `gap_moment` (E_p[g^k] from P_0 via the identity g^k = sum over the gap of (d+1)^k - d^k).

Exp 499 docstring:
Exp 499: no-fit Hardy-Littlewood model for the gap moments E g^2 and E[g_n g_{n+j}] via forward distances.

Identity (exp 497, generalised): for m in (p_n, p_{n+1}], d_j(m) = distance from m to the j-th prime >= m (d_1 >= 0);
  sum_n g_n^2 = sum_m (2 d_1(m) + 1),   sum_n g_n g_{n+j} = sum_m (d_{j+1}(m) - d_j(m)).
With u = 1/ln x the prime density and P_j(h) = P(exactly j primes among h consecutive integers):
  E_p[g^2] = (2 sum_{h>=1} P_0(h) + 1)/u,   E_p[g_n g_{n+j}] = sum_{h>=1} P_j(h) / u.
P_j(h) = [z^j] exp(sum_{r<=R} c_r(h) (z-1)^r / r!) with c_r the factorial cumulants of the window count from exact
HL singular series (lib wincumul / hlsums, orders <= 4), truncated at order R = 2, 3 or 4.
Outputs c_V = (u^2 Var g - 1 + u ln(1/u))/u and kappa_j = -j u Cov(g_n, g_{n+j}).
Usage: python3 model499.py L1 L2 ...  [--R=2,3,4] [--hmult=40]   (--R=...,5: exploratory order 5, added after pre-registration)"""
import sys, math
import numpy as np
from .wincumul import series_tables4

LD = np.longdouble


def tables(kmax):
    k, T2, T3, T4, _ = series_tables4(kmax)
    f = lambda T: np.array([LD(str(t)) for t in T])
    return np.array(k), f(T2), f(T3), f(T4)


def ordered_sums(Hmax, k, T2, T3, T4):
    """Sigma_r(H) for H = 1..Hmax: ordered sums of S over distinct r-tuples of positions 1..H (r = 2, 3, 4)."""
    S = []
    for T, c in ((T2, 2), (T3, 6), (T4, 24)):
        a = np.zeros(Hmax + 1, dtype=LD); b = np.zeros(Hmax + 1, dtype=LD)
        m = k <= Hmax; a[k[m]] = T[m]; b[k[m]] = T[m]*k[m]
        A = np.cumsum(a); B = np.cumsum(b)            # sums over k <= K
        H = np.arange(Hmax + 1, dtype=LD)
        Km = np.clip(np.arange(Hmax + 1) - 1, 0, None)  # k <= H - 1
        S.append(c*(H*A[Km] - B[Km]))
    return S


def fact_cumulants(u, Hmax, S2, S3, S4):
    H = np.arange(Hmax + 1, dtype=LD); u = LD(u)
    F1, F2, F3, F4 = u*H, u**2*S2, u**3*S3, u**4*S4
    c1 = F1; c2 = F2 - F1**2; c3 = F3 - 3*F2*F1 + 2*F1**3
    c4 = F4 - 4*F3*F1 - 3*F2**2 + 12*F2*F1**2 - 6*F1**4
    return [c1, c2, c3, c4]


def P_table(cs, R, J):
    """P_j(h), j = 0..J, h = 0..Hmax, from G(z) = exp(sum_{r<=R} c_r (z-1)^r / r!)."""
    Hn = len(cs[0])
    # exponent as polynomial in z: sum_r c_r/r! sum_i binom(r,i) z^i (-1)^(r-i)
    E = np.zeros((R + 1, Hn), dtype=LD)
    for r in range(1, R + 1):
        for i in range(r + 1):
            E[i] += cs[r - 1]/math.factorial(r)*math.comb(r, i)*(-1)**(r - i)
    # exp of a power series: G' = E' G  ->  n G_n = sum_{i>=1} i E_i G_{n-i}
    G = np.zeros((J + 1, Hn), dtype=LD); G[0] = np.exp(E[0])
    for n in range(1, J + 1):
        acc = np.zeros(Hn, dtype=LD)
        for i in range(1, min(n, R) + 1):
            acc += i*E[i]*G[n - i]
        G[n] = acc/n
    return G


def tables5(kmax):
    """Added after pre-registration (exploratory order 5): T2..T5 from hlsums with the fifth column (C5' over l >= 7)."""
    import subprocess
    from .sieve import primes_upto
    from .gaptail import tail_const
    from .wincumul import BIN
    big = primes_upto(2*10**8)
    Cs = [tail_const(m, big[big >= 5]) for m in (2, 3, 4)] + [tail_const(5, big[big >= 7])]
    out = subprocess.run([BIN, str(kmax)] + [repr(float(c)) for c in Cs], check=True, capture_output=True, text=True).stdout
    rows = [l.split() for l in out.split('\n') if l.strip()]
    k = np.array([int(r[0]) for r in rows]); T = [np.array([LD(r[i]) for r in rows]) for i in (1, 2, 3, 4)]
    return k, T


def fact_cumulants5(u, Hmax, k, T):
    """Factorial cumulants c1..c5 by the moment-cumulant recursion from F_r = u^r Sigma_r (exploratory order 5)."""
    H = np.arange(Hmax + 1, dtype=LD); u = LD(u)
    Sig = [H]
    for T_r, r in zip(T, (2, 3, 4, 5)):
        a = np.zeros(Hmax + 1, dtype=LD); b = np.zeros(Hmax + 1, dtype=LD)
        m = k <= Hmax; a[k[m]] = T_r[m]; b[k[m]] = T_r[m]*k[m]
        A = np.cumsum(a); B = np.cumsum(b); Km = np.clip(np.arange(Hmax + 1) - 1, 0, None)
        Sig.append(math.factorial(r)*(H*A[Km] - B[Km]))
    F = [u**(r + 1)*Sig[r] for r in range(5)]
    c = []
    for n in range(1, 6):
        x = F[n - 1].copy()
        for m in range(1, n):
            x -= math.comb(n - 1, m - 1)*c[m - 1]*F[n - m - 1]
        c.append(x)
    return c


def moments(L, R, J, tabs, hmult=40, tabs5=None):
    u = 1/LD(L); Hmax = int(hmult*L) + 10
    if R == 5:
        P = P_table(fact_cumulants5(u, Hmax, *tabs5), 5, J)
    else:
        S2, S3, S4 = ordered_sums(Hmax, *tabs)
        P = P_table(fact_cumulants(u, Hmax, S2, S3, S4), R, J)
    sP = P[:, 1:].sum(1)                               # h = 1..Hmax
    Eg2 = (2*sP[0] + 1)/u; var = Eg2 - 1/u**2
    cV = (u*u*var - 1 + u*np.log(1/u))/u
    kap = [-(j)*u*(sP[j]/u - 1/u**2) for j in range(1, J + 1)]
    return float(cV), [float(x) for x in kap], float(P[0, -1])


# ---- new in exp 504 ----
def P_full(L, R, J, tabs, hmult=40, tabs5=None):
    """P_j(h) for j = 0..J, h = 0..Hmax (Hmax = int(hmult*L) + 10), same construction as `moments`."""
    u = 1/LD(L); Hmax = int(hmult*L) + 10
    if R == 5:
        return P_table(fact_cumulants5(u, Hmax, *tabs5), 5, J)
    S2, S3, S4 = ordered_sums(Hmax, *tabs)
    return P_table(fact_cumulants(u, Hmax, S2, S3, S4), R, J)


def gap_moment(k, L, P0):
    """E_p[g^k] = L [1 + sum_{h>=1} D2(h) P_0(h)], D2(h) = (h+1)^k - 2h^k + (h-1)^k (forward-distance identity:
    E_m[F(d)] with F(d) = (d+1)^k - d^k and P(d >= h) = P_0(h)). Returns E g^k / (k! L^k) as a float."""
    h = np.arange(len(P0), dtype=LD)
    D2 = (h + 1)**k - 2*h**k + (h - 1)**k
    s = 1 + np.sum(D2[1:]*P0[1:])
    return float(LD(L)*s/(math.factorial(k)*LD(L)**k))
