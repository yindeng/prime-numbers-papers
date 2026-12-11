"""Origin: exp 225 (`zeros225.E_zeros`, `pred225.height`, `compare225.steady`), moved by exp 226 and generalised from the
window (N/2, N) to (aN, bN]; for (a, b) = (0.5, 1) the results are exp 225's.

The steady long-range part of exp 207's D4 from the far window W = (aN, bN] (constant-S2 reduction, exp 223 section 4):
  far_steady = Sbar (b - a) [V_HL/H - e] / (ln^2 N - 2 ln N + 2 - pi^2/6),   H = (b - a) N,  Sbar = 4,
  V_HL/H = <ln(x/H)>_W + 1 - gamma - ln 2 pi     (Montgomery-Soundararajan's constant, used beyond its range),
  e = (psi(bN) - psi(aN) - H)^2 / H, from zeta zeros: psi(bN) - psi(aN) - H ~ -sum_rho ((bN)^rho - (aN)^rho)/rho.
In D4 units (divided by the z-centred diagonal of exp 207, approximated as #N N (ln^2 N - 2 ln N + 2 - pi^2/6))."""
import math
import numpy as np
from .sieve import mangoldt_upto
from .paracount import muz_table, Tables, diag
from .hlspec import pair_tables

EULER = 0.5772156649015329
C0 = 2 - math.pi ** 2 / 6

def vhl_closed(a, b):
    """V_HL / H for the window (aN, bN]: <ln(x/H)> + 1 - gamma - ln 2pi (N-free)."""
    f = lambda t: t * math.log(t) - t if t > 0 else 0.0
    return (f(b) - f(a)) / (b - a) - math.log(b - a) + 1 - EULER - math.log(2 * math.pi)

def E_zeros(N, a, b, gam):
    """psi(bN) - psi(aN) - (b - a)N from the zeros 1/2 + i gam (gam > 0; conjugates included)."""
    r = 0.5 + 1j * np.asarray(gam)
    t = ((b * N) ** r - ((a * N) ** r if a > 0 else 0.0)) / r
    return -2 * t.real.sum()

def e_band(N1, N2, a, b, gam, n=400):
    """Band mean over N in [N1, N2) of E_zeros^2 / ((b - a) N)."""
    Ns = np.linspace(N1, N2, n)
    return float(np.mean([E_zeros(N, a, b, gam) ** 2 / ((b - a) * N) for N in Ns]))

def steady(N1, N2, a, b, gam=None, e=None, Sbar=4.0):
    """Closed-form steady far part (D4 units) for the band [N1, N2) and window (aN, bN]; e from zeros unless given."""
    L = math.log(0.5 * (N1 + N2))
    if e is None: e = e_band(N1, N2, a, b, gam)
    return Sbar * (b - a) * (vhl_closed(a, b) - e) / (L * L - 2 * L + C0), e

def exact_hl_piece(N1, N2, a, b, z=13, S=100):
    """The HL piece computed exactly (exp 225's pred225 per slice, z-centred): (1/diag) sum_N Sbar_N H V_HL,N/H with
    V_HL = sum_W delta^2 + 2 sum_g c(g) cnt(g) over odd slots of W = (aN, min(bN, N - 3)]. Returns (piece, mean Sbar)."""
    M = N2 + 10
    lam = mangoldt_upto(M).copy(); lam[0::2] = 0; mu = muz_table(M, z); dl = lam - mu; dl[0::2] = 0
    cd2 = np.concatenate([[0.0], np.cumsum(dl * dl)])
    c, S2 = pair_tables(int((b - a) * N2) // 2 + 4, z)          # lags up to the window's odd-slot count (review)
    edges = np.linspace(N1, N2, S + 1).round().astype(np.int64); edges -= edges % 2
    tot = 0.0; sb = 0.0; nn = 0.0
    for s in range(S):
        a0, a1 = int(edges[s]), int(edges[s + 1]); nN = (a1 - a0) // 2
        if nN <= 0: continue
        N = 0.5 * (a0 + a1 - 2)
        lo, hi = int(math.floor(a * N)) + 1, min(int(math.floor(b * N)), int(N) - 3)
        nodd = (hi - lo + 1 + (lo % 2)) // 2; k = np.arange(1, nodd); cnt = nodd - k
        Sbar = float((S2[1:nodd] * cnt).sum() / cnt.sum())
        V = (cd2[hi + 1] - cd2[lo]) + 2 * float((c[1:nodd] * cnt).sum())
        tot += nN * Sbar * V; sb += nN * Sbar; nn += nN
    return tot / diag(Tables(N2, z), N1, N2), sb / nn
