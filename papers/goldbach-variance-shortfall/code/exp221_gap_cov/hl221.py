"""Exp 221: HL covariance of the z-centred delta = Lambda - muz on odd slots (lag k <-> gap g = 2k), its spectrum, and the
Gaussian (Wick) variance of gap-bin sums of window pair correlations.
  c(2k) = 4 S2small(2k) (k2(2k) - 1)   (= exp 207's m173 per odd slot; k2 = prod_{l>z} pair factor)
  c(0)  = 2 ln n - 2 M_z,  M_z = 2 prod_{3<=l<=z} l/(l-1)
  T_b = sum_{k in bin} a_k C(2k),  C(g) = sum_j delta_j delta_{j+k} over a window of Xs slots;
  Var T_b ~ Xs * mean_theta S(theta)^2 (|K(theta)|^2 + Re K(theta)^2),  K(theta) = sum_k a_k e^{2 pi i k theta}
  (circulant approximation, Bartlett-tapered c). Independent-gap ('gap-group') version: S -> per-gap variances."""
import math, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '../../lib'))
from primelab.sieve import primes_upto
from primelab.paracount import generic_logs

def Mz(z): return 2.0 * math.prod(l / (l - 1.0) for l in primes_upto(z)[1:])
def c0(n, z): return 2.0 * math.log(n) - 2.0 * Mz(z)

def pair_tables(K, z):
    """-> (c[k], S2[k]) for k = 0..K (gap 2k); c[0], S2[0] unset (0). S2 = full HL pair density per odd slot."""
    k = np.arange(K + 1); small = np.ones(K + 1); big = np.ones(K + 1)
    for l in primes_upto(max(2 * K, 3))[1:]:
        l = int(l)
        if l <= z:
            small *= (1 - 2.0 / l) / (1 - 1.0 / l) ** 2
            small[::l] *= (1 - 1.0 / l) / (1 - 2.0 / l)
        else:
            big[::l] *= (l - 1.0) / (l - 2.0)
    k2 = math.exp(generic_logs(z)['G2L']) * big
    c = 4 * small * (k2 - 1); S2 = 4 * small * k2; c[0] = 0; S2[0] = 0
    return c, S2

def spectrum(c, cz, Xs, L):
    """S on the grid theta = f/L from c[1..K] (Bartlett taper over Xs) and c(0) = cz."""
    K = len(c) - 1; v = np.zeros(L); kk = np.arange(1, K + 1)
    v[0] = cz; t = c[1:] * np.clip(1 - kk / Xs, 0, None); v[1:K + 1] = t; v[L - K:] = t[::-1]
    return np.fft.fft(v).real

def bin_var(S, a, Xs):
    """Gaussian variance of sum_k a_k C(2k) (a: array over k on the same grid length L, zero outside the bin)."""
    Kh = np.fft.ifft(a) * len(a)            # sum_k a_k e^{+2 pi i k f / L}
    return Xs * float(np.mean(S ** 2 * (np.abs(Kh) ** 2 + (Kh ** 2).real)))

def iid_var(S, a, Xs):
    """Sum over gaps of the Gaussian per-gap variances (what an independent-gap jackknife estimates)."""
    L = len(a); tot = 0.0; S2m = np.mean(S ** 2)
    nz = np.nonzero(a)[0]
    # Var C(2k) = Xs * mean S^2 (1 + cos(4 pi k theta)); the cos term: mean S^2 cos(4 pi k f/L) = (c*c)(2k)
    cc = np.fft.ifft(S ** 2).real            # autocorrelation of c at lag j
    for k in nz: tot += a[k] ** 2 * Xs * (S2m + cc[(2 * k) % L])
    return tot

def smooth_periodogram(x, L, frac=0.1, minbins=8):
    """Smoothed periodogram of x (odd-slot series) on the grid f/L, f = 0..L-1, normalised so that its mean equals the
    spectrum S (E |sum x_j e^{2 pi i j f/L}|^2 / len(x)). Smoothing: running mean over +-max(minbins, frac f) grid points
    (frequencies folded to 0..L/2); f = 0 is the raw value. Added in exp 221 after review of the HL spectrum's
    breakdown at low frequency (below)."""
    I = np.abs(np.fft.fft(x, L)) ** 2 / len(x); h = L // 2 + 1; P = I[:h]
    cs = np.concatenate([[0.0], np.cumsum(P)]); f = np.arange(h)
    q = np.maximum(minbins, (frac * f).astype(int)); lo = np.clip(f - q, 1, h); hi = np.clip(f + q + 1, 1, h)
    Sm = (cs[hi] - cs[lo]) / np.maximum(hi - lo, 1); Sm[0] = P[0]
    return np.concatenate([Sm, Sm[1:L - h + 1][::-1]])
