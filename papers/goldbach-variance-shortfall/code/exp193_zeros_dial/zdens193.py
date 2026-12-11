"""Exp 193: the primes' density built from the zeta zeros up to height ~T, via the explicit formula.

With a Gaussian g_T of width 1/T in u = log m (integral 1), the explicit formula gives
  sum_k Lambda(k) g_T(log k - u) = e^{u + 1/(2T^2)} [1 + R_T(e^u)],
  R_T(m) = - sum_rho m^{rho - 1} exp((rho^2 - 1)/(2 T^2))     (+ trivial-zero and constant terms, O(m^-3) after the derivative),
i.e. the relative density of prime powers seen through zeros up to height ~T (Gaussian cutoff). R_from_primes computes the left side
directly from Lambda (all prime powers, 2 included) on a fine grid in u; R_from_zeros sums the zeros (check193.py compares them).
In m the smoothing width is ~ m/T."""
import numpy as np
from scipy.ndimage import gaussian_filter1d

def R_from_primes(lam, T, mlo, mhi):
    """R_T(m) for integers m in [mlo, mhi]; lam = Lambda[0..K] with K >= mhi * e^(8/T) + 2. (Works for any weights: rel_density.)"""
    s = 1.0 / T; du = 0.05 * s
    ulo, uhi = np.log(mlo) - 8 * s, np.log(mhi) + 8 * s
    klo, khi = int(np.floor(np.exp(ulo))), int(np.ceil(np.exp(uhi)))
    assert khi < len(lam), 'Lambda table too short'
    k = np.arange(max(klo, 2), khi + 1); wk = lam[k]; nz = wk > 0; k, wk = k[nz], wk[nz]
    x = (np.log(k) - ulo) / du; i0 = np.floor(x).astype(np.int64); fr = x - i0
    G = np.zeros(int((uhi - ulo) / du) + 3)
    np.add.at(G, i0, wk * (1 - fr)); np.add.at(G, i0 + 1, wk * fr)
    S = gaussian_filter1d(G, sigma=s / du, mode='constant', truncate=8.0) / du       # sum_k Lambda(k) g_T(log k - u) on the grid
    m = np.arange(mlo, mhi + 1); um = (np.log(m) - ulo) / du
    Sm = np.interp(um, np.arange(len(S)), S)
    return Sm / (m * np.exp(0.5 * s * s)) - 1.0

def R_from_zeros(gam, T, m):
    """- 2 Re sum_{gamma > 0} m^{-1/2 + i gamma} exp((rho^2 - 1)/(2T^2)), rho = 1/2 + i gamma."""
    m = np.asarray(m, float); out = np.zeros(len(m)); lm = np.log(m)
    for g in gam:
        rho = 0.5 + 1j * g; wgt = np.exp((rho * rho - 1) / (2.0 * T * T))
        if abs(wgt) < 1e-14: break
        out += -2 * np.real(wgt * np.exp((rho - 1) * lm))
    return out

rel_density = R_from_primes      # relative density of any weight sequence of mean 1, smoothed at log-width 1/T

def mu_var(cz, rough, lam, T, mlo, mhi):
    """Varying-slot mean and variance on [mlo, mhi] for the zeros dial (exp 193):
    mu_T = clip(c_z 1{rough} (1 + R_T) / (1 + Q_T), 0, log m), Q_T = rel_density(c_z 1{rough}): the sieve fakes' density rescaled,
    at resolution 1/T in log m, to the primes' density with the sieve's own smoothed fluctuation divided out (no double count);
    fakes kept with probability mu_T / log m and weight log m, so var = mu_T (log m - mu_T).
    T = 0: exp 192's fakes (mu = c_z 1{rough}, var = c_z (log m - c_z) 1{rough}); T -> infinity: mu -> Lambda, var -> 0."""
    m = np.arange(mlo, mhi + 1); lm = np.log(m); base = cz * rough[mlo:mhi + 1]
    if T == 0: mu = base
    else:
        w = np.zeros(len(lam)); n = min(len(lam), len(rough)); w[:n] = cz * rough[:n]
        num, den = 1 + rel_density(lam, T, mlo, mhi), 1 + rel_density(w, T, mlo, mhi)
        mu = np.where(base > 0, base * num / np.where(den > 0, den, 1.0), 0.0)
    mu = np.clip(mu, 0.0, lm)
    return mu, mu * (lm - mu)
