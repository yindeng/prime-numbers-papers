"""Exp 188: an offset dial for Goldbach's deficit.
(primelab.offsets: moved unchanged from exp 188 off188.py for exp 190; only this line is new.)

Each fixed slot p (half-sum p < n/2) gets a chosen offset c_p, a fixed pseudo-random function of p (independent of n). The term is
the Goldbach pair with target t_p = n + c_p: varying slot m_p = n + c_p - p (sum) or m_p = n + c_p + p (difference, q - p = n + c_p).
Counts H(n) = sum_{odd prime powers p < n/2} Lambda(p) Lambda(m_p); main term M(n) = sum_{integers p < n/2} S(n + c_p).
Two terms' crossed links differ by c_p1 - c_p2.
Arms (offset c_p = step * k_p, k_p uniform on {0..K}, seeded by the arm): Z (c = 0, Goldbach), A (step 2: mismatch any even number),
B30 (step 30: mismatch = 0 mod 2, 3, 5), B210 (step 210: also mod 7).
Model: exp 173's formula with shifted targets, exactly as primelab.shifted.window (exp 187) but with the offsets given instead of
computed from p^a; evaluated exactly at each sampled n. At c = 0 it equals shifted.window(st, 1.0, kind, n, 1) (check188.py)."""
import numpy as np
from scipy.signal import fftconvolve
from primelab.shifted import Lmax, fftcorr_auto

STEP = {'Z': 0, 'A': 2, 'B30': 30, 'B210': 210}

def offsets(arm, K, Ltop, seed=188):
    """c[p] for integers p = 0..Ltop (c[0] unused)."""
    if arm == 'Z' or K == 0: return np.zeros(Ltop + 1, np.int64)
    rng = np.random.default_rng([seed, STEP[arm], K])
    return STEP[arm] * rng.integers(0, K + 1, size=Ltop + 1).astype(np.int64)

def one(st, carr, kind, n0):
    """measured E(n0)^2, model <E^2>, model diagonal, offset spread at a single n0."""
    L = Lmax(n0, 1.0, kind)
    c = carr[1:L + 1]
    cmin, cmax = int(c.min()), int(c.max())
    h = np.bincount(c - cmin, minlength=cmax - cmin + 1).astype(float)
    k = np.searchsorted(st.PV, L, 'right'); P, w = st.PV[:k], st.PW[:k]
    cp = carr[P]
    mp = (n0 + cp - P) if kind == 'sum' else (n0 + cp + P)
    diag = float((w * w * np.log(mp)).sum())
    # random offsets can send two fixed slots to the same varying slot (p2 - p1 = c2 - c1): accumulate, and count those
    # coinciding pairs (p1 != p2, same m) with <Lambda(m)^2> = log m. (In exp 187 m_p was monotonic in p: no collisions.)
    y0 = int(mp.min()); B = np.zeros(int(mp.max()) - y0 + 1); np.add.at(B, mp - y0, w)
    nzb = np.nonzero(B)[0]
    coll = float((B[nzb]**2 * np.log(nzb + y0)).sum()) - diag
    A = fftcorr_auto(B); g = np.arange(1, len(A))
    off = 2 * float((A[1:] * st.Sg[g]).sum()) + coll
    ys = (P - cp) if kind == 'sum' else (-P - cp)
    olo, ohi = int(ys.min()) + cmin, int(ys.max()) + cmax
    oo = np.arange(olo, ohi + 1); Xo = st.X[np.abs(oo)]
    Gfull = fftconvolve(Xo, h[::-1], mode='valid')
    cross = float((w * Gfull[ys - (olo - cmin)]).sum())
    hh = np.correlate(h, h, mode='full'); ks = np.arange(-(len(h) - 1), len(h))
    const = float(sum(hh[i] * st.G(int(kk)) for i, kk in enumerate(ks) if hh[i] != 0))
    model = diag + off - 2 * cross + const
    H = float((w * st.lam[mp]).sum())
    cs = np.arange(cmin, cmax + 1)
    Mn = float((h * st.Sg[n0 + cs]).sum())
    return (H - Mn)**2, model, diag, float(np.std(cp)), (diag, off, cross, const, coll)
