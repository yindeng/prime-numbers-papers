"""Exp 195: exp 173's no-fit wobble formula for prime pairs whose fixed slot lies far above the shift.
(primelab.pairrange: moved unchanged from exp 195 dual195.py for exp 196; only this line is new.)
Family P(alpha, beta) at shift n: H(n) = sum_{p odd prime power, alpha n < p <= beta n} Lambda(p) Lambda(n + p),
main term M(n) = K S(n) with K = #integers in (alpha n, beta n]; varying slots n + p in ((1+alpha) n, (1+beta) n] are disjoint from
the fixed slots when alpha >= 0 and 1 + alpha >= beta. Model at a single n (the average over n, both parities, exp 188's convention):
  <E^2> = sum_p w_p^2 log(n+p) + 2 sum_{p1<p2} w w S(p2-p1) - 2 K sum_p w_p X(p) + K^2 Gamma(0),
the a = 1 difference case of primelab.shifted.window with the fixed range (alpha n, beta n] instead of (0, n/2].
(Code for this experiment only; check195.py compares it with primelab.shifted.window at alpha = 0, beta = 1/2.)
Duality: a Goldbach quadruple a + d = b + c (a < b fixed, c = N - b, d = N - a) is the pair quadruple (a, a+t), (b, b+t), t = N - a - b,
with the same fixed slots and the same varying slots; Goldbach's short crossed links t <= N/4 (exp 181) are pair shifts t with
fixed slots a, b >~ 1.5 t, i.e. alpha >~ 1.5."""
import math
import numpy as np
from primelab.shifted import fftcorr_auto

def pair_range(st, n, alpha, beta):
    lo, hi = int(math.floor(alpha * n)), int(math.floor(beta * n))
    K = hi - lo
    i0, i1 = np.searchsorted(st.PV, lo, 'right'), np.searchsorted(st.PV, hi, 'right')
    P, w = st.PV[i0:i1], st.PW[i0:i1]
    m = n + P
    diag = float((w * w * np.log(m)).sum())
    B = np.zeros(int(P[-1] - P[0]) + 1); B[P - P[0]] = w
    A = fftcorr_auto(B); g = np.arange(1, len(A))
    off = 2 * float((A[1:] * st.Sg[g]).sum())
    cross = K * float((w * st.X[P]).sum())
    const = K * K * st.G(0)
    H = float((w * st.lam[m]).sum()); Mn = K * st.Sg[n]
    return dict(meas=(H - Mn) ** 2, model=diag + off - 2 * cross + const, diag=diag, parts=(diag, off, cross, const))
