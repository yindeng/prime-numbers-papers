"""Exp 227: the lag-level part of the far term by modulus (exact identity, checked numerically at one N).
Per odd slot S2(2k) = 4 C2 prod_{p | k, p odd... } -- precisely S2(g) = 4 C2 prod_{p | g, p > 2} (p-1)/(p-2)
  = 4 C2 sum_{d | g, d odd squarefree} f(d),  f(d) = prod_{p | d} 1/(p-2).
So for the window W = odd m in (N/2, N-3], X odd slots, R(k) = C(k) - c(k) cnt(k) (pair sum at lag g = 2k minus HL mean):
  far_N = sum_k S2(k) R(k) = 4 C2 sum_d f(d) T_d,   T_d = sum_{d | k} R(k)   (odd d: d | k <=> d | g),
and the constant-Sbar reduction keeps 4 T_1 (T_1 = (E^2 - V_HL)/2), so
  lag_N = far_N - 4 T_1 = 4 (C2 - 1) T_1 + 4 C2 sum_{d > 1} f(d) T_d.
Also 2 sum_{d | k} C(k) + sum delta^2 = sum_{r mod d} E_r^2 (class sums over slots j = r mod d), checked directly; and per\nmodulus the actual sum_r E_r^2 against its HL-implied value sum delta^2 + 2 sum_{d | k} c(k) cnt(k) (the analogue of V_HL).
Usage: python3 lagid227.py N [N ...] -> lagid227_out.txt (appended). Units: D4 per N, i.e. x(-2/diag_N),
diag_N = N (ln^2 N - 2 ln N + 2 - pi^2/6)."""
import os, sys, math, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '../../lib'))
from primelab import provenance_line
from primelab.sieve import mangoldt_upto, primes_upto
from primelab.paracount import muz_table
from primelab.hlspec import pair_tables
Z = 13
C2 = math.exp(sum(math.log1p(-1.0 / (p - 1.0) ** 2) for p in primes_upto(10 ** 7)[1:]))   # twin-prime constant, 7 digits
def fsieve(X):
    """f(d) = prod_{p | d} 1/(p-2) on odd squarefree d <= X, 0 otherwise (and f(1) = 1)."""
    f = np.ones(X + 1); f[0] = 0; f[2::2] = 0
    for p in primes_upto(X)[1:]:
        p = int(p); f[p::p] /= (p - 2.0); f[p * p::p * p] = 0
    return f
for N in [int(float(a)) for a in sys.argv[1:]]:
    t0 = time.time(); prov = provenance_line()
    lo = N // 2 + 1; lo += 1 - lo % 2; hi = N - 3; hi -= 1 - hi % 2
    lam = mangoldt_upto(N + 10).copy(); lam[0::2] = 0; mu = muz_table(N + 10, Z); d = lam - mu; d[0::2] = 0
    x = d[lo:hi + 1:2]; X = len(x); L = 1 << int(math.ceil(math.log2(2 * X)))
    F = np.fft.rfft(x, L); C = np.fft.irfft(np.conj(F) * F, L)[:X]      # C[k] = sum_j x_j x_{j+k}
    c, S2 = pair_tables(X - 1, Z); k = np.arange(X); cnt = (X - k).astype(float)
    R = C - c * cnt; R[0] = 0; S2[0] = 0
    dN = N * (math.log(N) ** 2 - 2 * math.log(N) + 2 - math.pi ** 2 / 6); u = -2.0 / dN
    far = float((S2 * R).sum()); T1 = float(R.sum())
    f = fsieve(X - 1); Td = np.zeros(X)
    for dd in np.nonzero(f)[0]:
        if dd > 1: Td[dd] = R[dd::dd].sum()
    Td[1] = T1
    far_id = 4 * C2 * float((f * Td).sum())
    # class-sum check: 2 T_d + sum delta^2 = sum_r E_r^2 for d = 3, 5, 15 (lag k == 0 mod d <=> m' - m == 0 mod 2d... careful:
    # odd slots: slot j <-> m = lo + 2j, so m' - m = 2k; d | k <=> 2d | (m' - m) <=> m' == m mod 2d <=> (odd m) m' == m mod d)
    chk = []; cls = []; xx = float((x * x).sum())
    top = [int(v) for v in np.argsort(-np.abs(f * Td))[:8]]
    for dd in sorted(set([3, 5, 15] + top)):
        if dd == 1: continue
        Er = np.array([x[j::dd].sum() for j in range(dd)]); hlc = xx + 2 * float((c * cnt)[dd::dd].sum())   # HL-implied sum_r E_r^2
        chk.append((dd, float((Er ** 2).sum()), float(2 * (C[dd::dd].sum()) + xx)))
        cls.append((dd, float((Er ** 2).sum()) / X, hlc / X))
    cum = {}
    for D in (1, 3, 15, 105, 1000, 10 ** 4, 10 ** 5, X):
        cum[D] = 4 * C2 * float((f[:D + 1] * Td[:D + 1]).sum())
    E = float(x.sum()); steady_c = 4 * T1
    lines = [f'{prov}  N={N}: X={X}, E={E:+.1f}, e=E^2/(N/2)={E * E / (N / 2):.3f}; {time.time() - t0:.0f} s',
             f'  far (sum S2 R) {u * far:+.5f} = identity 4 C2 sum f(d) T_d {u * far_id:+.5f}; constant-Sbar part 4 T_1 {u * steady_c:+.5f}; lag = far - 4 T_1 {u * (far - steady_c):+.5f}',
             f'  lag split: 4 (C2 - 1) T_1 {u * 4 * (C2 - 1) * T1:+.5f} + 4 C2 sum_(d>1) f T_d {u * 4 * C2 * float((f * Td).sum() - T1):+.5f}',
             '  cumulative 4 C2 sum_(d<=D) f(d) T_d: ' + ', '.join(f'D={D}: {u * v:+.5f}' for D, v in cum.items()),
             '  largest |4 C2 f(d) T_d| moduli: ' + ', '.join(f'd={dd}: {u * 4 * C2 * f[dd] * Td[dd]:+.5f}' for dd in np.argsort(-np.abs(f * Td))[:12]),
             '  class-sum check (d, sum_r E_r^2, 2 sum_(d|k) C + sum delta^2): ' + ', '.join(f'({a}, {b:.6g}, {cc:.6g})' for a, b, cc in chk),
             '  class variance per slot (d, actual sum_r E_r^2 / X, HL-implied / X): ' + ', '.join(f'({a}, {b:+.3f}, {cc:+.3f})' for a, b, cc in cls),
             f'  principal (d = 1): actual E^2 / X {E * E / X:+.3f}, HL-implied V_HL / X {(xx + 2 * float((c * cnt).sum())) / X:+.3f}']
    txt = '\n'.join(lines); print(txt, flush=True); open(os.path.join(HERE, 'lagid227_out.txt'), 'a').write(txt + '\n')
