"""Exp 227: is the modulus-d piece of the far term periodic in N (a lattice effect of the window edges on the z-rough
multiples of d) or prime-driven? T_d(N) = sum_{d | k} [C_N(k) - c(k) cnt(k)] (lagid227.py) scanned over N = N0 + j P/n,
P = 2 d prod_{3 <= l <= z} l (the period of mu_z restricted to multiples of d), in D4 units x 4 C2 f(d).
Usage: python3 lagper227.py N0 d n -> lagper227_out.txt (appended)"""
import os, sys, math, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '../../lib'))
from primelab import provenance_line
from primelab.sieve import mangoldt_upto, primes_upto
from primelab.paracount import muz_table
from primelab.hlspec import pair_tables
Z = 13
C2 = math.exp(sum(math.log1p(-1.0 / (p - 1.0) ** 2) for p in primes_upto(10 ** 7)[1:]))
N0, dd, n = int(float(sys.argv[1])), int(sys.argv[2]), int(sys.argv[3])
P = 2 * dd * math.prod(int(l) for l in primes_upto(Z)[1:]); f = math.prod(1.0 / (p - 2) for p in primes_upto(dd) if dd % p == 0 and p > 2)
M = N0 + P + 10; lam = mangoldt_upto(M).copy(); lam[0::2] = 0; mu = muz_table(M, Z); dl = lam - mu; dl[0::2] = 0
c, S2 = pair_tables(M // 4 + 2, Z); c[0] = 0
out = [f'{provenance_line()}  N0={N0} d={dd} period P={P} n={n}: N | T_d x 4 C2 f(d) (D4 units) | class-0 count error eps | e(N)']
t0 = time.time()
for j in range(n + 1):
    N = N0 + (j * P) // n; N -= N % 2
    lo = N // 2 + 1; lo += 1 - lo % 2; hi = N - 3; hi -= 1 - hi % 2
    x = dl[lo:hi + 1:2]; X = len(x); L = 1 << int(math.ceil(math.log2(2 * X)))
    F = np.fft.rfft(x, L); C = np.fft.irfft(np.conj(F) * F, L)[:X]; k = np.arange(X); cnt = (X - k).astype(float)
    R = C - c[:X] * cnt; R[0] = 0
    Td = float(R[dd::dd].sum()) if dd > 1 else float(R.sum())
    dN = N * (math.log(N) ** 2 - 2 * math.log(N) + 2 - math.pi ** 2 / 6)
    # class-0 (multiples of d among odd slots) : count of z-rough odd multiples of d in W minus its mean
    m = np.arange(lo, hi + 1, 2); sel = (m % dd == 0) if dd > 1 else np.ones(len(m), bool)
    n0 = float((mu[m[sel]] > 0).sum()); mean0 = sel.sum() * math.prod(1 - 1.0 / int(l) for l in primes_upto(Z)[1:] if dd % int(l))
    E = float(x.sum())
    out.append(f'  {N} | {-2 / dN * 4 * C2 * f * Td:+.5f} | {n0 - mean0:+.2f} | {E * E / (N / 2):.3f}')
    print(out[-1], flush=True)
out.append(f'  ({time.time() - t0:.0f} s)')
open(os.path.join(HERE, 'lagper227_out.txt'), 'a').write('\n'.join(out) + '\n')
