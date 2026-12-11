"""Exp 225: the far window's prime-count error from zeta zeros. E(N) = psi(N) - psi(N/2) - N/2 ~ -sum_rho (N^rho - (N/2)^rho)/rho
(explicit formula; the constant and trivial-zero terms cancel to O(1/N)), with exp 193's first 3000 zeros (read-only).
e(N) = E^2/(N/2). Prints: (1) E from zeros vs from primes at sample N; (2) the long-run mean of e,
2 sum_{gamma>0} 2|1 - 2^{-rho}|^2/|rho|^2 (sum over rho and conj; linear independence assumed), with the tail beyond 3000 zeros
estimated; (3) band means of e over N in [N1, 1.1 N1) from zeros vs primes. Usage: python3 zeros225.py"""
import os, sys, math
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '../../lib'))
from primelab import provenance_line
from primelab.sieve import mangoldt_upto
gam = np.load(os.path.join(HERE, '../exp193_zeros_dial/zeros193.npy')); rho = 0.5 + 1j * gam
def E_zeros(N, K=len(gam)):
    r = rho[:K]; t = (N ** r - (N / 2) ** r) / r
    return -2 * t.real.sum()                                    # rho and conj(rho)
if __name__ == '__main__':
  M = 4_500_000; lam = mangoldt_upto(M); cps = np.concatenate([[0.0], np.cumsum(lam)])   # cps[n] = psi(n - 1)
  psi = lambda x: cps[int(math.floor(x)) + 1]
  def E_primes(N): return psi(N) - psi(N / 2) - N / 2
  out = [provenance_line(), f'{len(gam)} zeros to {gam[-1]:.1f}']
  for N in (500000, 1000000, 2000002, 3000000, 4000000):
    out.append(f'  N={N}: E from primes {E_primes(N):+.1f}, from zeros {E_zeros(N):+.1f}   (sqrt(N/2) = {math.sqrt(N / 2):.0f})')
  w = np.abs(1 - 2.0 ** (-rho)) ** 2 / np.abs(rho) ** 2
  tail = 2 * 2 * (1 + 0.5) / (2 * math.pi) * (math.log(gam[-1] / (2 * math.pi)) + 1) / gam[-1]   # |1-2^-rho|^2 averages 1 + 1/2; density log(T/2pi)/2pi
  ebar = 2 * 2 * w.sum()
  out.append(f'  long-run mean of e = E^2/(N/2): {ebar:.4f} (3000 zeros) + tail ~{tail:.4f}  -> {ebar + tail:.4f}')
  for N1 in (500000, 1000000, 2000000, 3000000, 4000000):
    Ns = np.arange(N1, N1 + N1 // 10, 2 * max(1, N1 // 20000))
    ep = np.mean([E_primes(N) ** 2 / (N / 2) for N in Ns]); ez = np.mean([E_zeros(N) ** 2 / (N / 2) for N in Ns[::5]])
    out.append(f'  band [{N1}, {N1 + N1 // 10}): mean e from primes {ep:.3f}, from zeros {ez:.3f}')
  txt = '\n'.join(out); print(txt); open(os.path.join(HERE, 'zeros225_out.txt'), 'w').write(txt + '\n')
