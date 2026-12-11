"""Exp 308 theory (no lambda).  Reads hconst308_out.txt (H_A(1) from primes <= 1e9).  Writes theory308.txt.
Selberg-Delange for f_A = (-1)^{Omega_A}, A of density theta:  sum f_A n^-s = zeta(s)^{1-2 theta} H_A(s), so
  mean over n <= x  ~  H_A(1) (log x)^{-2 theta} / Gamma(1 - 2 theta)    (leading order; zero at theta = 1/2 and theta = 1)."""
import math, re, sys, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../lib'))
from primelab import provenance_line
H = {}
for l in open('hconst308_out.txt'):
    m = re.match(r'H set=(\S+) theta=(\S+) density=(\S+) H=(\S+)', l)
    if m: H[m[1]] = (float(m[2]), float(m[4]))
out = [provenance_line()]
for name, (th, h) in H.items():
    for X in (10 ** 9, 10 ** 10, 10 ** 11):
        c = 1 - 2 * th
        pred = 0.0 if abs(c) < 1e-12 else h * math.log(X) ** (-2 * th) / math.gamma(c)
        out.append(f"PRED set={name} theta={th:.1f} X={X} H={h:.6f} mean={pred:+.6e}")
open('theory308.txt', 'w').write('\n'.join(out) + '\n'); print('\n'.join(l for l in out if 'X=10000000000 ' in l))
