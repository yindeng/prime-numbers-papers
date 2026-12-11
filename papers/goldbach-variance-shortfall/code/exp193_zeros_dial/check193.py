"""Exp 193 checks -> check193_out.txt.
(1) Explicit formula: R_T from the smoothed primes equals the sum over zeros (zeros193.npy, mpmath) at T = 30, 100, 300, 600.
(2) T = 0 reproduces exp 192's fakes: mu_var(..., 0) equals primelab.fakeprimes' mu and v exactly.
(3) T -> infinity: mu_var at T = 1e6 is the actual Lambda (correlation, max deviation at primes) and var -> 0.
(4) Band means of mu_T over the varying slots of the registered band."""
import os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '../../lib'))
from primelab import provenance_line
from primelab.sieve import mangoldt_upto
from primelab.fakeprimes import FakeSetup
from zdens193 import R_from_primes, R_from_zeros, mu_var

out = [provenance_line()]
def say(s): print(s, flush=True); out.append(s)
lam = mangoldt_upto(700000); gam = np.load(os.path.join(HERE, 'zeros193.npy'))
say(f'{len(gam)} zeros, gamma_max {gam[-1]:.2f}')
ms = np.arange(120000, 300001, 997)
for T in (30, 100, 300, 600):
    Rp = R_from_primes(lam, T, 120000, 300000)[ms - 120000]; Rz = R_from_zeros(gam, T, ms)
    say(f'T={T:4d}: sd R {Rp.std():.5f}; max |primes - zeros| {np.abs(Rp - Rz).max():.2e}; weight of last zero {np.exp(-(gam[-1]**2) / (2 * T * T)):.1e}')
st = FakeSetup(400000, 13, 0)
mu0, v0 = mu_var(st.cz, st.mu > 0, None, 0, 120000, 450000)
say(f'T=0 vs exp 192 fakes: max |mu - mu192| {np.abs(mu0 - st.mu[120000:450001]).max():.1e}, max |v - v192| {np.abs(v0 - st.v[120000:450001]).max():.1e}')
mu, v = mu_var(st.cz, st.mu > 0, lam, 1e6, 120000, 450000); L = lam[120000:450001]; pr = L > 0
say(f'T=1e6: corr(mu, Lambda) {np.corrcoef(mu, L)[0, 1]:.6f}; mean |mu - Lambda| at prime powers {np.abs(mu - L)[pr].mean():.2e}, '
    f'elsewhere {np.abs(mu - L)[~pr].mean():.2e}; mean var / log m {np.mean(v / np.log(np.arange(120000, 450001))):.2e}')
for T in (0, 100, 1000, 3000, 10000):
    mu, v = mu_var(st.cz, st.mu > 0, lam if T else None, T, 120000, 450000)
    say(f'T={T:5d}: mean mu over [1.2e5, 3e5] {mu[:180001].mean():.6f}; sd of mu smoothed over 100 {np.convolve(mu[:180001], np.ones(100) / 100, "valid").std():.4f}')
open(os.path.join(HERE, 'check193_out.txt'), 'w').write('\n'.join(out) + '\n')
