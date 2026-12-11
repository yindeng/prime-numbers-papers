# primelab (subset)

The parts of the author's shared library `primelab` that the code of this paper uses, copied with their tests (only comments that pointed into the private working repository were edited).
The "From" column and the changelog name the computation (experiment number) where each piece of code was first written;
only those numbers that have a folder in `../code/` are part of this repository.

```bash
make            # build the C programs (gcc with OpenMP)
make test       # run the tests (pytest)
```

Python code imports it with

```python
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../lib'))
from primelab import provenance_line   # first line of every output file
```

| Module | What | From |
|---|---|---|
| `sieve` | `primes_upto`, `mobius_upto`, `mangoldt_upto` | rewritten about 15 times in exp09–exp80 |
| `zomega` | `local_ratio`, `singular`, `c_corr`, `corrected`: two-dial singular series $\mathfrak S_{z,w}(h)$ for $z^{\Omega(n)}w^{\Omega(n+h)}$ and its size-shift $1/\log x$ correction | exp124 `sing124.py`, `corr124.py` |
| `zmeasure` | `Vstar`, `one_minus_F`: size-complete one-swap variance curve and the z-measure one-point law (H15); `rho_coeffs`, `rho`, `conv`, `laws`: exp138's convolution law for pair window variances | exp129 `series129.py`; exp138 `theory138.py` |
| `zmeas.c` (C program, `make -C lib primelab/zmeas`) | `zmeas re im n`: exact law of $\lambda_1$ under the z-measure $M_{z,\bar z}$ on partitions of $n$ (enumeration; $n\le100$ in minutes); `zmeas re im n fm` also prints `fm m E1 E2 E3`, $E_r=E\binom{N_m}{r}$ with $N_m$ the number of rows $>m$ (exp 202) | exp129 `zmeas129.c` (from exp126 `zmeas126.c`); option exp202 |
| `winsum` (C binary, `make -C lib`) | `winsum x0 N Y1,Y2,... prefix`: window sums of $z^{\Omega(n)}$ (dials 0.5, i, 0.5+0.5i) and region totals, segmented Ω sieve | exp130 `win130.c` (copy in exp125 `win125.c`) |
| `winvar` | `detrended_V(sums, Y, D)`: window variance about a quadratic trend, with block errors | exp130 `ana130.py` (exp125 `ana125.py`) |
| `oneswap` (C binary + wrapper) | `line_sum(z, lam, L, Y, Qmax, beta)`: finite-x one-swap line sum $\sum_q|a_q|^2W_Y(q)$ for $z^{\Omega}$ window variances (real primes, exact valuations, Selberg–Delange sizes; optional first-order coprimality factor) | exp133 `q133.c` (wrapper new) |
| `zkext` (C binary + wrapper), `zk_dials24.txt` | `line_sums(L, Y, Qmax, beta, dials)`: the $z^k$ coefficients ($k\le4$) of the finite-x one-swap line sum, i.e. window variances of $N_k=\#\{\Omega(n)=k\}$ ($V_k=1-\hat m_k(1+S_k/m_k^2)$), by truncated Taylor series; `dial_file(NZ, rho, path)`: the Selberg–Delange dial file it reads | exp229 `ext229t.c`, `lam229.py` |
| `sdelange` | `lambdas(z)`, `density(lam, z, y)`: Selberg–Delange coefficients of $z^{\Omega}$ and the 4-term mean density | exp133 `sd133.py` |

## Changelog (entries for these modules)

- 2026-10-27 (exp125): added `zomega`, moved from exp124 (`sing124.py`, `corr124.py`; logic unchanged, primes from
  `primelab.sieve`). Tests: the closed form of $r_p$, the Hardy–Littlewood corner, and exp124's recorded values (sing124 output,
  ctab124 size-shift $c$).
- 2026-10-28 (exp125): bug fix in `zomega.c_corr` (moved unchanged from exp124 `corr124.py`). It differenced `np.log` of the
  local factor, which jumps by 2πi where the factor is real negative (e.g. r_2 = -1 at z = i, w = -i, h = 1), returning
  values of order 1e6. It now uses d log r = dr/r. Real (z, w) with positive factors are unchanged. No recorded result is
  affected: exp124's corrected predictions used `corrected()` (no logarithms), and its `ctab124` table used `c_corr` only
  at real points where every factor is positive. Found in exp125, whose own copy of the derivative had the same bug.
- 2026-10-28 (exp130): added `zmeasure`, moved from exp129 (`series129.py`, logic unchanged, including the fully scaled
  stopping test from the review. Tests: the d_2 closed form, the identity with Olshanski's law (real and complex dials),
  exp129's recorded values.
- 2026-10-28 (exp133): added `winsum.c`, moved unchanged from exp130 `win130.c`; `make -C lib` builds the binary
  `primelab/winsum`. Test: window sums against sympy factoring, including windows that cross a sieve segment.
- 2026-10-28 (exp133): added `winvar.detrended_V`, moved unchanged from exp130 `ana130.py`. Tests: white noise, trend removal.
- 2026-10-28 (exp137): added `oneswap.c` (moved unchanged from exp133 `q133.c`; binary built by `make -C lib`), the wrapper
  `oneswap.line_sum` (new; Qmax is an argument) and `sdelange` (moved unchanged from exp133 `sd133.py`). Tests: exp 133's
  recorded line sums, its brute-force reference value, the density against the integer mean at 1e9, recorded λ at z = 0.5.
- 2026-10-29 (exp138): added `zmeas.c`, moved unchanged from exp129 `zmeas129.c` (third use: exps 126, 129, 138). The
  Makefile builds it as `primelab/zmeas` (also before `make test`). Test: total mass 1, no mass below $n/2$ at $z=2$, and
  bit-for-bit agreement (to $10^{-14}$) with exp126's and exp129's committed outputs at $n=40$.
- 2026-10-29 (exp142): added `zmeasure.rho_coeffs`, `rho`, `conv`, `laws`, moved unchanged from exp138 `theory138.py`.
  New functions only. Test: the series against `Vstar`, and exp138's recorded `theory138.json` values.
- 2026-10-29 (exp145): added `kpoint`, moved unchanged from exp125 `kpt125.py` (second use). Tests: two-point values
  against `zomega.singular`, and exp125's recorded lag sum A(10^3) for the pair (0.5, 0.5), h = 2.
- 2026-11-03 (exp202): `zmeas.c` gained the optional fourth argument `fm` (factorial moments $E\binom{N_m}{r}$, $r\le3$, of the
  number of rows exceeding $m$; difference arrays, one pass). Without it the program and its output are unchanged (test).
- 2026-11-08 (exp231): added `zkext.c`, moved unchanged from exp229 `ext229t.c` (`make -C lib` builds `primelab/zkext`), the wrapper
  `zkext.line_sums` (new), `zkext.dial_file` (moved from exp229 `lam229.py`, logic unchanged) and exp229's dial file
  `zk_dials24.txt`. Tests: exp229's recorded densities and line sums (`predA.json`, two cells) and the k = 1 case against
  the plain Hardy–Littlewood sum (agreement 1e-8).
