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
| `winsum` (C binary, `make -C lib`) | `winsum x0 N Y1,Y2,... prefix`: window sums of $z^{\Omega(n)}$ (dials 0.5, i, 0.5+0.5i) and region totals, segmented Ω sieve | exp130 `win130.c` (copy in exp125 `win125.c`) |
| `sdelange` | `lambdas(z)`, `density(lam, z, y)`: Selberg–Delange coefficients of $z^{\Omega}$ and the 4-term mean density | exp133 `sd133.py` |
| `shiftomega` (C binary, `make -C lib`) | `shiftomega model\|data b1,b2,... [x0]`: over odd primes $p\in(x_0,X]$ binned by bands, counts of $\Omega(p+2)=k$ and $\omega(p+2)=k$ (data mode), the per-integer HL model $\sum 2C_2\prod_{\ell\mid m}\frac{\ell-1}{\ell-2}/\log(m-2)$ over odd $m=p+2$ by $\Omega(m)$, $\omega(m)$, and the random-odd baseline $\sum2/\log(m-2)$; base primes to $\sqrt X\approx10^9$ ; modes `model+lpf`/`data+lpf` (exp236) add the law of $u=\log P^+(p+2)/\log p$ (1000 bins + a bin for $p+2$ prime) with the same weights | exp232 `cnt232.c` (window option $x_0$ new, exp235; `+lpf` modes new, exp236) |
| `shiftlaw` (C binary, `make -C lib`) | `shiftlaw model\|data[+lpf] a b1,b2,... [x0]`: as `shiftomega` for any shift $a\ne0$ ($p+a$): $\Omega$, $\omega$, largest prime factor, the per-integer HL weight $\mathfrak S_a\prod_{\ell\mid m,\ell\nmid a}\frac{\ell-1}{\ell-2}$ (zero if an odd $\ell\mid a$ divides $m$), base and data; $a=2$ reproduces `shiftomega` byte for byte. Modes `model+lpf+lam`, `data+lpf+lam` (exp240) add `Q` lines: the same histogram weighted by $\lambda(p+a)$ | new (exp237); `+lam` (exp240) |
| `lpflaw` | `hist(fn, col)`, `dens(H, c)`, `table(fn)`: readers for the `+lpf` output of `shiftomega`/`shiftlaw`; `dickman(u)`; `K_shift(a)`: second-order constant $K_a=\gamma+\sum_{\ell\mid a}\frac{\log\ell}{\ell-1}-\sum_{\ell\nmid a}\frac{\log\ell}{(\ell-1)^2}$ of the share with $P^+(p+a)>p^c$ | exp236 `ana236.py` (`K_shift`, `table` new, exp237) |

## Changelog (entries for these modules)

- 2026-10-27 (exp125): added `zomega`, moved from exp124 (`sing124.py`, `corr124.py`; logic unchanged, primes from
  `primelab.sieve`). Tests: the closed form of $r_p$, the Hardy–Littlewood corner, and exp124's recorded values (sing124 output,
  ctab124 size-shift $c$).
- 2026-10-28 (exp125): bug fix in `zomega.c_corr` (moved unchanged from exp124 `corr124.py`). It differenced `np.log` of the
  local factor, which jumps by 2πi where the factor is real negative (e.g. r_2 = -1 at z = i, w = -i, h = 1), returning
  values of order 1e6. It now uses d log r = dr/r. Real (z, w) with positive factors are unchanged. No recorded result is
  affected: exp124's corrected predictions used `corrected()` (no logarithms), and its `ctab124` table used `c_corr` only
  at real points where every factor is positive. Found in exp125, whose own copy of the derivative had the same bug.
- 2026-10-28 (exp133): added `winsum.c`, moved unchanged from exp130 `win130.c`; `make -C lib` builds the binary
  `primelab/winsum`. Test: window sums against sympy factoring, including windows that cross a sieve segment.
- 2026-10-28 (exp137): added `oneswap.c` (moved unchanged from exp133 `q133.c`; binary built by `make -C lib`), the wrapper
  `oneswap.line_sum` (new; Qmax is an argument) and `sdelange` (moved unchanged from exp133 `sd133.py`). Tests: exp 133's
  recorded line sums, its brute-force reference value, the density against the integer mean at 1e9, recorded λ at z = 0.5.
- 2026-10-29 (exp145): added `kpoint`, moved unchanged from exp125 `kpt125.py` (second use). Tests: two-point values
  against `zomega.singular`, and exp125's recorded lag sum A(10^3) for the pair (0.5, 0.5), h = 2.
- 2026-11-09 (exp237, before merge): `shiftlaw` fix from the review: prime factors of the shift `a` above the
  sieve bound now enter the singular series, and a leftover cofactor that divides `a` now zeroes the HL weight. Both happen
  only when the window is tiny compared with `a` (sqrt(x) < |a|); exp237's windows (sqrt(x) >= 1e6, |a| <= 210) give byte-identical
  output before and after (checked at 1e12 and 1e18 for a = -1, 2, 210), so no recorded result is affected.
- 2026-11-09 (exp237, before merge): `lpflaw.K_shift` caches prime tables per cutoff `P` (review); the old single
  cache made a non-default `P` call change later default results). Exp237 used only the default, so no recorded value changes.
- 2026-11-09 (exp240): `shiftlaw` gained modes `model+lpf+lam` and `data+lpf+lam`: after the `L` lines they print `Q` lines, the
  largest-prime-factor histogram weighted by the Liouville sign $\lambda(p+a)=(-1)^{\Omega(p+a)}$. New modes only: all other output is
  unchanged (tested line by line against `data+lpf`). Test against sympy at $a=2,-1,30$.
