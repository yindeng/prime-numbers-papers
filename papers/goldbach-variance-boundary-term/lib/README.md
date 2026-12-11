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
| `linear2` | `singular`, `build`, `R`, `ref`, `D`: two primes in $a m\pm b n=N$ — singular series, $\Lambda\Lambda$ counts with $n\le N/b$, diagonal weight $\sum\ln m\ln n$ | exp140 `ss140.py`, `count140.py`, `post140.py` |
| `shifted` | `Setup(Ntop)`, `Gamma`, `tables`, `slot`, `Lmax`, `window(st, a, kind, n0, W)`, `fftcorr_auto`: exp 173's no-fit wobble formula for Goldbach-type sums whose terms have shifted integer targets $t_p$ (here $p^a+q^a\in[n,n+1)$), and the measured $E^2$ | exp187 `pow187.py` |
| `pairrange` | `pair_range(st, n, alpha, beta)`: exp 173's no-fit formula (and the measured square) for prime pairs at shift $n$ with the fixed prime in $(\alpha n,\beta n]$, exact at one $n$; equals `shifted.window(st, 1.0, 'diff', n, 1)` at $(0,\frac12]$ | exp195 `dual195.py` |
| `centring` | `Tables(st, D)`, `cent(T, n, kind, alpha, beta)`: exp 173's wobble with each count centred on its exact HL mean given which primes divide $n$, and the matching model of the centred square, exact per $n$ (Goldbach half-sum 'G', pairs 'P'); `cent_profile(T, n, kind, edges)`: its off-diagonal split by the direct link $d$ (new, exp201); `cent_profile2(T, n, kind, edges, xedges)`: the same split jointly by $d$ and the lower slot's position $p/n$ (new, exp203) | exp197 `cent197.py` |
| `parallelogram` | `tables(M)`, `c4(L)`, `s4_odd(k, e, A, B, Cf, C4)`: Hardy–Littlewood density (odd part) of the prime parallelogram $\{t,t+k,t+e,t+k+e\}$ | exp177 `delta177.py` |
| `paracount` (C + wrapper) | `Tables(N2, z)`, `.run(g, mode, N1, N2, nblk=..., full=...)`, `diag`, `regions`, `jk`: exact shape-by-shape sums of prime parallelograms over every even $N$ in a band (uncentred, $z$-centred, exp 173-type and k-resolved HL 4-point models; Goldbach and swapped readings; N blocks) | exp207 `para207.c`, `common207.py`, `grade207.py` |
| `bsample` | `sample_gaps(N2, gfrac, seed)`, `run_sample(T, N1, N2, gs, gr, nproc, on_checkpoint=...)`, `b_parts`, `b_num`, `b_den`, `b_masks`: exp 207's 4-point correction $B$ on a random sample of outer gaps with a jackknife over random gap groups (same seed, same sample at every $z$) | exp209 `run209.py`, `grade209.py` |
| `bprofile` | `Phi(T, z, prof)`, `Omega`, `Lam`, `wtab`, `local`, `profile_terms(T, terms, local)`: exp 211's one-dimensional reduction of $B$'s numerator (diagonal and $e$-profiles of the 4-point summand, consistent prime cut at $10^8$, exact means); `profile_terms` (new) takes any local factors | exp211 `phi211.py` |

## Changelog (entries for these modules)

- 2026-10-29 (exp141): added `linear2`, moved from exp140 (`ss140.singular`, `count140.build/lam_of/R/ref`, `post140.D`;
  logic unchanged). Tests: singular-series values, `R` against brute force for all six exp 140 problems, `D` against the exact sum.
- 2026-11-03 (exp201): added `centring`, moved unchanged from exp197 `cent197.py` (test: `cent` reproduces exp 197's
  values to 1e-9 of the diagonal). Then the per-n setup was factored into `_prep`, shared by `cent` and the new
  function `cent_profile(T, n, kind, edges)`, which splits the centred off-diagonal (measured and model) by the
  direct link d between the fixed slots. `cent`'s output is unchanged (same test); `cent_profile`'s bins sum to
  `cent`'s totals to 1e-8 of the diagonal (test).
- 2026-11-03 (exp203): new function `centring.cent_profile2(T, n, kind, edges, xedges)`: `cent_profile`'s split, also
  by the lower slot's position band (FFT cross-correlations, scipy.fft). Summed over bands it equals `cent_profile`
  to 1e-9 of the diagonal (test). Its same-prime correction loops only over primes with a proper power among the slots
  (the same terms; the per-prime full scan flagged in an earlier code review is avoided here). `cent` and `cent_profile` unchanged.
- 2026-11-03 (exp207): added `parallelogram`, moved from exp177 `delta177.py` (`tables` verbatim; its module-level C4 product
  and the S4 line of `Delta` became `c4(L)` and `s4_odd`, logic unchanged). Tests: S4 against a brute-force Euler product
  (to 1e-9) and exp177's recorded N = 5000 line (Delta = -64245.0, sum S4 = 2.8385e7).
- 2026-11-03 (exp208): added `paracount`, moved from exp207 (`para207.c` -> `paracount.c`, `common207.py` + `regions`/`jk` from
  `grade207.py` -> `paracount.py`; logic unchanged, paths only). The Makefile builds `primelab/libparacount.so`. Then one bug fix:
  when (N2 - N1) is not a multiple of nblk, an interval lying wholly in the tail [N1 + nblk W, N2) got block index nblk and was
  skipped; it now goes to the last block. Exp 207's recorded runs all had N2 - N1 divisible by nblk, so none is affected.
  Tests: shape sums against a brute-force per-N double loop (RAW, Q, NEAR exact; S2N, M173 to 1e-5), fast path against the
  reference sieve, blocks partitioning a non-divisible band, jackknife and regions.
- 2026-11-04 (exp212): added `bprofile`, moved from exp211 (`phi211.py`; logic unchanged, command-line block dropped) with the new function `profile_terms`. Test: `tests/test_bprofile.py`.
- 2026-11-04 (exp210): added `bsample`, moved from exp209 (`run209.py`: gap sampling, worker and accumulation loop;
  `grade209.py`: `parts` -> `b_parts`, split into `b_num`/`b_den`/`b_masks`; logic unchanged, the checkpoint file and log line
  became a callback). Tests: exp 209's recorded sample sizes, pooled accumulation against a direct per-gap sum, exp 209's
  recorded B (R1: TOTAL +0.02598 ± 0.00015, UP +0.00897 ± 0.00008).
