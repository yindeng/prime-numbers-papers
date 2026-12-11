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
| `offsets` | `STEP`, `offsets(arm, K, Ltop, seed)`, `one(st, carr, kind, n0)`: Goldbach-type sums whose terms get chosen target offsets $c_p$ (pseudo-random, steps 2/30/210); measured $E^2$, exp 173's model with shifted targets (incl. colliding varying slots) and its parts (diag, off, cross, const, coll), exact per $n$ | exp188 `off188.py` |
| `labelsplit` | `labels190(step, nl, Ltop)`, `split(st, lab, step, nl, kind, n0)`: the offset sums of `offsets` with every integer labelled, and $E^2$ and its model split exactly into within-label and between-label pairs (FFT per label pair; cached kernel and $\Gamma$) | exp190 `split190.py` |
| `fakeprimes` | `FakeSetup(Ntop, z, seed)`, `GammaZ`, `cond(st, lab, step, nl, kind, n0)`: Cramér–Granville fake primes ($z$-rough, kept with probability $c_z/\log m$, weight $c_z/q$) with the formula's ingredients as Euler products over $l\le z$, usable by `offsets`/`labelsplit`; exact conditional expectation $\mathbb E[E_aE_b\mid$ fixed slots$]$ | exp192 `fake192.py` |
| `centring` | `Tables(st, D)`, `cent(T, n, kind, alpha, beta)`: exp 173's wobble with each count centred on its exact HL mean given which primes divide $n$, and the matching model of the centred square, exact per $n$ (Goldbach half-sum 'G', pairs 'P'); `cent_profile(T, n, kind, edges)`: its off-diagonal split by the direct link $d$ (new, exp201); `cent_profile2(T, n, kind, edges, xedges)`: the same split jointly by $d$ and the lower slot's position $p/n$ (new, exp203) | exp197 `cent197.py` |
| `parallelogram` | `tables(M)`, `c4(L)`, `s4_odd(k, e, A, B, Cf, C4)`: Hardy–Littlewood density (odd part) of the prime parallelogram $\{t,t+k,t+e,t+k+e\}$ | exp177 `delta177.py` |
| `paracount` (C + wrapper) | `Tables(N2, z)`, `.run(g, mode, N1, N2, nblk=..., full=...)`, `diag`, `regions`, `jk`: exact shape-by-shape sums of prime parallelograms over every even $N$ in a band (uncentred, $z$-centred, exp 173-type and k-resolved HL 4-point models; Goldbach and swapped readings; N blocks) | exp207 `para207.c`, `common207.py`, `grade207.py` |
| `bsample` | `sample_gaps(N2, gfrac, seed)`, `run_sample(T, N1, N2, gs, gr, nproc, on_checkpoint=...)`, `b_parts`, `b_num`, `b_den`, `b_masks`: exp 207's 4-point correction $B$ on a random sample of outer gaps with a jackknife over random gap groups (same seed, same sample at every $z$) | exp209 `run209.py`, `grade209.py` |
| `bprofile` | `Phi(T, z, prof)`, `Omega`, `Lam`, `wtab`, `local`, `profile_terms(T, terms, local)`: exp 211's one-dimensional reduction of $B$'s numerator (diagonal and $e$-profiles of the 4-point summand, consistent prime cut at $10^8$, exact means); `profile_terms` (new) takes any local factors | exp211 `phi211.py` |
| `pcblocks` | `all_gaps_blocks(N1, N2, z, nproc, nblk)`, `gap_subset_blocks(..., gs)` (exp 222), `checkpointed_blocks(..., ckpt, provenance)` (exp 226): exp 207's centred parallelogram count over every N and gap, by contiguous N blocks (for N-block jackknife errors) | exp215 `run215.py` |
| `hlspec` | `pair_tables(K, z)`, `c0`, `Mz`, `spectrum`, `bin_var`, `iid_var`, `smooth_periodogram`: exp 221's HL covariance of the z-centred $\delta=\Lambda-\mu_z$ on odd slots ($c(2k)$, $S_2(2k)$), its spectrum, and the Gaussian (Wick) variance of gap-bin sums of window pair correlations | exp221 `hl221.py` |
| `pairterms` | `slice_terms(N1, N2, z, regions, dedges, edges)`: the two 2-point parts of exp 207's $Q-M_{173}$ per $N$ slice, by FFT: far window $S_2\sum[\delta_m\delta_{m+g}-c]$ and near window $c\sum[\Lambda_x\Lambda_{x+g}-S_2]$, by region and $d$ bin | exp222 `pair222.py` (far); near new (exp223) |
| `windowvar` | `vhl_closed(a, b)`, `E_zeros(N, a, b, gam)`, `e_band`, `steady(N1, N2, a, b, gam)`, `exact_hl_piece(N1, N2, a, b)`: exp 225's closed form for the steady long-range part of exp 207's $D_4$ (HL's implied variance of the window $(aN,bN]$, its true squared count error from zeta zeros, the diagonal's asymptotic) | exp225 `zeros225.py`, `pred225.py`, `compare225.py` (generalised to $(aN,bN]$) |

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
- 2026-11-07 (exp227): `pairterms` gains `block_terms` (exp 223's `terms223.main`: slice_terms over S slices per contiguous N
  block, summed per block; moved, logic unchanged; second use) and `band_accounting` (exp 223's `ana223.analyse` arithmetic:
  D173, B, D4, far, near, R in units of the diagonal with delete-one-block jackknife errors; moved unchanged; second use).
  Tests: block_terms against slice_terms with explicit edges; band_accounting formulas and jackknife against an explicit loop.
- 2026-11-07 (exp226, review: `windowvar.exact_hl_piece` sizes its pair tables from the window width (windows wider than $N/2$ raised a broadcasting error; exp 226's windows $(N/2,N)$ and $(N/2,0.7N]$ unaffected). `pcblocks.checkpointed_blocks` stores $(N_1,N_2,z,n_{\rm chunk},n_{\rm blk},$ d bins$)$ in the checkpoint and refuses to resume with others (exp 226's run resumed with identical parameters: unaffected). Tests added.
- 2026-11-06 (exp226): `pcblocks` gains `checkpointed_blocks` (exps 222/223's checkpointed runner loop, moved instead of copied a third time; same sum as `all_gaps_blocks`). Test added.
- 2026-11-06 (exp226): added `windowvar`, moved from exp225 (`zeros225.E_zeros`, `pred225.height` -> `exact_hl_piece`, `compare225.steady`), generalised from the window $(N/2,N)$ to $(aN,bN]$; for $(0.5,1)$ the values are exp 225's (test). Test: `tests/test_windowvar.py`.
- 2026-11-06 (exp223): added `pairterms`. `slice_terms`' far term is exp222 `pair222.py`'s per-slice FFT, now returned per slice for caller-given edges; one change: each slice is evaluated at the mean of its even N, (e_s + e_{s+1})/2 - 1, where pair222 used (e_s + e_{s+1})/2 (exact for one-N slices; exp 222's recorded prediction used the old point, effect checked in exp 223's note). Near term new. Test: `tests/test_pairterms.py` (brute force, one N per slice).
- 2026-11-06 (exp222): `pcblocks` gains `gap_subset_blocks` (the same count over a subset of gaps, for checkpointed runs; `all_gaps_blocks` unchanged). Test added.
- 2026-11-05 (exp222): added `hlspec`, moved from exp221 (`hl221.py`; logic unchanged, imports package-relative). Test: `tests/test_hlspec.py`.
- 2026-11-05 (exp218): `pcblocks.all_gaps_blocks` gains an optional `dedges` argument (default unchanged). Test added.
- 2026-11-05 (exp216): added `pcblocks`, moved from exp215 (`run215.py`: worker and accumulation loop unchanged, wrapped as `all_gaps_blocks`). Test: `tests/test_pcblocks.py`.
- 2026-11-04 (exp212): added `bprofile`, moved from exp211 (`phi211.py`; logic unchanged, command-line block dropped) with the new function `profile_terms`. Test: `tests/test_bprofile.py`.
- 2026-11-04 (exp210): added `bsample`, moved from exp209 (`run209.py`: gap sampling, worker and accumulation loop;
  `grade209.py`: `parts` -> `b_parts`, split into `b_num`/`b_den`/`b_masks`; logic unchanged, the checkpoint file and log line
  became a callback). Tests: exp 209's recorded sample sizes, pooled accumulation against a direct per-gap sum, exp 209's
  recorded B (R1: TOTAL +0.02598 ± 0.00015, UP +0.00897 ± 0.00008).
- 2026-11-11 (exp250): `halfsum.goldbach_cells` gains option `lam` (a weight array used in place of the von Mangoldt function, e.g. `fakeprimes.FakeSetup(...).lam`); the default `lam=None` is unchanged (test `test_goldbach_cells_lam_option`).
- 2026-11-29 (exp437): added `circlevar`, moved from exp432 `var432.py` (same formulas and loops, in functions; first committed by mistake over the existing `windowvar` module at commits 0137a00e–f96cd2ab, which exp 437's recorded runs used under that name, and restored under its own name in PR #694's review). New options: `pexact` (primes handled exactly, default 47) and `chunk` (default 25 000 000), both defaulting to exp 432's behaviour. Test: agrees with an unchunked direct sum to 1e-9 for pexact = 47 and 7.
