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
| `gaptail` | `singular_tables(tmax, b, y)`, `cumulant_sums`, `tail_const`, `model_count_range(lnP, t, u0, u1, n)`, `read_oes`, `read_census`: HL pair and triple singular-series sums for the factorial-cumulant model of gap tails, and readers for the OeS gap counts and the exp 252 census | exp252 `model252.py`, `grade252.py` |
| `hlsums` (C binary, `make -C lib`) | `hlsums KMAX C2' C3' C4' [C5']`: per largest shift $k$, sums of HL singular series over even shifts, $T_2=\mathfrak S(0,k)$, $T_3=\sum_{k_1<k}\mathfrak S(0,k_1,k)$, $T_4$ (three smaller shifts), optionally $T_5$; exact local factors via collision primes | exp253 `sums253.c`; option `C5'` new (exp258) |
| `wincumul` | `series_tables`, `window_sums`, `PR`, `factorial_moments`, `cumulants_from_F`, `mixture`: HL factorial cumulants (orders 1–3) of $\#\{\text{primes in }(x,x+H]\}$ from exact 2- and 3-point series (`hlsums`); new: `series_tables4`, `ordered_sums4`, `PR4`, `mixture4` (order 4, mpmath, with a pairs-and-triples-only null) | exp359 `model359.py` (unchanged); order 4 new (exp361) |
| `gapmodel` | `tables`, `ordered_sums`, `fact_cumulants`, `P_table`, `moments`, `tables5`, `fact_cumulants5`: HL forward-distance model of gap moments (exp 499: $c_V$, lag covariances $\kappa_j$ from window factorial cumulants of orders ≤ 5); new: `P_full`, `gap_moment` ($\mathbb E_p g^k$ via $g^k=\sum((d+1)^k-d^k)$) | exp 499, 504 |
| `gapcov` (C binary, `make -C lib`) | `gapcov A B NB [p]`: segmented sieve over NB blocks (OpenMP), per block $n$, $\sum g$, $\sum g^2$, $\sum g_ng_{n+j}$ ($j\le6$), $\sum\ln p$ for gaps with left end in the block, exact across block edges; option `p` appends $\sum g^3$, $\sum g^4$; option `j` prints histograms of $g$ and of $(g_n,g_{n+1})$ ($<128$); option `t` prints histograms of $(g_n,g_{n+1},g_{n+2})$ (sum $<64$); option `w` the same with sum $<96$ | exp 499, 504, 508, 518, 525 |
| `wincount` (C binary, `make -C lib`) | `wincount X R NB S H1,H2,...`: power sums $\sum N^k$ ($k\le4$) of window prime counts $N=\pi(x+H)-\pi(x)$, $x=X+jS<X+R$, by $NB$ contiguous x-blocks (segmented odd sieve, OpenMP). Use $S=1$ (or coprime to 30): aligned starts bias the statistics (exp 359) | exp359 `diag359.c` (unchanged but the usage line) |

## Changelog (entries for these modules)

- 2026-11-11 (exp253): added `gaptail`, moved from exp252 (`model252.tail_const/singular_tables/cumulant_sums`, `grade252.read_oes/
  read_census/model_count_range`; logic unchanged; `singular_tables` takes `tmax, b, y` (exp 252: 1500, 1500, 2e8), `read_census` a path,
  `model_count_range` the ln P function). Tests: `tests/test_gaptail.py` (exp 252's recorded C2, C3', A, Q, Cn; S3 against a direct
  product; the count integral against li; the census total for [1e11, 2e11)).
- 2026-11-11 (exp258): added `hlsums`, moved unchanged from exp253 `sums253.c` (only an origin line is new); then a new option: a
  fifth constant $C_5'=\prod_{\ell\ge7}(1-5/\ell)(1-1/\ell)^{-5}$ adds a column $T_5$ (five-point series; $\ell=5$ explicit since $f_5(5)=0$).
  Without it the output is unchanged (test: identical first four columns, and exp 253's recorded rows reproduced). Tests:
  `tests/test_hlsums.py` (exp 253's output for $k\le200$; $T_4$ and $T_5$ against brute-force products for $k\le30$).
- 2026-11-21 (exp361): added `wincumul` (exp359's model, unchanged; new fourth-order functions) and `wincount` (exp359's `diag359.c`, unchanged except the usage line). No existing function changed.
- 2026-11-30 (exp504): added `gapmodel`, moved unchanged from exp499 `model499.py` (imports made package-relative), with the new `P_full` and `gap_moment`; added `gapcov`, moved unchanged from exp499 `gapcov499.c`, with the new option `p` (sums of g³ and g⁴; default output unchanged). Tests: `moments` reproduces exp 499's order-4 values at L = 19.10; `gap_moment` agrees with `moments`' c_V; `gapcov` equals numpy exactly on [10⁷, 1.3·10⁷) for 1 and 3 blocks, with and without `p`.
- 2026-11-30 (exp508): added `hlenum`, moved unchanged from exp362 `enum362.c`, with the new option `-2` (sums by size, interior element and largest element); `gapcov` gains option `j` (histograms of gaps and gap pairs below 128). Default outputs of both are unchanged (checked byte for byte for `gapcov`). Tests: `hlenum` against brute-force enumeration for HMAX = 22 in both modes; `gapcov j` histograms equal numpy on [10⁷, 1.1·10⁷).
- 2026-11-30 (exp518): `hlenum` gains option `-3` (sums by size, two interior elements and largest element; HMAX ≤ 64); `gapcov` gains option `t` (histograms of three consecutive gaps with sum < 64); new module `threegap`. Default, `-2`, `p`, `j` and `pj` outputs unchanged (checked byte for byte against the previous build). Tests: `-3` against brute force at HMAX = 22; `t` against numpy on [10⁷, 1.1·10⁷); `law3` against a direct inclusion–exclusion for four cells at HM = 30.
- 2026-11-30 (exp525): `hlenum -3` accepts HMAX ≤ 96 (arrays widened; output for HMAX ≤ 64 unchanged, checked byte for byte), `threegap.pattern_sums3` accepts HM ≤ 96 accordingly; `gapcov` gains option `w` (histograms of three consecutive gaps with sum < 96, lines `h3w`). Default, `p` and `jt` outputs unchanged (byte for byte). Tests: `-3` at HMAX = 80 against the default sums (C(k−2, 2) interior pairs); `w` against numpy and against `t` below 64; `pattern_sums3(68)` symmetric.
