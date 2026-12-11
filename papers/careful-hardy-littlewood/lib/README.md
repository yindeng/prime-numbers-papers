# primelab (subset)

The parts of the author's shared library `primelab` that the code of this paper uses, copied with their tests (only comments that pointed into the private working repository were edited).
The "From" column and the changelog name the computation (experiment number) where each piece of code was first written;
only those numbers that have a folder in `../code/` are part of this repository.

```bash
make            # build the C programs (gcc with OpenMP, GMP)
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
| `dualsp.c`, `dualcount.c` (C binaries, `make -C lib`) | `dualsp b p H`: stationary-phase series $C_p$ for $\#\{n\le N:p\mid\lfloor n^{1+1/b}\rfloor\}=N/p+C_pN^{c/2}$ (prime-power Gauss sums; refuses H where $h^b(b+1)^{b+1}$ overflows); `dualcount A B N1 N2 ...`: exact counts of $p\mid\lfloor n^{A/B}\rfloor$ ($A=0$: $\sqrt2$), quad precision with a GMP guard | exp278 `sp278.c`, `count278.c` (unchanged) |
| `omegaseg.h` (C, header-only), `omegawin` (test driver, `make -C lib`) | `omegaseg_primes(xmax, &P)`, `omegaseg_window(x0, len, O, P, np)`: $\Omega(n)$ on a window $[x_0,x_0+\text{len})$ by segmented division (OpenMP over segments); `omegawin x0 len` prints the values | exp293 `omega293.c` (its sieve loop, generalised to a window start and 64-bit cofactors) |
| `sqclass` (C binary, `make -C lib`) | `sqclass X PER SMAX [h]`: square-class part $T_h(x)=\sum_{s\le S_{\max}\text{ squarefree}}\lambda(s)\#\{p\le x:p+h=sm^2\}$ of $\sum_p\lambda(p+h)$ at log-spaced checkpoints (primality by deterministic Miller–Rabin) | exp295 `sqclass295.c` (shift $h$ added; $h=1$ reproduces it) |
| `coinnull` | `null_stats(Ns, nsim, seed)`: coin-walk null (sd and mean over checkpoints of $W/\sqrt N$) for running sums observed at log-spaced checkpoints | exp295 `null295.py` |
| `pollard.h` (C, header-only), `omegapoll`, `factorpoll` (test drivers) | `isprime(n)` (deterministic Miller–Rabin), `Omega(n)` (trial division + Pollard–Brent) for $n<2^{63}$; `factor64(n, f)`: all prime factors with multiplicity (new, exp326); call `pollard_init()` first | exp297 `classes297.c` (unchanged functions); `factor64` from exp325 `dil325.c` |
| `echo` (C binary, `make -C lib`) | `echo predict f X1 X2`: multiplicative-echo pair counts $P_a$ (variance $N_a+2P_a$ of $\sum_{n\in[X_1,X_2),\Omega(n)=a}\lambda(f(n))$) for f = 0 ⌊n√2⌋, 1 ⌊nπ⌋, 2 ⌊n^{3/2}⌋, 3 n²+1; `echo measure f X1 X2`: the measured sums $S_a$ | exp302 `echo302.c` (unchanged) |
| `omegajoint` (C binary, `make -C lib`) | `omegajoint x0 B NSUB h1,h2,...`: joint histograms of $(\Omega(n),\Omega(n+h))$ and the one-point histogram of $\Omega(n)$ on $NSUB$ sub-windows of $[x_0,x_0+B)$ (output lines `H h sub a b count`, `M sub a count`) | exp294 `joint294.c` (unchanged) |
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
- 2026-10-28 (exp137): added `oneswap.c` (moved unchanged from exp133 `q133.c`; binary built by `make -C lib`), the wrapper
  `oneswap.line_sum` (new; Qmax is an argument) and `sdelange` (moved unchanged from exp133 `sd133.py`). Tests: exp 133's
  recorded line sums, its brute-force reference value, the density against the integer mean at 1e9, recorded λ at z = 0.5.
- 2026-10-29 (exp145): added `kpoint`, moved unchanged from exp125 `kpt125.py` (second use). Tests: two-point values
  against `zomega.singular`, and exp125's recorded lag sum A(10^3) for the pair (0.5, 0.5), h = 2.
- 2026-11-15 (exp305): added `omegajoint`, moved unchanged from exp294 `joint294.c` (only an origin note, the usage text and the include
  path are new; the output header still reads `# joint294`). Tests: `tests/test_omegajoint.py` (brute force against sympy on small
  windows, and a window at 10^14).
- 2026-11-18 (exp326): added `factor64(n, f)` (and helper `factor64_big`) to `pollard.h`, moved from exp325 `dil325.c` (its factorisation inside `code()`), and the test driver `factorpoll`. New functions only; `isprime`, `Omega` unchanged. Test: factorisations of 271 values (up to 9·10¹⁸) against sympy.
