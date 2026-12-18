# primelab (subset)

The parts of the author's shared library `primelab` that the code of this paper uses, copied with their tests (only comments that pointed into the private working repository were edited).
The "From" column and the changelog name the computation (experiment number) where each piece of code was first written;
only those numbers that have a folder in `../code/` are part of this repository.

```bash
make test       # run the tests (pytest; the ecbsgs.h test compiles a small driver with gcc)
```

Python code imports it with

```python
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../lib'))
from primelab import provenance_line   # first line of every output file
```

C code includes `ecbsgs.h` with `-I ../../lib/primelab` (see `../code/exp776_bsd_product/README.md`).

| Module | What | From |
|---|---|---|
| `provenance` | `provenance()`, `provenance_line()`: the commit that produced an output | library core |
| `ecbsgs.h` (C header) | a_p of y² = x³ + Ax + B over F_p: `bsgs(p, &seed)` (x-only baby-step giant-step, O(p^{1/4}); small-order points skipped, quadratic-twist points resolve ambiguity), `brute(p)`, `isprime(n)` (n < 3.4·10¹⁴); set thread-local `A_`, `B_` first. 10⁹ in about 34 min on 4 cores | exp611 `kob611.c` (moved by exp612) |
| `bsdprod` (Py) | BSD partial Euler products at s = 1: `model(g, t, sig)` → (F1, F2) zero waves 2Σsin(γt)/γ and its 1/t correction, Gaussian-smoothed; `smooth(y, sig, h)`; `load776(raw, lvals, zeros)` reads exp 776-format files; `scaled_error(x, L, r, Lr, loc)` → t, D = t·log(P/(C t^r)) with Goldfeld's C | exp776 `ana776.py` (model, smooth; moved by exp777) |

## Changelog (entries for these modules)

- 2026-12-17 (exp777): added `bsdprod`, moved unchanged from exp776 `ana776.py` (`model`, `smooth`); `load776` and `scaled_error` repeat ana776.py's loading and D computation. Tests (`test_bsdprod.py`): smoothing a sine wave equals the analytic Gaussian damping; values of F1, F2; a planted D is recovered.
