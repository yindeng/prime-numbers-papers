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
| `wdickman` (C) | `wdickman POLY NLO NHI NSUB delta P0 a...`: no-fit weighted-Dickman model for P(P⁺(f(n)) ≤ n^a), f(n) a random integer of its size with f's exact local valuation laws, averaged over n ∈ [NLO, NHI]: POLY 0 integers of size n², 1 n²+1, 3 n²+n+1, 2 shifted primes p ∓ 1 (primes weighted dn/ln n), 4 n³+2, 5 n³−3n+1 (cubics: generic root-count weights, A from the Dedekind residue). Primes ≤ P0 convolved exactly, larger ones by the log-derivative recursion | exp743 `wd743.c` (polys 0, 1, 3 unchanged); poly 2 new (exp744); polys 4, 5 new (exp745) |

## Changelog (entries for these modules)

- 2026-12-07 (exp744): added `wdickman`, moved from exp743 `wd743.c` (header comment only for polys 0, 1, 3) with a new option poly 2 (shifted primes p ∓ 1: odd q with P(q^e ∥ p ∓ 1) = q^−e, 2-part with absolute weights 2^−e, A = 2C₂). Tests: exp 743's registered value for n²+1 (a = 0.4) to 10⁻⁶; integers near ρ(2); shifted primes normalised to 1 at a → 1.
- 2026-12-07 (exp745): `wdickman` gains polys 4 (n³+2) and 5 (n³−3n+1): unramified p with r roots mod p get w_p(e) = r(1−1/p)p^−e/(1−r/p) and c_e = p^−e + (−1)^(e+1)((r−1)/(p−r))^e; ramified p (2 for n³+2, 3 for both) have v_p = 1 with probability 1/p; A = 1.2985395576 and 2.9783198573 (exp745 `const745.py`). Polys 0–3 give byte-identical output. Ramified primes are also handled in the large-prime recursion (c_e = (−1)^(e+1)(p−1)^−e), which matters only when P0 < 3 (review).
