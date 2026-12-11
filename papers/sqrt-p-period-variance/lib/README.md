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

## Changelog (entries for these modules)

- 2026-12-09 (exp752): added `cfperiod`, moved unchanged from exp683 `cf683.c` (whose period recursion and D are exp639 `cf639.c`; only a header comment is new). Columns p l T D: CF period length of sqrt(p), reduced-state count T of discriminant 4p, D = log eps - lambda*l. Tests: `tests/test_cfperiod.py` (known CF periods of sqrt(p); l, T and D against a brute-force reduced-state count and the D formula for all odd primes < 2000; step subsampling).
- 2026-12-09 (exp753): new behaviour in `cfperiod` added as an option (not a change to the default): a literal 4th argument `cyc` appends a 5th column hc, the number of orbits of the reduction map on the reduced states = the reduced-form cycle count of disc 4p. The 3-argument default output is byte-identical to before (regression-tested). Logic is the same orbit count as exp752 `cyc752.c` (moved in, not copied). Tests: default columns unchanged with the option, hc against a brute-force orbit count, and the exact parity identity hc odd iff period length even, for odd primes < 2000.
