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
| `consres` (C binary, `make -C lib`) | `consres [-f x0] nthreads x1 x2 ...`: consecutive primes $p<p'$ ($p\ge17$, or $p\ge x_0$ with `-f`, pair counted when $p<x$) by ordered residue classes $(a,b)$ mod $q\in\{3,4,5,7,8,9,10,11,12,15,24,30\}$: count, $\sum g$, $\sum g^2$ at each checkpoint (segmented sieve, threads) | exp255 `mirror255.c` (`-f` new, exp256) |
