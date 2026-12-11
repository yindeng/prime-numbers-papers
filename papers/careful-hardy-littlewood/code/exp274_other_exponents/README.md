# Experiment 274: the local-singular-series model predicts primes in ⌊n^{4/3}⌋, ⌊n^{5/4}⌋ and ⌊n^{6/5}⌋ on fresh data, with no fitting (|z| ≤ 1.2). The plain heuristic overcounts 4/3 by 0.042% (−4.7σ); 5/4 and 6/5 show the predicted negative sign at 2σ and 1.5σ

Run November 13, 2026. Part of the computations behind the paper in the parent folder (see `../../README.md`).

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

From `code/exp274_other_exponents/`:
- `gcc -O3 -march=native -fopenmp -o models274 models274.c -lquadmath -lgmp -lm`.
- Designs: `./models274 a b 2 1000000000 100000000 0` (about 12 min each).
- Runs:
  - `./models274 4 3 1000000000 4000000000 100000000 1` (about 38 min);
  - `./models274 5 4 2 2000000000 100000000 1`;
  - `./models274 6 5 2 1000000000 100000000 1`.
- `python3 grade274.py run274_*.txt`.

The first chained run was interrupted by a worker restart after the 5/4 run; 6/5 was rerun from scratch.
