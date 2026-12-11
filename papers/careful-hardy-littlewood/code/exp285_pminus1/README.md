# Experiment 285: p + f(p − 1). Shifts built from the factorisation of p − 1 break plain HL by 2.9% (twice the largest prime factor) and 1.1% (the number of divisors), at 140σ and 63σ. A random model with no primality information predicts both corrections a priori, to within 1.1σ and 1.2σ

Run November 14, 2026. Part of the computations behind the paper in the parent folder (see `../../README.md`).

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

From `code/exp285_pminus1/`:
- `gcc -O3 -march=native -fopenmp -o pm285 pm285.c -lm`.
- `./pm285 1000000000 10000000000 0 1 > design285.txt`; `./pm285 ... 2 3 > model285.txt`; `./pm285 ... 3 1 > primesratio285.txt` (about 25 min in total on 4 cores).
- `./pm285 1000000000 10000000000 1 1 > count285.txt` (about 15 min).
- `python3 predict285.py count285.txt`.
