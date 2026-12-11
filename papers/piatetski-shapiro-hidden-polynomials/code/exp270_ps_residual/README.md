# Experiment 270: the remaining deficit in primes of ⌊n^{3/2}⌋ comes from small primes acting through the hidden polynomial. With exact divisibility by m = round(√n) and by the primes ≤ 30–100, the prediction fits fresh data to +0.008% (+0.8σ), against −0.062% (−6.2σ) for m alone and −0.44% (−34σ) for the plain heuristic

Run November 12, 2026. Part of the computations behind the paper in the parent folder (see `../../README.md`).

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

From `code/exp270_ps_residual/`:
- `gcc -O3 -march=native -fopenmp -o models270 models270.c -lquadmath -lm`.
- Design: `./models270 3/2 1000000000 4000000000 100000000 0` (16 min on 4 cores), plus the other `design270_*.txt` runs.
- Fresh run: `./models270 3/2 1000000000 4000000000 100000000 1 > run270_3_2_fresh.txt` (about 20 min).
- `python3 mechanism270.py` (about 1 min).
- `PYTHONPATH=../../lib python3 analyze270.py` writes `analyze270_out.txt`. Primelab the recorded commit.
