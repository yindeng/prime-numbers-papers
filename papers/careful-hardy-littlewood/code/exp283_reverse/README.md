# Experiment 283: p + rev(p). Digit reversal hides strong local structure (101 divides N up to 5.7× as often as chance, 9901 up to 19×, 37 almost never), and a random model reproduces all of it a priori. The registered prime-count prediction failed (−19σ and −5σ) through two flaws in my method. Corrected after the fact, 11-digit p agree to about 0.07%; 9-digit p keep an unexplained −0.7%

Run November 13, 2026. Part of the computations behind the paper in the parent folder (see `../../README.md`).

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

From `code/exp283_reverse/`:
- **Build:** `gcc -O3 -march=native -fopenmp -o rev283 rev283.c -lm`.
- **Design and random model** (no primality of N): `./rev283 1e8 1e9 1 0`, `./rev283 1e10 1e11 4 0`, `./rev283 1e8 1e9 1 2`, `./rev283 1e10 1e11 8 2`, written as integers. About 11 min in total on 4 cores.
- **Counts:** `./rev283 100000000 1000000000 1 1`, `./rev283 1000000000 10000000000 1000 1`, `./rev283 10000000000 100000000000 4 1`. About 15 min.
- **Registered grading:** `python3 predict283.py count283_D9.txt count283_D11.txt --rough rough283_D9.txt rough283_D11.txt`.
- **Post hoc:** `python3 predictw283.py`; `calib2_283`, `screen283`, `diag283` and `dp283` as in their headers.
