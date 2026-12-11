# Experiment 277: p + π(p) is prime exactly as often as Hardy–Littlewood predicts. Up to 10¹¹: 169 636 206 observed vs 169 636 441.8 predicted (−0.00014%, z = −0.02); every class of k mod 30 within 1.4σ; p_k mod ℓ independent of k mod ℓ

Run November 13, 2026. Part of the computations behind the paper in the parent folder (see `../../README.md`).

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

From `code/exp277_p_plus_pi/`:
- `gcc -O3 -march=native -fopenmp -o pk277 pk277.c -lm`.
- `./pk277 100000000000 > pk277_1e11.txt` (6.7 min on 4 cores).
- `python3 analyze277.py pk277_1e11.txt`.
