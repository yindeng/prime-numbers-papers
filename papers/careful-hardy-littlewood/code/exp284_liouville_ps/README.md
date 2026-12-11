# Experiment 284: the hidden algebra of ⌊n^{3/2}⌋ does not reach the parity side. Σ λ(⌊n^{3/2}⌋) behaves like a random walk (|S| ≤ 1.27√N up to 10⁹; S/N^{3/4} = 0.007 at 10⁹, against 0.1–0.2 for the divisibility term), inside and outside the stretch windows, just like the control ⌊n^{√2}⌋

Run November 14, 2026. Part of the computations behind the paper in the parent folder (see `../../README.md`).

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

From `code/exp284_liouville_ps/`:
- `gcc -O3 -march=native -fopenmp -o liou284 liou284.c -lquadmath -lm`.
- `./liou284 0 1000000 10000000 100000000 1000000000` (⌊n^{3/2}⌋) and `./liou284 1 ...` (⌊n^{√2}⌋): together about 40 min on 4 cores.
- Checks: `./liou284 0 s999998001 1000000000` against sympy factorisation.
