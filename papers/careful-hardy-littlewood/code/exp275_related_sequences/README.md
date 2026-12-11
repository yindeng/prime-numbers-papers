# Experiment 275: the framework predicts the sign and size for ⌊n^{3/2}⌋ + c. Shifting by ±1 turns the 0.74% deficit into surpluses of +0.48% and +0.30% (about 9σ), as predicted; +2 gives −0.12%; the irrational control ⌊√2·n²⌋ follows the plain heuristic

Run November 13, 2026. Part of the computations behind the paper in the parent folder (see `../../README.md`).

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

From `code/exp275_related_sequences/`:
- `gcc -O3 -march=native -fopenmp -o models275 models275.c -lquadmath -lgmp -lm`.
- `./models275 KIND C N0 1000000000 100000000 1` for (shift, 1, 2), (shift, −1, 3), (shift, 2, 2), (sqrtk, 7, 2), (sqrt2sq, 0, 2): about 13 min each on 4 cores.
- `python3 grade275.py run275_*.txt`.
