# Experiment 124: Two-dial pair correlations of z^Ω — a two-variable singular series that contains Hardy–Littlewood, with an exact 1/log x correction

Run October 27, 2026. Part of the computations behind the paper in the parent folder (see `../../README.md`).

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

```bash
cd code/exp124_two_dial_pairs
gcc -O2 -fopenmp -o omega124 omega124.c -lm
for e in 8 10 12 14 16; do ./omega124 $(python3 -c "print(10**$e)") 100000000 100 hist_1e$e.bin; done   # ~1-3 s each, 3.7 MB each
