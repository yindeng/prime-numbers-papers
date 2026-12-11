# Experiment 281: does the gap repeat? p + 2g (next prime + the same gap) is prime 1.1–1.2% more often than Hardy–Littlewood predicts from the pair (p, p + g) alone (20σ and 53σ). Using p's actual residues, which carry the information that the gap is empty, removes the excess to within 0.06% and 0.02%, and reproduces the per-gap pattern from −2.5% (g = 36) to +4% (g = 54)

Run November 13, 2026. Part of the computations behind the paper in the parent folder (see `../../README.md`).

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

From `code/exp281_gap_repeat/`:
- `gcc -O3 -march=native -fopenmp -o gap281 gap281.c -lm`.
- `./gap281 10000000000 0 > design281_1e10.txt` (design, no primality test of p + 2g; 1.5 min on 4 cores).
- `./gap281 10000000000 1 > count281_1e10.txt` (1.5 min).
- `python3 grade281.py`.
