# Experiment 687: how often Σ pᵏ is ahead of li(x^{k+1}): densities to five digits, literature, and new exponents

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

All in `code/exp687_prime_power_sums_k/`. `gcc -O3 -fopenmp -o pk687 pk687.c -lquadmath -lm`.

- `python3 model687.py zeros687.txt > densities687.txt` gives the densities (about 1 min).
- `./pk687 1000000000 > calib687_1e9.txt` is the calibration (19 s); `python3 grade687.py zeros687.txt calib687_1e9.txt 1e6 1e9`
  grades it.
- `./pk687 100000000000 > out687.txt` is the registered run (2 min 50 s, 4 cores); `python3 grade687.py zeros687.txt out687.txt 1e9 1e11`
  grades it.
