# Experiment 750: sums of pᵏ for −1 < k < 0 — term-dominance at k = −½, a sign change of the limiting constant near −0.544, and a wider literature check

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

In `code/exp750_prime_power_neg/`:
- `gcc -O3 -fopenmp -o pk750 pk750.c -lquadmath -lm && ./pk750 1000000000 > out750.txt` (~3 min, 4 cores).
- `python3 grade750.py out750.txt > grade750.txt` (P1–P3).
- `python3 model750.py zeros750.txt` (RH+LI densities; the Monte Carlo takes ~90 s).
- `gcc -O3 -o signcheck750 signcheck750.c -lquadmath -lm && ./signcheck750 > signcheck750.txt` (offset near k\*,
  ~20 s), and `python3 signcheck750.py` (C_k closed form and the root k\*; needs mpmath + sympy).
