# Experiment 754: the √p variance levels come from an exact palindrome doubling times the half-period fluctuation

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

From `lib/` built, in `code/exp754_variance_derivation/`:
- `cc -O3 -o decomp754 decomp754.c -lm`, then `./decomp754 10000000 10500000 1 > decomp_1e7.txt` (and
  `100000000 105000000 10 > decomp_1e8.txt`).
- `python3 analyze754.py decomp_1e7.txt decomp_1e8.txt > analyze754.txt`.
