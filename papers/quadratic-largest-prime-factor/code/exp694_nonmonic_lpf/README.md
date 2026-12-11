# Experiment 694: largest prime factor of non-monic quadratics: a double-count in the model, and a class-number-2 test

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

All in `code/exp694_nonmonic_lpf/`. `gcc -O3 -march=native -o lpf694 lpf694.c -lm`.

- `python3 k694.py a b c 1e8 [1e7]` gives the constants (about 1 min each).
- `python3 check694.py 3000` checks the sieve against sympy.
- `bash run694.sh` runs the eight ranges (about 8 min, up to 3.1 GB each). Then
  `python3 ana694.py out694_<a_b_c>_<T>.txt a b c lo hi 20000` for each, and `python3 grade694.py > grade694.txt`.
