# Experiment 690: the next term in the largest-prime-factor law for n² + bn + c, and the first real-quadratic test

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

All in `code/exp690_real_quadratic_lpf/`. `gcc -O2 -o lpf690 lpf690.c -lm`.

- `python3 k690.py b c 1e8 1e7` for (b, c) = (0, 1), (1, 1), (0, −2), (1, −1) gives `consts690.txt` (a few minutes each).
- `python3 check690.py 3000` checks the sieve.
- `./lpf690 b c 10000000 20000000 > calib690_<f>.txt` are the calibrations; `python3 ana690.py - b c lo hi 20000`
  gives the predictions (`model690_*.txt`).
- `./run690.sh` runs the six test ranges (about 6 min; up to about 3.5 GB of memory); `python3 ana690.py out690_<f>_<T>.txt b c lo
  hi 20000 > out690_<f>_<T>_ana.txt` analyses each, and `python3 grade690.py > grade690.txt` grades.
