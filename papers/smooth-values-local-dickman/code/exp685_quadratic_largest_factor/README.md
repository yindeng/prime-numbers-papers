# Experiment 685: the largest-factor constant K for n²+1 and n²+n+1, with a literature check

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

All in `code/exp685_quadratic_largest_factor/`. `gcc -O2 -o lpf685 lpf685.c -lm`.

- `python3 check685.py 3000` checks the sieve.
- `python3 k685.py 100000000 10000000` gives the constants (about 3 min).
- `./lpf685 10000000 20000000 > calib685.txt` is the calibration (1 s).
- `./lpf685 100000000 200000000 > out685_1e8.txt` (14 s) and `./lpf685 1000000000 1100000000 > out685_1e9.txt`
  (41 s, 2.3 GB) are the tests.
- `python3 ana685.py <out> <lo> <hi> 20000 > <out>_ana.txt` analyses each output.
- `python3 grade685.py out685_1e9.txt 1000000000 1100000000 > grade685_p5.txt` is P5.
