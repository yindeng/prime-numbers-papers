# Experiment 699: the leftover p(n) mod 5, 7, 13 zero excess sits on 24n − 1 with ℓ | h(−(24n − 1))

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

All in `code/exp699_partition_classno/`. `gcc -O3 -march=native -fopenmp -o pc699 pc699.c -lm`.

- `python3 check699.py 3000 > check699.txt` checks against sympy and a direct form count (about 1 min).
- `./pc699 0 200000 > calib699.txt` is the calibration (7 s).
- `./pc699 200000 2000000 > out699.txt` is the registered run (458 s, 4 cores, 1.2 GB); `python3 grade699.py out699.txt > grade699.txt`.
- `./pc699 200000 2000000 dump > DUMP` (about 8 min, 24 MB, not committed), then `python3 posthoc699.py DUMP > posthoc699.txt`.
