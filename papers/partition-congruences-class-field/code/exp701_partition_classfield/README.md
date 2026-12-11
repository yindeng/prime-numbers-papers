# Experiment 701: p(n) ≡ 0 mod 5, 7, 13 is forced when 2 and 3 split completely in an unramified ℓ-extension of Q(√(1 − 24n))

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

All in `code/exp701_partition_classfield/`. `gcc -O3 -march=native -fopenmp -o pc701 pc701.c -lm`.

- `python3 check701.py 3000 > check701.txt`.
- `./pc701 0 200000 dump > D0 && python3 cls701.py D0 > calib701.txt` is the calibration (10 s).
- `./pc701 6000000 8000000 dump > D` (23 min on 4 cores, 1.3 GB RAM, 30 MB output, not committed), then
  `python3 cls701.py D > out701.txt` (31 s) and `python3 grade701.py out701.txt > grade701.txt`.
- `python3 posthoc701.py D > posthoc701.txt` (5 s) and `python3 posthoc701b.py D > posthoc701b.txt` (90 s).
