# Experiment 684: the zero excess of p(n) mod 5, 7 and 13 comes from Hecke multipliers on square factors of 24n − 1

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

All in `code/exp684_partition_hecke/`. `gcc -O2 -o pm684 pm684.c`, then for ℓ in 5 7 11 13:
`./pm684 40000000 ℓ > <pdir>/pℓ.bin` (about 16 min for all four in parallel, 40 MB each, not committed).

- `python3 fit684.py 2000000 <pdir>` writes the three tables (under a second).
- `python3 test684.py 0 2000000 <pdir> > calib684_n2e6.txt` is the calibration.
- `python3 test684.py 2000000 40000000 <pdir> > out684.txt` is the registered run (16 s).
- `python3 p3fix684.py 2000000 40000000 <pdir> > p3fix684.txt` is the calibrated P3 (about 1 min).
- `python3 posthoc684.py 40000000 <pdir> > posthoc684.txt` is the post hoc split (about 1 min).
