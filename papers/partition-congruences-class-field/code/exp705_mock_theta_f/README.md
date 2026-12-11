# Experiment 705: zeros of Ramanujan's mock theta coefficients mod ℓ come from small prime factors, not the class field

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

In `code/exp705_mock_theta_f/`:

- `gcc -O3 -march=native -fopenmp -o mt705 mt705.c`; `python3 check705.py > check705.txt`.
- `mkdir -p B; ./mt705 20000000 B 5,7,11,13,17,19,23` (mt705 does not create B; 9 min on 4 cores; 7 files of 20 MB in B, not committed).
- `python3 om705.py B 2000000 20000000 5,7,11,13,17,19,23 > out705.txt` (12 s);
  `python3 grade705.py out705.txt > grade705.txt`.
- Calibration: `mkdir -p B2; ./mt705 2000000 B2 ...`; `python3 om705.py B2 200000 2000000 ... > calib705.txt`.
- `python3 posthoc705.py B 2000000 20000000 7,11 > posthoc705.txt` (30 s).
