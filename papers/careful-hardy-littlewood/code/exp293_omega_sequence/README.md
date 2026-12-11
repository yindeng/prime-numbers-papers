# Experiment 293: the prime-factor count Ω(n), read as a sequence, has memory only through divisibility. Its covariance at lag h tends to an additive function K(h) of the lag (K(1) = −1.375), approached with a 1/ln N correction. The parity λ(n) has no memory: autocorrelations at noise level for 200 lags, and its blocks up to length 20 are as uniform as coin flips (to 10⁹)

Run November 14, 2026. Part of the computations behind the paper in the parent folder (see `../../README.md`).

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

From `code/exp293_omega_sequence/`:
- **Build:** `gcc -O3 -march=native -fopenmp -o omega293 omega293.c -lm`.
- **Development:** `./omega293 100000000 200 0 > dev293_1e8.txt` (3 s).
- **Registered run:** `./omega293 1000000000 200 20 > raw.txt` (42 s on 4 cores, 1 GB RAM). Then `grep -v '^B20 ' raw.txt > count293_1e9.txt` and `python3 serial293.py raw.txt > serial293_out.txt`. The 2²⁰ block counts in `raw.txt` (about 20 MB) are not committed.
- **Grading:** `python3 grade293.py > grade293_out.txt`. The fit is in `python3 predict293.py dev293_1e8.txt`.
- **Calibration (after review):** `gcc -O3 -o calib293 calib293.c`; `./calib293 999999999 20 100 SEED0` for SEED0 = 1000, 1100, 1200, 1300, concatenated into `calib293_sims.txt` (8 min on 4 cores); `python3 calibrate293.py calib293_sims.txt serial293_out.txt > calibrate293_out.txt`.
- **Control:** `gcc -O3 -o control293 control293.c`; `./control293 999999999 20 SEED > raw_ctl.txt; python3 serial293.py raw_ctl.txt` for SEED = 1, 2, 3 (`control293_out.txt`).
