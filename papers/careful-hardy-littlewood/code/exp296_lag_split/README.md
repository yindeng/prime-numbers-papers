# Experiment 296: the prime-neighbour parity bias across lags is not a square-class effect (10 of 14 lags negative, uncorrelated with the square-class prediction). Split by Ω(n), the parity sum is not a random split: the prime and semiprime drifts beat 29/32 and 32/32 random splits of the same λ path, and the parts cancel less than random splits do. Split by residue class instead, every part is rigid

Run November 14, 2026. Part of the computations behind the paper in the parent folder (see `../../README.md`).

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

From `code/exp296_lag_split/`, with `OMP_WAIT_POLICY=passive` (busy-waiting threads slow `split296` about 25×):
- **Build:** `gcc -O3 -march=native -fopenmp -o lag296 lag296.c -lm`; the same for `split296.c` and `diag296.c`; `make -C ../../lib` for `sqclass`.
- **Square classes:** `../../lib/primelab/sqclass 100000000000 40 100 h > sqh296_h<h>.txt` for each lag (seconds).
- **Runs:** `./split296 10000000000 40 32 1 > split296_1e10.txt` (14 min on 4 cores); `./lag296 100000000000 40 > lag296_1e11.txt` (19 min). Each starts with the provenance line.
- **Grading:** `python3 grade296.py > grade296_out.txt`.
- **Post hoc control:** `./diag296 1000000000 40 32 1 0 > diag296_lambda_1e9.txt` and `... 1 > diag296_coin_1e9.txt` (about 1.5 min each); `python3 diagcmp296.py > diagcmp296_out.txt`.
