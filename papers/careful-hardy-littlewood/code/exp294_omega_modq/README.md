# Experiment 294: memory of Ω(n) mod q across lags. Exp 124's two-dial law predicts it a priori at q = 3, 4, 6 (42/42 cells), with strength falling steeply from q = 6 to q = 3. For parity (q = 2) the law has no main term at all, because 1/Γ(z) vanishes on the unit circle only at z = −1, and the data are consistent with no memory. The same law, through its size shift, explains exp 293's covariance correction blind at two fresh heights

Run November 14, 2026. Part of the computations behind the paper in the parent folder (see `../../README.md`).

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

From `code/exp294_omega_modq/`:
- **Theory (no data):** `python3 theory294.py` (2 min).
- **Build:** `gcc -O3 -march=native -fopenmp -o joint294 joint294.c -lm` (includes `lib/primelab/omegaseg.h`).
- **Counts:** `./joint294 100000000000 1000000000 10 1,2,...,60,105,120,165,195,199 > joint294_W1.txt` (28 s), the same with x0 = 10000000000000 for W2 (30 s), then `gzip`. Each output starts with the `provenance_line()` of the recorded commit.
- **Grading:** `python3 grade294.py > grade294_out.txt`.
