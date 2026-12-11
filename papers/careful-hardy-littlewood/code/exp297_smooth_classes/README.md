# Experiment 297: square classes with a logarithmic taper do not reach Pólya's drift at any computable cutoff (−0.38 at Y = 10⁵ against −0.685), and with one λ path to 10¹¹ the per-class drift shares and per-lag prime biases cannot be told apart from noise. Exp 296's lag pattern is consistent with zero bias (χ² 12.6 for 14 lags)

Run November 14, 2026. Part of the computations behind the paper in the parent folder (see `../../README.md`).

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

From `code/exp297_smooth_classes/`:
- **Build:** `gcc -O3 -march=native -fopenmp -o classes297 classes297.c -lm`.
- **Grids:** the checkpoints in [10⁹, 10¹¹] of exp 295 (`grid295.txt`) and exp 296 (`grid296.txt`).
- **Runs** (with `OMP_WAIT_POLICY=passive`):
  - `./classes297 100000 1 0 2 grid295.txt > classes297_omega.txt` (2 min on 4 cores);
  - for each lag h, `./classes297 100000 h 1 17 grid296.txt > classes297_lag_h<h>.txt` (seconds each).
- **Grading:** `python3 grade297.py > grade297_out.txt`.
