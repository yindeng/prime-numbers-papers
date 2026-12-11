# Experiment 305: dials near −1. For z = −e^{iε}, the mean of z^{Ω(n)} vanishes linearly as ε → 0, and the sum crosses over from parity-like to bias-dominated near the predicted ε* (6.7·10⁻⁴ at 10¹¹). The size information hidden in parity is the main term of Σλ(n)Ω(n) (3.34·10⁸ at 10¹¹, predicted 3.31·10⁸). Exp 124's two-dial memory law holds where measurable (17 cells, ratio 0.999) and sinks into the noise near −1 as predicted

Run November 15, 2026. Part of the computations behind the paper in the parent folder (see `../../README.md`).

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

From `code/exp305_near_parity/`, with `OMP_WAIT_POLICY=passive`:
- **Theory (no data):** `python3 theory305.py` (5 min) → `theory305.txt`.
- **Memory windows:** `../../lib/primelab/omegajoint X 1000000000 10 1,2,3,6` for X = 10¹², 10¹⁴ (about 15 s each on 4 cores) → `joint305_X.txt`, first line `provenance_line()`.
- **Prefix histograms:** `gcc -O3 -march=native -fopenmp -o hist305 hist305.c -lm; ./hist305 100000000000` (20 min) → `hist305_out.txt`.
- **Grading:** `python3 grade305.py > grade305_out.txt`.
- **Post hoc:** `../../lib/primelab/omegajoint 1001000000000 1000000000 10 1,2,3,6` → `posthoc305_joint_W3b.txt`; then `python3 posthoc305.py > posthoc305_out.txt` (a few minutes).
