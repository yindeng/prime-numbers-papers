# Experiment 303: single echoes. On perfect squares n = m², ⌊n^{3/2}⌋ = m³, so λ(⌊n^{3/2}⌋) = (−1)^{Ω(n)/2} exactly: a thin set of n whose parity is fixed by n's own factor count, with a sign that depends on Ω(n) mod 4. The predicted class-by-class bias is detected (matched filter Z = 2.83 against a predicted 2.92 as registered; 3.20 against 3.22 with the variance corrected after review) and the n² + 1 control shows nothing

Run November 15, 2026. Part of the computations behind the paper in the parent folder (see `../../README.md`).

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

From `code/exp303_single_echoes/`, with `OMP_WAIT_POLICY=passive`:
- **Build the shared tool:** `make -C ../../lib` (builds `lib/primelab/echo`; `make -C ../../lib test` checks it against exp 302's outputs and sympy).
- **Predictions (no λ):** `python3 predict303.py > predict303.txt` (minutes).
- **Measurements:** for j = 10..29, `../../lib/primelab/echo measure 2 $((1<<j)) $((1<<(j+1)))` and the same with `3` for n² + 1, all into `measure303.txt`, with `primelab.provenance_line()` as the first line (2 h 22 min on 4 cores; the last n² + 1 window takes most of it).
- **Grading:** `python3 grade303.py > grade303_out.txt`; corrected variance: `python3 posthoc303.py > posthoc303_out.txt`.
