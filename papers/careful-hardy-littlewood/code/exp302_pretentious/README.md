# Experiment 302: pretentiousness and the parity principle. Non-pretentious multiplicative ±1 functions all behave like λ; the pretentious one fails exactly on residues; coins fail exactly the exception clause. A multiplicative-echo formula predicts the √N-scale variance of λ along Beatty maps and ⌊n^{3/2}⌋ with no λ input, and it accounts for exp 301's Beatty anomaly (χ² 53.6 → 24.4 on 12)

Run November 15, 2026. Part of the computations behind the paper in the parent folder (see `../../README.md`).

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

From `code/exp302_pretentious/`, with `OMP_WAIT_POLICY=passive`:
- **Build:** `gcc -O3 -march=native -fopenmp -o echo302 echo302.c -lm`; the same for `fam302.c`.
- **Predictions (no λ):** `./echo302 predict f X1 X2` for the windows listed in `predict302.txt` (minutes; up to 6 GB).
- **Family:** `./fam302 100000000 > fam302_1e8.txt` (40 s).
- **Measurements:** `./echo302 measure f X1 X2` (`measure302.txt`; about 15 min in total).
- **Grading:** `python3 grade302.py > grade302_out.txt`.
- **Post hoc:** `./echo302 predict f 2 1000000001` and `... 1000000001 3000000001` for f = 0, 1 (`posthoc_predict302.txt`), then `python3 posthoc302.py > posthoc302_out.txt` (reads exp 301's committed outputs).
