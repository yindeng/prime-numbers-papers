# Experiment 301: hunting admissibility counterexamples for the parity principle. Hidden multiplicative links break it at the √N scale but never at the o(N) scale: rev(n) has an exact link on palindromes (predicted exactly, +4.4σ, removed by the correction), Beatty maps ⌊nα⌋ are exactly multiplicative on a 1/d share of n (inflating fluctuations about 2×), and n + rev(n) fails the remainder condition outright

Run November 15, 2026. Part of the computations behind the paper in the parent folder (see `../../README.md`).

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

From `code/exp301_admissibility/`:
- **Build:** `gcc -O3 -march=native -fopenmp -o hunt301 hunt301.c -lm`; the same for `fresh301.c`.
- **Registered run:** `OMP_WAIT_POLICY=passive ./hunt301 1000000000 3200000000 > hunt301_1e9.txt` (2 min on 4 cores, 3.2 GB; the first line is the provenance commit). Grading: `python3 grade301.py > grade301_out.txt`.
- **Post hoc:**
  - `./fresh301 1000000000 3000000000 9500000000 > fresh301_out.txt` (1.5 min, 9.5 GB);
  - `python3 mech301.py > mech301_out.txt`;
  - `python3 posthoc301.py > posthoc301_out.txt`.
