# Experiment 683: why the period of √p fluctuates with variance σ²ℓ: a mixture by coverage of the reduced forms

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

All in `code/exp683_cf_coverage/`. Build with `gcc -O2 -o cf683 cf683.c -lm`.

- `./cf683 100000000 105000000 10 > out683.txt`: 2 min.
- `python3 ana683.py out683.txt grade > grade683.txt`.
- `./cf683 10000000 100000000 400` regenerates the calibration file (40 s).
- `explore683_halves.c` (exploration; usage `lo hi`) gives the half-period sums.

**Correction after review.** The first committed `cf683.c` counted the period of a prime p = a² + 1 as 2 instead of 1 (the starting state is already terminal), doubling its log ε and D. This changed two rows: `102535877` in `out683.txt` and `57002501` in the calibration file. Both have ℓ < 50, so the graded sample and `grade683.txt` are unchanged (re-run checked). `explore683_halves.c` got the same fix.
