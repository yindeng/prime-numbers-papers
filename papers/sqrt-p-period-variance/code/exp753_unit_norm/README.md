# Experiment 753: the √p period-variance alternation is the fundamental unit's norm

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

From `lib/` built (`make`), in `code/exp753_unit_norm/`:
- `../../lib/primelab/cfperiod 20000000 20500000 1 cyc > blind_2e7.txt` and
  `../../lib/primelab/cfperiod 200000000 205000000 10 cyc > blind_2e8.txt` (prepend `primelab.provenance_line()`).
- `python3 grade753.py blind_2e7.txt blind_2e8.txt > grade753.txt` (P1–P4).
- Calibration tables (exp 752 data): same grader logic on `../exp752_cf_variance/cyc752_1e6/1e7/1e8.txt`.
