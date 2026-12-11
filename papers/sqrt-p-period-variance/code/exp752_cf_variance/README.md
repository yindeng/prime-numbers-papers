# Experiment 752: the √p period variance is set by the cycle count, not smoothly by coverage

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

From `lib/` built (`make`), in `code/exp752_cf_variance/`:
- `../../lib/primelab/cfperiod 1000000 1400000 1 > out752_1e6.txt` (and 10⁷ step 1, 10⁸ step 10).
- `python3 grade752.py out752_1e6.txt out752_1e7.txt out752_1e8.txt > grade752.txt` (P1–P4).
- Post-hoc (genuine cycle count): `cc -O3 -o cyc752 cyc752.c -lm`, then
  `./cyc752 1000000 1400000 1 > cyc752_1e6.txt` (and 10⁷ step 1, 10⁸ step 10), then
  `python3 cyccheck752.py cyc752_1e6.txt cyc752_1e7.txt cyc752_1e8.txt > cyccheck752.txt`.
