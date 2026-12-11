# Experiment 229: the semiprime short-window variance law from the $z^\Omega$ dial

Run November 8, 2026. Part of the computations behind the paper in the parent folder (see `../../README.md`).

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)


```bash
cd code/exp229_semiprime_variance
gcc -O2 -fopenmp -o ext229t ext229t.c -lm; gcc -O2 -fopenmp -o cnt229 cnt229.c -lm
python3 lam229.py 24 1.0 dials24.txt            # ~3 min (committed)
python3 run229.py A predA.json; python3 run229.py B predB.json   # ~1 min
python3 values229.py > pred229_values.txt
