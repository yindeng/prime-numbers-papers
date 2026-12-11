# Experiment 129: The one-swap curve *is* the z-measure's one-point law — a term-by-term proof, and the extension to complex dials

Run October 28, 2026. Part of the computations behind the paper in the parent folder (see `../../README.md`).

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

```bash
cd code/exp129_one_swap_identity
python3 sym129.py > sym129_out.txt                       # P1, 9 s
python3 p2_129.py > p2_129_out.txt                       # P2, 3 min
gcc -O2 -o zmeas129 zmeas129.c -lm
for n in 40 60 80 100; do for zz in "0.5 0.5" "0 1" "0.75 0.25" "1 0.5"; do set -- $zz; ./zmeas129 $1 $2 $n > lam/lam_${1}_${2}_n${n}.txt; done; done   # ~3 min each at n = 100
python3 p3_129.py lam > p3_129_out.txt                   # P3, P4
```
The enumeration outputs are committed in `lam/`. Runs quote primelab the recorded commit; `lib/` was not changed.
