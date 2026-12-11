# Experiment 703: spt(n) mod ℓ also has forced zeros from the ℓ-class field, in the square class too

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

All in `code/exp703_spt_classfield/`. `gcc -O3 -march=native -fopenmp -o spt703 spt703.c`, the same for
`posthoc703.c`.

- `python3 check703.py > check703.txt`.
- D = exp 701's `./pc701 6000000 8000000 dump` (23 min). `./spt703 8000000 B` (88 s), then
  `python3 cls703.py D B 6000000 8000000 > out703.txt` (33 s) and `python3 grade703.py out703.txt > grade703.txt`.
- Post hoc: D' = exp 699's `./pc699 200000 2000000 dump` (8 min). `./posthoc703 2000000 B'`, then
  `python3 posthoc703.py D' B' 200000 2000000 17,19,23,29 | grep -v "l^2\|l!|h" > posthoc703.txt`.
