# Experiment 300: the parity principle with several conditions. Knowing the factor counts of two or three neighbours moves the next number's count from 2.7 to 7.2 on average, yet leaves its parity a fair coin (63, 64 and 426 cells at noise level, to 10⁹)

Run November 15, 2026. Part of the computations behind the paper in the parent folder (see `../../README.md`).

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

From `code/exp300_multi_condition/`:
- **Build:** `gcc -O3 -march=native -fopenmp -o multi300 multi300.c -lm`.
- **Run:** `OMP_WAIT_POLICY=passive ./multi300 1000000000 > multi300_1e9.txt` (12 s; the first line is the provenance commit).
- **Grading:** `python3 grade300.py > grade300_out.txt`.
