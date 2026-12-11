# Experiment 298: the parity principle holds for linear forms, uniformly in the coefficient. For n ≤ 10⁸, λ(n)λ(dn+h) and λ(dn+h) given Ω(n) are at noise level for all 50 forms (d from 2 to 10⁸, h = 1, 2), with no growth as d increases

Run November 15, 2026. Part of the computations behind the paper in the parent folder (see `../../README.md`).

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

From `code/exp298_linear_forms/`:
- **Build:** `gcc -O3 -march=native -fopenmp -o lin298 lin298.c -lm`.
- **Run:** `OMP_WAIT_POLICY=passive ./lin298 100000000 <pairs> > lin298_1e8.txt`, with the 50 pairs `d:h` listed in `pred298.txt` (54 s on 4 cores; the first line is the provenance commit).
- **Grading:** `python3 grade298.py > grade298_out.txt`.
