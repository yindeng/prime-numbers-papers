# Experiment 310: rotations of the large primes that leave no bias. A smooth twist (f(n) = λ(n)n^{i}) and scattered phases (f(p) = −e^{2πi{p√2}}, average 0) keep square-root cancellation; a symmetric ±1 rotation (average −cos 1, inside the disc) produces the predicted log-power bias. The rule (under a regularity condition on how f(p) approaches its average): after removing n^{it} twists, the log-power bias is governed by the average of f over the large primes and vanishes when that average is a zero of 1/Γ

Run November 16, 2026. Part of the computations behind the paper in the parent folder (see `../../README.md`).

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

From `code/exp310_unbiased_rotations/`, with `OMP_WAIT_POLICY=passive`:
- **Constants (no λ):** `gcc -O3 -march=native -o hconst310 hconst310.c -lm; ./hconst310 1000000000 > hconst310_out.txt` (1 min), then `python3 theory310.py`.
- **Run:** `gcc -O3 -march=native -fopenmp -o run310 run310.c -lm; ./run310 100000000000 > run310_1e11.txt` (47 min; first line `provenance_line()`).
- **Grading:** `python3 grade310.py > grade310_out.txt`.
