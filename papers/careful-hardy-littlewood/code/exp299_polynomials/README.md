# Experiment 299: the parity principle for polynomials. λ(f(n)) is a fair coin, independent of λ(n) and of Ω(n), for ten admissible polynomials to 10⁷. The three algebraic exceptions (n³, n(n+1)², 2n²) come out exactly as the exception clause predicts, and Euler's n² − n + 41, whose values avoid all primes below 41, is not special

Run November 15, 2026. Part of the computations behind the paper in the parent folder (see `../../README.md`).

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

From `code/exp299_polynomials/`:
- **Build:** `gcc -O3 -march=native -fopenmp -o poly299 poly299.c -lm`.
- **Run:** `OMP_WAIT_POLICY=passive ./poly299 10000000 2000000 > poly299_1e7.txt` (2.3 min on 4 cores; the first line is the provenance commit).
- **Grading:** `python3 grade299.py > grade299_out.txt`.
