# Experiment 309: a running dial. For f(p) = −e^{iε(p)}, only the rotation at the large primes creates a bias: rotating only primes ≤ 1000 leaves square-root (λ-like) cancellation, while rotating only primes > 1000 gives a log-power bias. Even the "pretentious" schedule ε(p) = 0.5/log p keeps a main term of order x/log³x with the predicted phase, but at 1.6–1.8 times the leading-order size

Run November 16, 2026. Part of the computations behind the paper in the parent folder (see `../../README.md`).

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

From `code/exp309_running_dial/`, with `OMP_WAIT_POLICY=passive`:
- **Constants (no λ):** `gcc -O3 -march=native -o rconst309 rconst309.c -lm; ./rconst309 1000000000 0.5 > rconst309_out.txt` (1 min), then `python3 theory309.py` (40 s).
- **Run:** `gcc -O3 -march=native -fopenmp -o run309 run309.c -lm; ./run309 100000000000 > run309_1e11.txt` (44 min on 4 cores; first line `provenance_line()`).
- **Grading:** `python3 grade309.py > grade309_out.txt`.
