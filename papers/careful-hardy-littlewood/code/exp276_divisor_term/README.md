# Experiment 276: #{n ≤ N : p | ⌊n^{3/2}⌋} = N/p + C_p N^{3/4} + …, and C_p is the stationary-phase main term of the van der Corput B-process. Window formula, stationary-phase series and exact counts agree to about 1% (p = 2, 3, 5, 7, 11, 13)

Run November 13, 2026. Part of the computations behind the paper in the parent folder (see `../../README.md`).

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

From `code/exp276_divisor_term/`:
- `gcc -O3 -o count276 count276.c -lm; ./count276 1000000 10000000 100000000 1000000000`: 25 s.
- `gcc -O3 -fopenmp -o kp276 kp276.c -lm; ./kp276 p QMAX KMAX`: seconds to minutes.
- `gcc -O3 -o sp276 sp276.c -lm; ./sp276 p 600`: about 1 min.
