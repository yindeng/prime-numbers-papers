# Experiment 307: two cutoff dials on parity. Counting only prime factors ≤ y (the sieve's view) gives a genuine main term for every fixed u > 1 and every fixed K > 1 (y = x^{1/u} or x/K); the parity zero appears only once no prime lies in (y, x], born from numbers m·p with p a prime near x (top-end curve confirmed to 3 decimals). Counting only prime factors > y gives Granville–Soundararajan's extremal function ρ₋(u). The two halves' means multiply to 200–2000 times λ's mean: the parity zero lives entirely in their coupling

Run November 15, 2026. Part of the computations behind the paper in the parent folder (see `../../README.md`).

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

From `code/exp307_cutoff_dials/`, with `OMP_WAIT_POLICY=passive`:
- **Theory:** `python3 theory307.py` (seconds).
- **Build:** `gcc -O3 -march=native -fopenmp -o cut307 cut307.c -lm`.
- **Runs:** `./cut307 X > cut307_X.txt` for X = 10⁹, 10¹⁰, 10¹¹ (12 s, 2 min, 20 min on 4 cores), first line `provenance_line()`.
- **Grading:** `python3 grade307.py > grade307_out.txt`.
- **Post hoc:** `python3 posthoc307.py > posthoc307_out.txt`.

Sources:
- Granville–Soundararajan, *The spectrum of multiplicative functions*, Ann. of Math. 2001 (arXiv math/9909190);
- Granville, *The anatomy of integers and permutations* (dms.umontreal.ca/~andrew/PDF/Anatomy.pdf);
- Alladi–Johnson (arXiv 2410.18259), for Alladi's duality identity;
- Tao, "Open question: the parity problem in sieve theory" (blog, 2007).
