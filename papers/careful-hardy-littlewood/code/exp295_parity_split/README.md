# Experiment 295: how Pólya's drift splits by the factor count of the neighbour. To 10¹¹ the total Σ λ(n+1) keeps the drift (−0.70√x) and is far more tightly controlled than a coin walk, yet the parts split by Ω(n) are ordinary coin-like walks. Only the neighbours of primes and semiprimes are consistently negative, and about a third of the prime bias comes from square classes such as p = 2m² − 1

Run November 14, 2026. Part of the computations behind the paper in the parent folder (see `../../README.md`).

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

From `code/exp295_parity_split/`:
- **Build:** `gcc -O3 -march=native -fopenmp -o count295 count295.c -lm`; `gcc -O3 -o sqclass295 sqclass295.c -lm`.
- **Registered run:** `./count295 100000000000 40 > count295_1e11.txt` (24 min on 4 cores; first line is the provenance commit); `./sqclass295 100000000000 40 100 > sqclass295_1e11.txt` (1 s).
- **Grading:** `python3 grade295.py > grade295_out.txt`. Post hoc: `python3 posthoc295.py > posthoc295_out.txt`.
- **Development (before registration):** `dev295.c` (`dev295_1e9.txt`) and `sqclass295 1000000000 40 100` (`sqclass295_dev_1e9.txt`).
