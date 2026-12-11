# Experiment 269: a fixed, natural, non-polynomial pattern on which the Hardy–Littlewood heuristic fails at reasonable heights. Primes in ⌊n^{3/2}⌋ fall 0.74% short of the heuristic for n ≤ 10⁹ (1.3% below 10⁸; −24σ with a separate noise estimate), because of hidden algebraic composites at n = m² + j

Run November 12, 2026. Part of the computations behind the paper in the parent folder (see `../../README.md`).

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

From `code/exp269_ps_sequences/`:
- `gcc -O2 -o design269 design269.c -lm; ./design269 3 2 100000000` gives the design numbers.
- `gcc -O3 -march=native -fopenmp -o run269 run269.c -lquadmath -lm`, then for c in 3/2, 4/3, sqrt2, pi2: `./run269 $c 1000000000 10000000 > run269_<c>.txt`. About 4 min each on 4 cores.
- `PYTHONPATH=../../lib python3 analyze269.py` writes `analyze269_out.txt`.
