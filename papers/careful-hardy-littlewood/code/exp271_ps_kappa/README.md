# Experiment 271: the N^{3/4} law for the prime deficit in ⌊n^{3/2}⌋. The forced-composite count is (2/3)√(8/3)·N^{3/4} (proved; checked to 5 digits); the averaged local factors give κ = −1.8710; fresh primes to 10¹⁰ fit the exact-residue model to 0.002%, and the κ-law is 4.5% short in magnitude

Run November 13, 2026. Part of the computations behind the paper in the parent folder (see `../../README.md`).

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

From `code/exp271_ps_kappa/`:
- `python3 kappa271.py 4000000`: about 25 min.
- `gcc -O2 -o lemma271 lemma271.c -lm; ./lemma271 1000000 100000000 1000000000 4000000000`: about 15 min.
- `gcc -O3 -march=native -fopenmp -o models271 models271.c -lquadmath -lm; ./models271 3/2 4000000000 10000000000 100000000 1 > run271_fresh.txt`: about 30 min on 4 cores.
- `PYTHONPATH=../../lib python3 analyze271.py`: primelab the recorded commit.
