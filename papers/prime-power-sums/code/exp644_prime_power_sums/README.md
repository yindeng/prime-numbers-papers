# Experiment 644: sums of pᵏ over primes against li(x^{k+1}): bias, sign changes and zeta-zero waves

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

```
cd code/exp644_prime_power_sums
gcc -O3 -march=native -fopenmp -o pk644 pk644.c -lquadmath -lm
python3 zeros644.py 3000 zeros644.txt                         # ~25 min (mpmath)
./pk644 100000000000 > out644.txt                             # 88 s on 4 cores
python3 model644.py zeros644.txt out644.txt 3000 1e9          # grade (P1-P3) and densities
```
