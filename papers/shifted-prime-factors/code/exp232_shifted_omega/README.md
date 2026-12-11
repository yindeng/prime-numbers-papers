# Experiment 232: the law of $\Omega(p+2)$ over primes

Run November 8, 2026. Part of the computations behind the paper in the parent folder (see `../../README.md`).

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)


```bash
cd code/exp232_shifted_omega
gcc -O2 -fopenmp -o cnt232 cnt232.c -lm
python3 check232.py 300000                                   # brute-force check, ~10 s
python3 theory232.py theory232.json                          # ~5 min, 4 cores (pip: mpmath)
./cnt232 model 100000000,1000000000,10000000000,100000000000 > model232.txt   # 21 min, 4 cores
./cnt232 data  100000000,1000000000,10000000000,100000000000 > data232.txt    # 17 min, 4 cores
python3 values232.py model232.txt theory232.json data232.txt > out232.txt
```

All outputs are small and committed.
