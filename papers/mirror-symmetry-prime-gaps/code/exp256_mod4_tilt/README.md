# Experiment 256: exp 255's mod-4 tilt is not real. On fresh primes in (10¹², 10¹³], 1→1 gaps and 3→3 gaps have the same mean length (z = −1.0), and the gap-length mirror holds again

Run November 11, 2026. Part of the computations behind the paper in the parent folder (see `../../README.md`).

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

```
make -C lib primelab/consres
cd code/exp256_mod4_tilt
python3 run256.py tables256.txt 4      # about 2 h 23 min on 4 threads; writes tables256.txt (77 kB)
python3 grade256.py tables256.txt > grade256_out.txt
```
