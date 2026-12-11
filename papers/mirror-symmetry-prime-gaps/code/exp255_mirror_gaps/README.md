# Experiment 255: the mirror symmetry of consecutive primes holds for gap lengths. The mean gap after primes ≡ a equals the mean gap before primes ≡ −a to 10⁻⁵ relative at 10¹², although forward gaps differ by class by up to 3

Run November 11, 2026. Part of the computations behind the paper in the parent folder (see `../../README.md`).

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

```bash
cd code/exp255_mirror_gaps
python3 run255.py tables255.txt 4 1e6 1e7 1e8 1e9 1e10 3e10 1e11 3e11 1e12   # 10.5 min, 4 threads, ~0.2 GB
python3 grade255.py tables255.txt > grade255_out.txt
python3 ana255.py tables255.txt 1e10                                          # summary per (x, q)
```
