# Experiment 282: HL's random model alone, with no look at any real p + 2g, predicts the gap-repeat correction. On a fresh range (10¹⁰, 10¹¹], +1.062% over the triple rule was predicted and +1.080% observed (z = +2.0), while the triple rule misses by 144σ; every gap from 6 to 60 is within 1.7σ, including −2.28% vs −2.26% at g = 36

Run November 13, 2026. Part of the computations behind the paper in the parent folder (see `../../README.md`).

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

From `code/exp282_gap_model/`:
- `gcc -O3 -march=native -fopenmp -o model282 model282.c -lm`; `gcc -O3 -march=native -fopenmp -o count282 count282.c -lm`.
- `./model282 x0 1000000000 1000 > model282_z1000_<c>.txt` with x0 = 10^c − 5·10⁸, for c = 10.125, 10.375, 10.625, 10.875 (about 40 s each). The z-checks are at c = 10.5.
- `./count282 10000000000 100000000000 0 > design282.txt` (4 min on 4 cores); `python3 predict282.py design282.txt`.
- `./count282 10000000000 100000000000 1 > count282.txt` (4 min); `python3 predict282.py count282.txt > grade282_out.txt`.
