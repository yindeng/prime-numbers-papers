# Experiment 280: p + 2·round(5 sin p) is prime as often as Hardy–Littlewood predicts (to 10¹⁰: +0.007%, z = +0.4), although the wave is strongly tied to p mod 71 and p mod 5 below 10⁹ through 2π ≈ 710/113. The correlation fades exactly as the drift of that approximation predicts, and it is too weak to move the prime count

Run November 13, 2026. Part of the computations behind the paper in the parent folder (see `../../README.md`).

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

From `code/exp280_wave_shift/`:
- `gcc -O3 -march=native -fopenmp -o wave280 wave280.c -lm`.
- `./wave280 10000000000 0 > design280_1e10.txt` (design, no primality test of p + w; 1.4 min on 4 cores).
- `./wave280 10000000000 1 > count280_1e10.txt` (counts; 1.4 min).
- `python3 grade280.py`.
