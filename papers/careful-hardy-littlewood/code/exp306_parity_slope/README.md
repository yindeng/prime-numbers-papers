# Experiment 306: the slope of the parity zero. At z = −1 the two-dial correlation vanishes for every conditioning, but its slope does not: the factor-weighted neighbour parity Σλ(n+h)Ω(n+h), split by Ω(n), follows exp 124's law in all 48 cells and remembers Ω(n) (memoryless slope rejected, χ² 1930). The factor-count polynomial Σ N_k(x) z^k has exactly two zeros in |z| ≤ 1.5, at −1/π(x) and at −1 + L(x)/Σλ(n)Ω(n), a fugacity zero that enters the unit disc whenever L(x) > 0, i.e. at the 305,426 values of x (in 136 separate stretches) of Pólya's counterexample range. Literature: Julia's primon gas already has the fugacity; the zeros were not found studied

Run November 15, 2026. Part of the computations behind the paper in the parent folder (see `../../README.md`).

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

From `code/exp306_parity_slope/`, with `OMP_WAIT_POLICY=passive`:
- **Theory (no data):** `python3 theory306.py` (about 15 min) → `theory306.txt`.
- **Windows:** `../../lib/primelab/omegajoint X 1000000000 10 1,2,3,6` for X = 2·10¹², 2·10¹⁴ (about 15 s each) → `joint306_X.txt` with a provenance first line.
- **Grading:** `python3 grade306.py > grade306_out.txt` (reads exp 305's `hist305_out.txt` for part C; minutes for the 60-digit roots).
- **Post hoc:** `gcc -O3 -march=native -fopenmp -o scan306 scan306.c -lm; ./scan306 900000000 910000000 > scan306_out.txt` (about 10 s; every x in the range); and `gcc -O3 -march=native -fopenmp -o polya306 polya306.c -lm`, then `./polya306 X` for the five X in `polya306_out.txt` (seconds each), then `python3 zeros306.py > polya306_zeros.txt`.
