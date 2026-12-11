# Experiment 278: the secondary divisibility term C_p N^{c/2} appears for ⌊n^{c}⌋ exactly when c = 1 + 1/b. For 4/3 the six constants predicted by stationary phase match the counts to within 0.009 at 10⁹; for 5/4 the signs and the zero match but the sizes run about 30% high; 5/3, 7/4 and √2 show no such term. P3 and P4 pass; P1 and P2 fail on tolerances that were tighter than the wobble

Run November 13, 2026. Part of the computations behind the paper in the parent folder (see `../../README.md`).

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

From `code/exp278_dual_exponent/`:
- `gcc -O3 -o sp278 sp278.c -lm`; `./sp278 b p H` for b = 2, 3 (H = 16384) and b = 4 (H = 4096), with p ∈ {2, 3, 5, 7, 11, 13}. About 10 min in total; the output is `sp278_out.txt`.
- `python3 extrap278.py sp278_out.txt`.
- `gcc -O3 -march=native -fopenmp -o count278 count278.c -lquadmath -lgmp -lm`.
- `./count278 A B 100000 1000000 10000000 100000000 1000000000`, writing `count278_A_B.txt`, for (A, B) = (4,3), (5,4), (5,3), (7,4), (0,1) [= √2] and (3,2). About 12 min each on 4 cores.
- `python3 grade278.py`.
