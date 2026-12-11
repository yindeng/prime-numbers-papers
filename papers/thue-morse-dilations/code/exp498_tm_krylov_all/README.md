# Experiment 498: the Thue–Morse dilation automaton's start subspace for all odd a ≤ 1001. A mirror symmetry of the carries confines the start state to (a + 3)/2 dimensions, and for 481 of 500 values of a it fills all of them. The tiny subspaces of exp 496 belong to 2^k ± 1 alone, so for every other a the decay rate is a generic spectral radius

Run November 30, 2026. Part of the computations behind the paper in the parent folder (see `../../README.md`).

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

```
cd code/exp498_tm_krylov_all
python3 kry498.py 3 1001 > kry498_out.txt   # 28 min, under 1 GB
python3 grade498.py > grade498_out.txt
```
