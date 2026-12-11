# Experiment 279: the zero rule, corrected and proved at the level of the series. For c = 1 + 1/b, the secondary divisibility constant C_p vanishes when p | b+1 *and* gcd(b+1, p−1) = 1, because then x ↦ x^{b+1} permutes the residues mod p and every term of the stationary-phase series is zero. Exp 278's "iff p | b+1" was wrong (6/5: C_3 ≈ −0.057)

Run November 13, 2026. Part of the computations behind the paper in the parent folder (see `../../README.md`).

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

From the repository root:
- `make -C lib primelab/dualsp primelab/dualcount` and `make -C lib test`.
- `lib/primelab/dualsp 5 p 512` for p ∈ {2, 3, 5, 7, 11, 13}, which gives `sp279_b5.txt` (seconds).

From `code/exp279_zero_rule/`:
- `python3 grid279.py > grid279_out.txt` (4 s).
- `../../lib/primelab/dualcount 6 5 100000 1000000 10000000 100000000 1000000000 3000000000 10000000000`, with the provenance line first (about 2 h on 4 cores).
- `python3 grade279.py`.
