# Experiment 370: Thue–Morse along dilations. Thue–Morse is not blind to multiplication. For 450 of the 500 odd a up to 1001, the correlation E[t(n)t(an)] decays more slowly than a coin would, often much more slowly: a = 13 like N^{−0.23}, a = 11 like N^{−0.35}. A small carry automaton gives the exact value and decay rate for every a, and it explains the 16σ anomaly at a = 11 seen in exp 369. The mirror of λ (blind to addition) is broken: binary carries let Thue–Morse see most odd dilations

Run November 25, 2026. Part of the computations behind the paper in the parent folder (see `../../README.md`).

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

From `code/exp370_tm_dilations/`:
- `./run370.sh` runs check (odd a ≤ 101), theory (odd a ≤ 1001) and fresh (N = 10⁹; a = 3, 11, 25).
- `python3 grade370.py > grade370_out.txt`.
- `python3 posthoc370.py > posthoc370_out.txt` (exact-sum exponent fits).

Pure Python and numpy, under two hours on one core. No large data.
