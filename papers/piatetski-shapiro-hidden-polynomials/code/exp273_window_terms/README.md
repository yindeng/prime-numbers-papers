# Experiment 273: the window terms of κ, derived. Near n ≈ (P/q)² with P = qm + j, a_n = (N − R)/(2q³) + k exactly, so the primes of P see a shared small residue, and the special primes {2, 3} ∪ primes(q) are coupled to R for every P. With primes ≤ 100 the terms reproduce exp 272's measurements (q = 3: −0.101 vs −0.099 ± 0.008; ends: +0.037 vs +0.034); with all primes κ ≈ −1.907

Run November 13, 2026. Part of the computations behind the paper in the parent folder (see `../../README.md`).

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

From `code/exp273_window_terms/` (python3; a C helper):
- `python3 wterm273x.py 6 2000 100` and `python3 wterm273x.py 6 2000 0`: about 10–20 min each.
- `python3 wterm273x.py 9 300 0 7`: about 30 min.
- Probes: `python3 probe273{e,g,h}.py 100000 1500` (a few minutes each).
- Sampling: `python3 wterm273mc.py 3 100 20000`.
- Per prime: `gcc -O2 -o wt wterm273g.c -lm; ./wt 3 100 2000`.
