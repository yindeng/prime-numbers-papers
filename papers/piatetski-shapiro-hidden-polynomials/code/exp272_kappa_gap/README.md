# Experiment 272: the 4.5% gap in κ comes from secondary stretches around n ≈ (m ± ⅓)² and (m ± ½)². There the leftover r is tied to m's prime factors, which the κ derivation assumed it was not. Adding them gives κ ≈ −1.937 ± 0.02, against the −1.95 the data need

Run November 13, 2026. Part of the computations behind the paper in the parent folder (see `../../README.md`).

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

From `code/exp272_kappa_gap/` (gcc with OpenMP; each run takes seconds to a few minutes):
- `./diag272 M0 K` per class and r, then `python3 analyze272.py diag272_*.txt`.
- `./diag272t M0 K 2000` binned by t/m, then `python3 windows272.py diag272t_*.txt`.
- `./diag272m M0 K` per stretch, then the summary in `perstretch272_out.txt`.
- `python3 mech272.py`.

Samples: m ∈ [3·10⁴, 7·10⁴), [10⁵, 1.2·10⁵), [3·10⁵, 3.08·10⁵) (`diag272m`); similar ranges for the others.
