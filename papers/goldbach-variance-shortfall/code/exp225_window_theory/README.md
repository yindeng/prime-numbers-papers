# Experiment 225: the long-range part of the Goldbach shortfall in closed form. HL's implied variance of the far window's prime count is (log(2/π) − γ)·N/2; the true one comes from the zeta zeros; their gap, over a diagonal ≈ 2(ln²N − 2 ln N + 2 − π²/6), gives D4's steady part with no counting, fading like 1/ln²N

Run November 6, 2026. Part of the computations behind the paper in the parent folder (see `../../README.md`).

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

```bash
cd code/exp225_window_theory
python3 zeros225.py                      # zeros vs primes, long-run mean e; ~1 min
python3 pred225.py                       # exact vs closed HL piece, Sbar, diagonal, at 5e5..4e6; ~2 min
python3 pred225.py 10000000 30000000 100000000   # ~5 min
python3 compare225.py                    # against exp 223 (reads its npz and exps 220/222/223 counts); ~1 min
```
