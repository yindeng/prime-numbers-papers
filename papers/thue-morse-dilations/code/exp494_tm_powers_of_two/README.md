# Experiment 494: Thue–Morse along the dilations a = 2^k ± 1. Each block of k bits gains a factor of about 2^1.52 by k = 16 (not yet 3 = 2^1.585), but the gain is still rising like 1/k, and a post-hoc fit extrapolates to 1.58 ≈ log₂ 3

Run November 30, 2026. Part of the computations behind the paper in the parent folder (see `../../README.md`).

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

```
cd code/exp494_tm_powers_of_two
python3 rate494.py 3 16 > rate494_out.txt     # 6.5 s
python3 grade494.py > grade494_out.txt
python3 stab494.py > stab494_out.txt          # 1 min 40 s, post hoc
```
