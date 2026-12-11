# Experiment 502: the dimension-losing values of a stop at 195. Up to 2001, only 51, 69, 81, 105 and 195 (besides 2^k ± 1) make the Thue–Morse dilation automaton lose a dimension, and in each case the cause is a second fixed vector

Run November 30, 2026. Part of the computations behind the paper in the parent folder (see `../../README.md`).

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

```
cd code/exp502_tm_defect
python3 def502.py 3 2001 > def502_out.txt    # 11 min
python3 grade502.py > grade502_out.txt
```
