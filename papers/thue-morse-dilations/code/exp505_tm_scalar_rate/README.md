# Experiment 505: the Thue–Morse dilation correlation itself, not just the automaton's state, decays at the exact trinomial rate for a = 2^k ± 1

Run November 30, 2026. Part of the computations behind the paper in the parent folder (see `../../README.md`).

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

```
cd code/exp505_tm_scalar_rate
python3 scal505.py > scal505_out.txt   # 6 s
python3 post505.py > post505_out.txt   # post hoc, 2 s
```
