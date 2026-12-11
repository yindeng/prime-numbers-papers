# Experiment 496: the exact decay rate of Thue–Morse along a = 2^k ± 1. The automaton's start state lives in a (k+1)- or (k+2)-dimensional subspace, the rate is the largest root of z^{k+1} − z + 2 (for 2^k + 1) or of z^{k+1} ± (z + 2) (for 2^k − 1), and k × rate → log₂ 3

Run November 30, 2026. Part of the computations behind the paper in the parent folder (see `../../README.md`).

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

```
cd code/exp496_tm_krylov
python3 kry496.py 3 24 > kry496_out.txt     # 12.5 min, about 0.3 GB at k = 24
python3 grade496.py > grade496_out.txt       # needs ../exp494_tm_powers_of_two/stab494_out.txt
python3 asym496.py > asym496_out.txt         # 4 s, post hoc
python3 proof496.py > proof496_out.txt       # about 10 s, post hoc
```
