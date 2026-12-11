# Experiment 219: fine $d$ bins over narrow $N$ bands show that per-$d$-bin $D_4$ is dominated by fluctuations the $N$-block jackknife does not capture (adjacent bins swing by ±0.03, 6–8× $B$, with stated errors ~0.002), so exp 218's $d$-signature is not established; registered P1 "scales with N" is unreliable, P2 fails

Run November 5, 2026. Part of the computations behind the paper in the parent folder (see `../../README.md`).

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

```bash
cd code/exp219_gap_scaling
for n in 5e5 1e6 2e6; do python3 run219.py $n 13 4; done   # ~40 min
python3 grade219.py
```
