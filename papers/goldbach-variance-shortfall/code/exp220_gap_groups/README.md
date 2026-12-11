# Experiment 220: gap-group errors overstate and $N$-block errors understate the noise of per-$d$-bin $D_4$. Cross-height scatter, a lower bound because the heights share gaps and near pairs, puts the real error at no less than 4–9× $N$-block in mid-range bins. Exp 218's $d$-signature stays not established (lobe at most 1.6 se)

Run November 5, 2026. Part of the computations behind the paper in the parent folder (see `../../README.md`).

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

```bash
cd code/exp220_gap_groups
python3 run220.py 1e5 13 4 explore1e5                      # exploration, 8 s
for n in 5e5 1e6 2e6; do python3 run220.py $n 13 4; done   # registered, ~42 min
python3 grade220.py; python3 verdict220.py
```
