# Experiment 190: Exp 188's flip rule confirmed on fresh numbers: within a class of equal offsets pairs keep Goldbach's shortfall, between classes they overshoot by the same amount (registered "flip confirmed"; differences overshoot slightly, P6 fails)

Run November 2, 2026. Part of the computations behind the paper in the parent folder (see `../../README.md`).

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

```bash
cd code/exp190_flip_decomposition
python3 check190.py                     # writes check190_out.txt
python3 run190.py explore 600003 3000 sum:0:2:split,sum:6:2:split,sum:30:3:split   # exploration; stopped after the first two arms
python3 grade190.py explore            # grade190_explore_out.txt, run190_explore_blocks.npz
