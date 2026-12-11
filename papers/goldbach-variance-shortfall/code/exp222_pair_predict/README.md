# Experiment 222: at a new height ($N\in[4\cdot10^6,4.4\cdot10^6)$), prime pairs alone predict $D_4$'s shape over $d$ (correlation 0.992, agreement within 0.0002 for $d\le0.01N$). The registered test narrowly fails (21 of 24 cells within 0.003; 22 needed): a positive leftover of about half of $B$ remains at large $d$, within the $N$-block noise in every bin, and of the same sign as at $10^6$

Run November 6, 2026. Part of the computations behind the paper in the parent folder (see `../../README.md`).

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

```bash
cd code/exp222_pair_predict
python3 pair222.py 1e6 100 explore1e6        # exploration, ~2 min
python3 pair222.py 4e6 200                   # registered prediction, ~10 min
python3 run222.py 4e6 4                      # full count, ~2.5 h on 4 cores; checkpoints run222_4000000_ckpt.npz and resumes
python3 grade222.py; python3 post222.py      # seconds
```

All data written is under 0.3 MB and committed.
