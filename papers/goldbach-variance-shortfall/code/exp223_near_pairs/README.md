# Experiment 223: the centred Goldbach shortfall is Hardy–Littlewood's 4-point crossed-link term, partly cancelled because HL's pair means give a negative variance for the prime count of (N/2, N). With the near window's pair term added, the 2-point errors account for D4 at a fresh height (registered; all three checks pass), with a remainder consistent with noise at five heights

Run November 6, 2026. Part of the computations behind the paper in the parent folder (see `../../README.md`).

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

```bash
cd code/exp223_near_pairs
for n in 5e5 1e6 2e6 3e6 4e6; do python3 terms223.py $n 10; done   # 4-56 min each (5e5 ... 4e6)
python3 terms223.py 1e6 40 1e6s40                                   # slicing check, 39 min
python3 pred223.py                                                  # registered prediction table
python3 run223.py 3e6 4                                             # full 4-point count, 74 min on 4 cores; checkpoints
python3 grade223.py; python3 ana223.py 5e5 1e6 2e6 3e6 4e6 --save; python3 pool223.py
for n in 5e5 1e6 2e6 3e6 4e6; do python3 win223.py $n | tail -5; done > win223_out.txt
```

The measured counts at 5e5–2e6 are read from `../exp220_gap_groups/run220_*.npz` and at 4e6 from `../exp222_pair_predict/run222_4000000.npz`. All files written are under 0.4 MB and committed.
