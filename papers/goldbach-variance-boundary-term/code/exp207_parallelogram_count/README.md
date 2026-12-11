# Experiment 207: Prime parallelograms in Goldbach's shortfall region. Raw counts fit Hardy–Littlewood's 4-point law to 3·10⁻⁴, far too coarse to see the deficit (4·10⁻⁶ of the count). In the centred count, HL's own 4-point structure at the actual crossed link accounts for the whole shortfall against exp 173's bookkeeping, with 30–50% to spare (registered "mixed" at z = 13, "bookkeeping" at z = 7)

Run November 3, 2026. Part of the computations behind the paper in the parent folder (see `../../README.md`).

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

```bash
cd code/exp207_parallelogram_count
python3 check207.py          # check207_out.txt (~30 min; per-N direct sums on [1e5, 1.2e5))
python3 fastref207.py        # fastref207_out.txt (~1 min)
for z in 7 13 31 100; do python3 run207.py exz$z 250000 500000 $z 0 1 0.05 2072 2; done   # exploration (~15 min each)
python3 run207.py reg13 1000000 2000000 13 0 1 0.05 2073 4 20    # R1, 42 min
python3 run207.py reg7  1000000 2000000 7  0 1 0.05 2074 4 20    # R2, 50 min
python3 run207.py regS  1000000 2000000 13 1 1 0.02 2075 4 20    # R3, 58 min
python3 grade207.py reg13 run207_reg13.npz; python3 grade207.py reg7 run207_reg7.npz; python3 grade207.py regS run207_regS.npz
python3 grade207_p.py        # grade207_p_out.txt
```
The `run207_*.npz` files (0.5 MB each, block sums) and logs are committed. Nothing large is produced.
