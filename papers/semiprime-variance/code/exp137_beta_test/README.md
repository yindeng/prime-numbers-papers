# Experiment 137: Registered test of the finite-x one-swap rule — long windows pass; short windows expose an offset (aliasing) effect in the measurement, not in the rule

Run October 28, 2026. Part of the computations behind the paper in the parent folder (see `../../README.md`).

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

```bash
make -C lib                                    # winsum, oneswap
cd code/exp137_beta_test
python3 run137.py predict > pred137_values.txt    # λ (lambda137.json, ~6 min) and line sums (S137_cache.json, ~40 min on 4 cores)
for e in 10 12 14 16; do ../../lib/primelab/winsum $((10**e)) 2000000000 <Y_0.15>,<Y_0.35> <dir>/h$e; done   # ~40 s each; Y in pred137.txt
python3 run137.py grade <dir> > out137.txt
python3 offsets137.py 10 32 200000000 <scratch> > offsets137_out.txt   # likewise 12 63, 14 126 (appended), 16 251 (_out16), 9 63 8000000 (_out9)
```
Window sums (about 2 GB) are not committed; `runinfo/` keeps the totals and timings. Runs quote primelab commits 8fdf3bc (predictions) and 1771c4d (grading, offsets).
