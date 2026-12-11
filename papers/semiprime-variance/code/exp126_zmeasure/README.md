# Experiment 126: The Hardy–Littlewood route reproduces the z-measure below the square-root barrier — size-complete one-swap variance = Thoma one-point law, to 15 digits

Run October 28, 2026. Part of the computations behind the paper in the parent folder (see `../../README.md`).

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

```bash
cd code/exp126_zmeasure
gcc -O2 -o zmeas126 zmeas126.c -lm
for n in 40 60 80 100; do for z in 0.5 0.75 1.25 2; do ./zmeas126 $z $n > lam/lam_z${z}_n${n}.txt; done; done   # n=100: ~3 min each
python3 compare126.py lam          # extrapolated F_z against V* and the plain curve -> compare126_out.txt
python3 plain126.py                # plain singular-series constants -> plain126_out.txt (~4 min)
python3 hlstar126.py 0.75 1.25     # V*(theta)
python3 olshcheck126.py > olsh126_out.txt   # V* against Olshanski's exact one-point law (a few minutes)
```
The enumeration outputs are committed in `lam/` (116 kB). Runs quote primelab the recorded commit; `lib/` was not changed.
