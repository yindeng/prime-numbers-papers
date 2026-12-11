# Experiment 236: how often $p+2$ has a large prime factor

Run November 9, 2026. Part of the computations behind the paper in the parent folder (see `../../README.md`).

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

```bash
make -C lib primelab/shiftomega
cd code/exp236_large_factor
for h in 12 14 16 18; do                                  # 33-84 s each, 4 cores
  ../../lib/primelab/shiftomega model+lpf $((10**h + 2*10**9)) $((10**h)) > model236_h$h.txt
  ../../lib/primelab/shiftomega data+lpf  $((10**h + 2*10**9)) $((10**h)) > data236_h$h.txt
done
python3 ana236.py data > out236.txt; python3 grade236.py > grade236.txt; python3 plot236.py
```

All outputs are small and committed.
