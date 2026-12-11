# Experiment 237: the second-order constant $K_a$ for large prime factors of $p+a$

Run November 9, 2026. Part of the computations behind the paper in the parent folder (see `../../README.md`).

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

```bash
make -C lib primelab/shiftlaw
cd code/exp237_shift_constant
for h in 12 15 18; do for a in -1 1 2 4 6 30 210; do   # 1-3 min each, 4 cores
  ../../lib/primelab/shiftlaw model+lpf $a $((10**h + 2*10**9)) $((10**h)) > model237_h${h}_a${a}.txt
  ../../lib/primelab/shiftlaw data+lpf  $a $((10**h + 2*10**9)) $((10**h)) > data237_h${h}_a${a}.txt
done; done
python3 ana237.py data > out237.txt; python3 grade237.py > grade237.txt; python3 plot237.py
```

All outputs are small and committed.
