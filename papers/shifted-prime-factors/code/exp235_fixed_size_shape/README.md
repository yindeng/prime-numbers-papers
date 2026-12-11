# Experiment 235: the shape of the law of $\Omega(p+2)$ at a fixed size of $p$

Run November 9, 2026. Part of the computations behind the paper in the parent folder (see `../../README.md`).

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)


```bash
make -C lib primelab/shiftomega
cd code/exp235_fixed_size_shape
python3 theory235.py > theory235.txt                                     # seconds
for h in 12 14 16 18; do                                                  # 21-60 s each, 4 cores
  ../../lib/primelab/shiftomega model $((10**h + 2*10**9)) $((10**h)) > model235_h$h.txt
  ../../lib/primelab/shiftomega data  $((10**h + 2*10**9)) $((10**h)) > data235_h$h.txt
done
python3 values235.py data > out235.txt; python3 grade235.py > grade235.txt; python3 plot235.py
```

(For $h=18$, the shell arithmetic fits in 64 bits.) All outputs are small and committed.
