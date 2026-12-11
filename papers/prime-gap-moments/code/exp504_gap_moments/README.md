# Experiment 504: Secondary terms for all moments of prime gaps

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

```
make -C lib                                      # builds hlsums and gapcov
cd code/exp504_gap_moments; export PYTHONPATH=../../lib
python3 limit504.py > limit504_out.txt                                         # seconds
python3 model504.py 21.108 23.411 25.506 27.651 29.936 32.237 34.538 36.841 39.144 41.447 > model504_out.txt   # ~5 min
python3 model504.py 37.535 39.838 42.141 > model504_fresh_out.txt              # ~3 min
for a in "1e9 1e9" "1e10 1e10" "1e11 4e10" "1e12 4e10" "1e13 4e10" "1e14 4e10" "1e15 4e10"; do set -- $a; python3 census504.py $1 $2 | tail -1; done > devcensus504_out.txt   # ~15 min on 4 cores
for k in 16 17 18; do python3 census504.py 2e$k 1e11 > census504_2e${k}_out.txt; done                                 # ~6-8 min each
python3 grade504.py > grade504_out.txt
```
Runs print `provenance_line()`: primelab commit `e9654ef8` (model and development census) and the merge commit `8949158a` for the fresh census (lib unchanged between them).
