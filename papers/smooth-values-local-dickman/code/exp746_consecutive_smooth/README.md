# Experiment 746: consecutive smooth numbers n, n + 1: the finite-size correlation from exact joint local densities

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

```
cd code/exp746_consecutive_smooth
mkdir -p /tmp/w746
./model746.sh /tmp/w746     # model at two grid steps, about 40 min on 4 cores, 1.2 GB
./run746.sh /tmp/w746       # counts, 6 s
python3 grade746.py > grade746.txt
```
