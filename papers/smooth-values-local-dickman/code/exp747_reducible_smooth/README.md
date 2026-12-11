# Experiment 747: smooth values of the reducible quadratic n² − 1 = (n − 1)(n + 1)

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

```
cd code/exp747_reducible_smooth
mkdir -p /tmp/w747
./model747.sh /tmp/w747     # model at two grid steps (a=1.0, grid 0.0025 needs ~2 GB; run solo if memory is tight)
./run747.sh /tmp/w747       # counts, 8 s
python3 grade747.py > grade747.txt
```
