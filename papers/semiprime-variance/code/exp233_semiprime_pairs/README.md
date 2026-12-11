# Experiment 233: semiprime pairs n, n+h, from the two-dial singular series

Run November 8, 2026. Part of the computations behind the paper in the parent folder (see `../../README.md`).

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)


```bash
cd code/exp233_semiprime_pairs
python3 pred233.py pred233.json                     # ~5 min (24x24 dial grid, h = 1..30)
gcc -O2 -fopenmp -o cnt233 cnt233.c -lm
./cnt233 1000000000 200000000 > D/h9.txt; ./cnt233 100000000000 1000000000 > D/h11.txt
./cnt233 10000000000000 1000000000 > D/h13.txt; ./cnt233 1000000000000000 1000000000 > D/h15.txt   # 34 s, 4 cores
python3 ana233.py D > out233.txt
```
