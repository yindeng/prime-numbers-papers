# Experiment 743: smooth values of n² + 1 and n² + n + 1 follow Dickman's law with exact local densities

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

```
cd code/exp743_smooth_quadratic
./model743.sh WORKDIR > model743.txt     # model predictions, about 5 min on 4 cores
./run743.sh WORKDIR                      # sieves (149 s; about 4.4 GB for the n^2+n+1 range)
python3 grade743.py > grade743.txt
```
