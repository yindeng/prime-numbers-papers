# Experiment 745: smooth values of the cubics n³ + 2 and n³ − 3n + 1 follow Dickman's law with exact local densities

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

```
make -C lib primelab/wdickman                       # from the repository root
cd code/exp745_smooth_cubic
python3 const745.py                                 # constants (seconds)
./model745.sh > model745.txt                        # model values (about 1.5 min on 4 cores)
mkdir -p /tmp/w745 && ./run745.sh /tmp/w745         # sieve, about 2 min, 320 MB
python3 grade745.py > grade745.txt
```
