# Experiment 744: smooth shifted primes p − 1 and p + 1 follow Dickman's law with exact local densities

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

```
make -C lib primelab/wdickman                       # from the repository root
cd code/exp744_smooth_shifted
./model744.sh > model744.txt                        # model values (seconds)
mkdir -p /tmp/w744 && ./run744.sh /tmp/w744         # sieve, about 15 s, 2.6 GB
python3 grade744.py > grade744.txt                  # reads out744.txt and model744.txt from this directory
```
