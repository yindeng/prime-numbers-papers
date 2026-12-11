# Experiment 737: a class-number congruence mod 5 confines vanishing in 11a twists

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

```
cd code/exp737_11a_mod5_cap
./run737.sh WORKDIR                  # 61 min on 4 cores; WORKDIR receives ap11.txt (1.1e7 primes) and h737, not committed
python3 grade737.py > grade737.txt   # also writes cond737.txt; runs rmt732.py (about 2 min)
./posthoc737.sh WORKDIR > posthoc737.txt
```
`run737.sh` writes four `part737_*.txt` files and concatenates them into `out737.txt`; only `out737.txt` is kept.
