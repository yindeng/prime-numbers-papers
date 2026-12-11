# Experiment 720: spt(n) mod ℓ in the square class = Eisenstein + level-6 forms of weight ℓ + 3 (no weight-2 part)

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

```
cd code/exp720_spt_square_class
./run720.sh BINS_l<=73 BINS_l>=79      # 39 s; writes out720.txt, grade720.txt
python3 explore720_rank.py 11,17,...,73 BINS      # exploration, n <= 3e6
python3 explore720_match.py 29,31,37,41,43,47 BINS
python3 explore720_classes.py 11,17,19,29 BINS
```

BINS are `spt<ℓ>.bin`/`p<ℓ>.bin` (uint8, n ≤ 2.2·10⁷) from lib `sptmod` (exps 714 and 716 give the commands; about 30 min
per batch of primes).
