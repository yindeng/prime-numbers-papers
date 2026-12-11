# Experiment 359: The third cumulant of prime counts in short windows: Hardy–Littlewood's triples, seen directly

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

All in `code/exp359_third_cumulant/`, with `make -C lib primelab/hlsums` built first:

```bash
python3 pred359.py                                   # model table + series359_out.txt (~30 s)
gcc -O3 -march=native -fopenmp -o count359 count359.c -lm
gcc -O3 -march=native -fopenmp -o diag359 diag359.c -lm
python3 check359.py                                  # count359 vs numpy sieve
for XR in "1000000000 100000000" "10000000000 1000000000" "100000000000 10000000000" "1000000000000 20000000000"; do
  set -- $XR; ./count359 $1 $2 50 30,100,300,1000,3000 > counts359_$1.txt        # registered (stride H/10): ~50 s total
  ./diag359 $1 $2 50 1 30,100,300,1000,3000 > counts359s1_$1.txt                 # stride 1: ~5 min total (4 cores)
done
python3 grade359.py; python3 grade359s1.py
for S in 10 7 1; do ./diag359 10000000000 1000000000 50 $S 99,100,101,300,1000 > diag359_S$S.txt; done; python3 diagan359.py
```

