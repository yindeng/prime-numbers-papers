# Experiment 639: continued-fraction periods of √p against Lévy, Gauss–Kuzmin and the Lévy CLT

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

```
cd code/exp639_cf_periods_sqrt_p
gcc -O3 -march=native -fopenmp cf639.c -o cf639 -lm
./cf639 3 3000 dump            # p, l, log eps - log(2 sqrt p)  (checked against sympy)
./cf639 3 10000000 > calib639.txt     # 4 s
./cf639 3 100000000 > out639.txt      # 113 s on 4 cores
python3 grade639.py out639.txt > grade639.txt
python3 sigma639.py 639 > sigma639.txt
python3 palindrome639.py > palindrome639.txt
```
