# Experiment 633: partition numbers mod ℓ, split by the quadratic class of 1 − 24n

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

```
cd code/exp633_partition_mod_l
gcc -O3 -march=native -fopenmp pml633.c -o pml633
./pml633 20000 0 5 7 11 13 17 19 23 29 > c.txt && python3 check633.py c.txt
./pml633 10000000 1000000 5 7 11 13 17 19 23 29 > calib633.txt      # ~100 s
./pml633 25000000 10000000 5 7 11 13 17 19 23 29 > out633.txt       # 13 min on 4 cores
python3 grade633.py out633.txt > grade633.txt
```
