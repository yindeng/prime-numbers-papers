# Experiment 700: fresh test of the class-number effect on p(n) mod 5, 7, 13 zeros

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

`cd code/exp700_partition_classno_fresh && gcc -O3 -march=native -fopenmp -o pc700 pc700.c -lm`, then
`./pc700 2000000 6000000 > out700.txt` (41 min on 4 cores, about 1.5 GB) and `python3 grade700.py out700.txt > grade700.txt`.
