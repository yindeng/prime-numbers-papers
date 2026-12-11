# Experiment 757: the class-field rule for p(n) mod ℓ stays exact at ℓ = 13 (Δ in weight 12)

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

- `gcc -O3 -march=native -fopenmp -o /tmp/pc701 code/exp701_partition_classfield/pc701.c -lm`
- `/tmp/pc701 8000000 9500000 dump > dump757.txt` (~17 min on 4 cores, ~40 MB; not committed).
- `python3 code/exp757_l13_fragility/grade757.py dump757.txt > grade757.txt` (~47 s, uses lib `binforms`).
