# Experiment 130: Integer window variances approach the z-measure limit — the heuristic link of H15 tested from 10⁹ to 10¹⁷

Run October 28, 2026. Part of the computations behind the paper in the parent folder (see `../../README.md`).

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

```bash
cd code/exp130_integer_limit
gcc -O2 -fopenmp -o win130 win130.c -lm
