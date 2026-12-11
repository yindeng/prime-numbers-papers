# Experiment 133: The finite-height gap — integer window variances of $z^{\Omega}$ match the one-swap line sum built from real primes

Run October 28, 2026. Part of the computations behind the paper in the parent folder (see `../../README.md`).

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

```bash
make -C lib                                   # builds lib/primelab/winsum
cd code/exp133_finite_x
gcc -O2 -fopenmp -o q133 q133.c -lm
python3 run133.py plan_blind.txt --sd         # blind predictions (pred133_blind_values.txt); λ cached in lambda133.json
