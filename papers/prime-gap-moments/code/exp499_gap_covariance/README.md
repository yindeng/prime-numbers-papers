# Experiment 499: The harmonic law of gap covariances from forward distances: κ_j → ½ for every lag, and why exp 36 saw 0.466

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

```
make -C lib                                     # builds hlsums
cd code/exp499_gap_covariance
gcc -O2 -fopenmp -o gapcov499 gapcov499.c -lm   # binary not committed
python3 check499.py 1e8 2e8 > check499_out.txt
python3 limit499.py > limit499_out.txt
PYTHONPATH=../../lib python3 model499.py 19.10 21.40 23.71 26.01 27.16 29.94 32.24 34.54 > model499_exp36L_out.txt              # ~2 min
PYTHONPATH=../../lib python3 model499.py 19.10 21.40 23.71 26.01 27.16 29.94 32.24 34.54 --R=2,3,4,5 --hmult=25 > model499_exp36L_R5_out.txt   # ~5 min
PYTHONPATH=../../lib python3 model499.py 21.108 23.411 25.506 27.651 29.936 32.237 34.538 36.841 39.144 41.447 --R=2,3,4,5 --hmult=25 > model499_exp497L_out.txt
python3 census499.py 1e15 1e11 > census499_dev_out.txt     # ~5 min on 4 cores
python3 census499.py 1e16 2e11 > census499_1e16_out.txt    # ~10 min
python3 census499.py 1e17 2e11 > census499_1e17_out.txt    # ~10 min
python3 census499.py 1e18 2e11 > census499_1e18_out.txt    # ~13 min
python3 grade499.py > grade499_out.txt
```
Model runs print `provenance_line()`: primelab commit `c840b4e5` (lib unchanged on this branch).
