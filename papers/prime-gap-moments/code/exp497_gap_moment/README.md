# Experiment 497: The constant in the second moment of prime gaps: a closed form, −2 − ln 2π

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

```
cd code/exp497_gap_moment
gcc -O2 -o gapwin497 gapwin497.c -lm          # the binary is not committed
python3 census497.py 1e16 4e10 > census497_1e16_out.txt   # about 2 minutes on 4 cores
python3 census497.py 1e17 4e10 > census497_1e17_out.txt   # about 2 minutes
python3 census497.py 1e18 4e10 > census497_1e18_out.txt   # about 4 minutes
python3 grade497.py > grade497_out.txt
python3 pairsum497.py > pairsum497_out.txt
python3 model497.py > model497_out.txt
python3 boundary497.py devcensus497_out.txt census497_1e1*_out.txt > boundary497_out.txt   # under a second
```
The development windows (`devcensus497_out.txt`) use the same command with the windows listed in section 2; `fit497.py` reproduces `devfit497_out.txt`. No `lib/` code is used.
