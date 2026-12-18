# Experiment 776: Birch and Swinnerton-Dyer's Euler product, Goldfeld's constant and the zero wave of L(E, s)

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`.

## Reproduction (as recorded when the computation was run)

```
cd code/exp776_bsd_product
pip install cypari2                                   # PARI/GP 2.19
python3 select776.py                                  # 2.5 min: classes776.txt, curves776.txt
python3 zeros776.py                                   # ~10 min: lvals776.txt, zeros776.txt
gcc -O3 -march=native -fopenmp -I ../../lib/primelab -o pp776 pp776.c -lm
./runall776.sh 1000000 calib776.txt                   # calibration, 27 s
./runall776.sh 100000000 out776.txt                   # 86 min on 4 cores (time776.txt)
python3 grade776.py out776.txt > grade776.txt
python3 resid776.py out776.txt > resid776.txt; python3 amp776.py > amp776.txt
```

`pred776.txt` is the pre-registration (written and committed before the run to 10⁸). `ana776.py` holds the analysis functions that `grade776.py` uses; its `model` and `smooth` were later moved unchanged to `lib/primelab/bsdprod.py`.
