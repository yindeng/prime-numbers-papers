# Experiment 234: the entropy law as a function-field theorem; covariances of primes with Ω = k counts

Run November 9, 2026. Part of the computations behind the paper in the parent folder (see `../../README.md`).

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)


```bash
cd code/exp234_entropy_theorem
python3 gcheck234.py                 # (T1) check, 1 min
python3 ff234.py > ff234_out.txt     # (T2) exact sums, 1 min
gcc -O2 -fopenmp -o cross234 cross234.c -lm && python3 pred234.py > pred234_values.txt   # 15 s
python3 cov234.py <exp 229 data dir> > cov234_out.txt   # data: exp 229's reproduction section
```

[R18] B. Rodgers, Arithmetic functions in short intervals and the symmetric group, Algebra & Number Theory 12 (2018), arXiv:1609.02967.
