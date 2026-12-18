# Experiment 777: the leftover of experiment 776 is an x^{−1/4} wave of the zeros of L(Sym²E, s)

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Reads experiment 776's committed outputs in `../exp776_bsd_product/` as data.

## Reproduction (as recorded when the computation was run)

```
cd code/exp777_bsd_sym2_wave
pip install cypari2 scipy mpmath
python3 sym777.py 80 all          # zeros of L(Sym²E, s) up to height 80, ~2.5 h on 3 processes; writes sym777.txt
                                  # curves whose PARI stack overflowed were retried one at a time:
                                  #   SYM777_STACK=6e9 python3 sym777.py 80 N
python3 grade777.py > grade777.txt   # about 9 min
python3 post777.py > post777.txt
```

`pred777.txt` is the pre-registration, with an amendment made before any grading (graded set restricted to conductors N ≤ 40,000). Three curves below that bound (N = 27382, 32403, 37229) overflowed PARI's stack even at 6 GB, so 32 curves were graded; the grading script prints a line for each skipped curve. `zeta777.txt` holds the first zeros of ζ(s).

`sym777.py` reuses any `symz/N.txt` already present without checking the height it was computed to, so delete `symz/` before a rerun at a different height. The recorded `sym777.txt` is consistent: every curve's largest zero lies between 79.36 and 80.
