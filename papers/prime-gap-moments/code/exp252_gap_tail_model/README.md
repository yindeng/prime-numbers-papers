# Experiment 252: second-order Hardy–Littlewood accounts for most of the long-gap deficit. For gaps of 1000 below 4·10¹⁸, first order overpredicts 15-fold and second order 1.5-fold; the leftover has the same sign and grows with β. Fixed-z sieve models depend strongly on z

Run November 11, 2026. Part of the computations behind the paper in the parent folder (see `../../README.md`).

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

```bash
cd code/exp252_gap_tail_model
./run252.sh                      # census, about 9 min on 4 cores (builds census252)
python3 model252.py              # singular-series and sieve tables, about 10 s
curl -A "Mozilla/5.0" -O http://sweet.ua.pt/tos/gaps/t0.txt.gz   # OeS counts, 14 kB
python3 grade252.py t0.txt.gz > grade252_out.txt
```
