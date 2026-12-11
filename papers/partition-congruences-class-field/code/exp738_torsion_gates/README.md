# Experiment 738: class-number gates in twists of 14a (mod 3) and 26b (mod 7)

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

```
cd code/exp738_torsion_gates
./run738.sh WORKDIR        # 5 min on 4 cores; WORKDIR receives ap14.txt, ap26.txt, h737 (not committed)
python3 grade738.py > grade738.txt
python3 posthoc738.py > posthoc738.txt
```
`run738.sh` writes `part738_*.txt` files and concatenates them into `out738_14a.txt` and `out738_26b.txt`; only the latter are kept.
