# Experiment 739: vanishing of torsion-curve twists rises with the ℓ-rank of the class group

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

```
cd code/exp739_rank_vanishing
./run739.sh WORKDIR          # 50 min on 4 cores; WORKDIR receives ap14.txt, ap26.txt, h737 (not committed)
python3 grade739.py > grade739.txt
PYTHONPATH=../../lib python3 posthoc739.py > posthoc739.txt
```
`run739.sh` writes `part739_*.txt` (concatenated into `out739_*.txt`, then deleted by hand) and runs `rank739.py`.
