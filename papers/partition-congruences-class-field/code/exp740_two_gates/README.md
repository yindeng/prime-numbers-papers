# Experiment 740: two gates for vanishing in 11a twists (Tamagawa step and 5-rank)

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

```
cd code/exp740_two_gates
./run740.sh WORKDIR          # 82 min on 4 cores; WORKDIR receives the a_p file and h737 (not committed)
python3 grade740.py > grade740.txt
python3 posthoc740.py > posthoc740.txt
```
`run740.sh` writes `part740_*.txt` (concatenated into `out740.txt`, then deleted by hand), `h740.txt`, `tab740.txt`
(which also writes `out740.txt.rank5`) and `time740.txt`.
