# Experiment 741: the class-number gate is Vatsal's Euler-factor congruence (blind test on conductors 35 and 38)

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

```
cd code/exp741_vatsal_gates
python3 norm741.py 35 AP_FILE; python3 norm741.py 38 AP_FILE   # Omega (a_p to 1e5 suffices)
./run741.sh WORKDIR          # 15 min on 4 cores; WORKDIR receives ap35.txt, ap38.txt, h737 (not committed)
python3 grade741.py > grade741.txt
```
`run741.sh` writes `part741_*.txt` (concatenated into `out741_*.txt`, then deleted by hand) and `h741_*.txt`.
