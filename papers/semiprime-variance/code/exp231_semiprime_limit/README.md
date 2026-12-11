# Experiment 231: the large-x law of the semiprime window variance

Run November 8, 2026. Part of the computations behind the paper in the parent folder (see `../../README.md`).

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)


```bash
cd code/exp231_semiprime_limit
python3 coef231.py 0.4 16 coef231.json           # ~35 min on 4 cores (19 theta; stopped after 0.75 here)
python3 law231.py > law231_out.txt; python3 v11series231.py > v11series231_out.txt
gcc -O2 -o ff231 ff231.c && python3 ffrun231.py > ff231_out.txt       # 1 min
make -C ../../lib primelab/zkext && python3 p2run231.py p2_231.json   # 1e40 cell: Q = 1e9, 4 GB, ~1.5 h on 4 cores
python3 cov231.py <exp 229 data dir> > cov231_out.txt                # data: exp 229's reproduction section
python3 p4_231.py > p4_231_out.txt                                   # ~15 min (V* DFTs at exp 229's theta)
```
