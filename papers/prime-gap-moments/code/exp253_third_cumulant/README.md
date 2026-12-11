# Experiment 253: the third Hardy–Littlewood cumulant closes most of the long-gap residual. Gaps of 1000 or more below 4·10¹⁸ are predicted to within 8% (exp 252: within a factor 1.5), with no fitted constant

Run November 11, 2026. Part of the computations behind the paper in the parent folder (see `../../README.md`).

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

```bash
make -C lib test                         # gaptail tests
cd code/exp253_third_cumulant
python3 compute253.py                    # builds sums253, about 1 min on 4 cores; sums253_out.txt, k3_253.txt
python3 grade253.py t0.txt.gz > grade253_out.txt   # OeS file as in exp 251; exp 252's census files
```
