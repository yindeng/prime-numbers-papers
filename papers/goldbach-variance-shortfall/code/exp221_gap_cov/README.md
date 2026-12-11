# Experiment 221: the gap-level noise of $D_4$ is the far window's pair-correlation error. Its covariance follows a Gaussian spectral formula (checked on 220 disjoint windows), errors are calibrated (χ²/dof 0.70), and, post hoc, $D_4$ in every $d$ bin equals that far-window 2-point term while the near–far 4-point part matches $B$

Run November 5, 2026. Part of the computations behind the paper in the parent folder (see `../../README.md`).

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

```bash
cd code/exp221_gap_cov
for n in 500000 1000000 2000000; do python3 t1_221.py $n; done > t1_221_out.txt     # ~1 min (reads exp 220's npz)
python3 win221.py 2e7 2e5 100 0,500,1000,2500,5000,10000,25000,50000 a > win221_a_out.txt
python3 win221.py 4e7 4e5 100 0,1000,2000,5000,10000,20000,50000,100000 b > win221_b_out.txt
python3 win221.py 1e6 2e5 20 0,500,1000,2500,5000,10000,25000,50000 c > win221_c_out.txt   # ~3 min in all
python3 apply221.py; python3 post221.py
```
