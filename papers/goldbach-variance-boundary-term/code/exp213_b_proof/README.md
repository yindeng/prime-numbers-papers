# Experiment 213: exp 211's law for $B$ as a proof sketch. The $-0.002$ offset was a missed boundary term (now derived and confirmed at new depths), the Mellin step is made precise with remainder $O(N^{-1/4+\varepsilon})$, and the reduction to one dimension remains the one unproved step

Run November 4, 2026. Part of the computations behind the paper in the parent folder (see `../../README.md`).

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

```bash
cd code/exp213_b_proof
python3 offset213.py 7 1e5,1e6,1e7        # per-term deviations (~5 min)
python3 theory213.py 7,11,13,19,31 1e8    # old and corrected constants
python3 red213.py reg 11,19 1e8           # registered (~20 min, ~10 GB)
python3 grade213.py
```
