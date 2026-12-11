# Experiment 226: the centred Goldbach shortfall forecast without counting at a new height (N ∈ [6, 6.6]·10⁶) passes its registered test (UP +0.0103 vs +0.0068 ± 0.0096; TOTAL +0.0270 vs +0.0135 ± 0.022; B to 0.3%), but the band is wider than the cancelling term, and at this height the shortfall equals B within noise; short paper draft

Run November 7, 2026. Part of the computations behind the paper in the parent folder (see `../../README.md`).

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

```bash
cd code/exp226_shortfall_forecast
python3 explore226.py; python3 forecast226.py        # minutes; read exps 193/220/222/223 data
python3 run226.py 6e6 4                              # full count, ~3.2 h of chunks x 16 / 4 cores (11 300 s after one resume); checkpoints
python3 grade226.py; python3 post226.py
```
