# Experiment 208: Second band for exp 207's centred parallelogram count (N = 2–4·10⁶). HL's k-resolved 4-point law fits the upper region (remainder −0.0008 ± 0.0012, registered "fits"); combined over both bands −0.0018 ± 0.0009 ("undecided"). Below p = 0.3N the law over-corrects by about 40%, −3.1 se combined (descriptive, not registered)

Run November 4, 2026. Part of the computations behind the paper in the parent folder (see `../../README.md`).

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

```bash
make -C lib test
cd code/exp208_second_band
python3 run208.py reg 2000000 4000000 13 0 1 0.02 2081 4 20   # ~2.3 h on 4 processes; rerun the same command to resume
python3 run208_tail.py 4                                       # supplement d in (1e6, 2e6], ~1 h; resumable
python3 grade208.py reg                                        # grade208_reg_out.txt
python3 resume208_check.py                                     # resume208_check_out.txt (~2 min)
```
