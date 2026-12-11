# Experiment 173: The two-prime wobble — exp 171's consistent formula predicts prime pairs across shifts with no fitted constant; Goldbach sits a steady 11% below it

Run October 31, 2026. Part of the computations behind the paper in the parent folder (see `../../README.md`).

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

```bash
cd code/exp173_two_prime_wobble
python3 model173.py > model173_out.txt   # 4.5 min, ~10 GB RAM peak (FFTs to 2^28 for 1e8); writes model173.json
python3 count173.py > run173.log         # 9 min (linear2.build to 2e8); writes counts173.tsv
python3 ana173.py                        # seconds; writes ana173_out.txt
```
Model at 539feb8 (lib unchanged since); counts at 751a1cf (the pre-registration commit).
