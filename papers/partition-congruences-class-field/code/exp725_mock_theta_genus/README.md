# Experiment 725: the 2-Selmer bound predicts exp 705's genus split of f(q) mod 11 zeros

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

```
cd code/exp725_mock_theta_genus
./run725.sh /path/to/workdir            # about 58 min (Selmer sampling ~50 min, mockf to 4*10^7, z725)
python3 grade725.py share725.txt z725.txt > grade725.txt
