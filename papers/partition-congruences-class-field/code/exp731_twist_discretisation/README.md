# Experiment 731: a discretisation model for twist central values by Tamagawa class

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

```
cd code/exp731_twist_discretisation
./run731.sh WORKDIR          # about 90 min; WORKDIR receives ap37.txt (to 1.17e7) and ap66.txt (to 2.59e7), not committed
python3 grade731.py > grade731.txt
python3 posthoc731.py > posthoc731.txt
```
