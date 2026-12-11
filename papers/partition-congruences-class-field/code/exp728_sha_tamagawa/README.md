# Experiment 728: Sha divisibility in quadratic twists falls with the Tamagawa product (37a, 66a)

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

```
cd code/exp728_sha_tamagawa
./run728.sh WORKDIR          # a_p files (about 60 MB) to WORKDIR, then both curves in parallel; 1,266 s
python3 grade728.py > grade728.txt
```
