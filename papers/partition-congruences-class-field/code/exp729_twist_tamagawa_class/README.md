# Experiment 729: twist central values depend on the Tamagawa class, not on ω (37a, 66a)

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

```
cd code/exp729_twist_tamagawa_class
./run729.sh WORKDIR          # a_p via lib ecapbsgs, both curves in parallel, then ana729.py; 2,786 s
python3 grade729.py > grade729.txt
```
