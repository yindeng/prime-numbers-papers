# Experiment 712: where the partition class-field rule stops

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

`SCR=/tmp/exp712 ./run712.sh` in `code/exp712_classfield_cut/`. It takes h712 33 min, sptmod 31 + 6 min and
cls712 38 min on 4 cores (`time712.txt`). Then `python3 posthoc712.py`, `rel712.py BINDIR 1.6e7 L`, `rel712b.py`,
`rel712c.py`, `rel712d.py H BINDIR 17,19,23,29,31`, and `rel712e.py H BINDIR l` for l = 23, 17, 19, 29, 31, 13
(each a few minutes).
