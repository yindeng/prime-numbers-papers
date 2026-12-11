# Experiment 732: a random-matrix low tail for twist vanishing by Tamagawa class

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

```
cd code/exp732_rmt_lower_tail
./run732.sh WORKDIR        # about 2 h 10 min; WORKDIR receives ap37.txt and ap66.txt (not committed)
python3 grade732.py > grade732.txt
python3 posthoc732.py > posthoc732.txt
```
If the 2-hour background limit stops the run, finish the 37a range with
`(cd ../../lib && python3 -m primelab.twistfam 37a WORKDIR/ap37.txt N0 400000) >> out732_37a.txt` from the last N
written, then run the `rmt732.py` and `disc731.py` lines at the end of `run732.sh`.
