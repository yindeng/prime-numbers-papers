# Experiment 658: the largest prime factor of n²+1

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

```
cd code/exp658_largest_factor
gcc -O2 -o lpf658 lpf658.c -lm
./lpf658 10000000 20000000 > calib658.txt; python3 ana658.py calib658.txt 10000000 20000000
./run658.sh ./lpf658        # 61 s, 1.4 GB: out658.txt, out658_ana.txt
python3 kconst658.py 10000000; python3 posthoc658.py out658.txt
```
