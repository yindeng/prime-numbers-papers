# Experiment 722: Ramanujan's mock theta f(q) mod 11 squares to central L-values of twists of the curve 66a

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

```
cd code/exp722_mock_theta_waldspurger
./run722.sh /path/to/workdir        # about 12 min (a_p to 10^6 dominates); writes out722.txt
python3 grade722.py out722.txt > grade722.txt
python3 l722.py WORKDIR/ap.txt WORKDIR/a11.bin 23 1500 > explore722.txt
python3 posthoc722.py out722.txt explore722.txt > posthoc722.txt
```
