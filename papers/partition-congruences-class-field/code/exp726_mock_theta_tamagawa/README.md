# Experiment 726: Tamagawa factors explain the shortage of f(q) mod 11 zeros at rank 0

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

```
make -C lib primelab/mockf
lib/primelab/mockf 40000000 WORKDIR 11          # writes WORKDIR/a11.bin (40 MB), under an hour
cd code/exp726_mock_theta_tamagawa
python3 t726.py WORKDIR/a11.bin 20000001 40000000 80000 726 > out726.txt   # 559 s on 4 cores
python3 grade726.py out726.txt > grade726.txt
```

The exploration (`explore726.txt`) used a scratch script with the same sampling on n ∈ [10⁵, 2·10⁶], 20,000 samples,
seeds 1000–1003.
