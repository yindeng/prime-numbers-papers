# Experiment 736: Tamagawa rounding in quadratic twists of a third curve (11a)

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

```
cd code/exp736_twists_11a
./run736.sh WORKDIR               # 23 min on 4 cores; WORKDIR receives ap11.txt (to 5.5e6), not committed
python3 grade736.py > grade736.txt
```
(`run736.sh` writes four `part736_*.txt` files and concatenates them into `out736.txt`; only `out736.txt` is kept.)
