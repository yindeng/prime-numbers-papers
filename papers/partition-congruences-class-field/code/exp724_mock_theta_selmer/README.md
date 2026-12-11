# Experiment 724: zeros of mock theta f(q) mod 11 follow the 2-Selmer bound of the twisted curve 66a

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

```
cd code/exp724_mock_theta_selmer
./run724.sh /path/to/workdir                 # about 22 min; mockf to 2*10^7 then 40,000 Selmer bounds
python3 grade724.py out724.txt > grade724.txt
