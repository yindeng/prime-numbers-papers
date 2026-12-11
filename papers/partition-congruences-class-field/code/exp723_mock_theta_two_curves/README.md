# Experiment 723: f(q) mod 19 as a signed sum of two curves' L-value roots (conductor 57)

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

```
cd code/exp723_mock_theta_two_curves
./run723.sh /path/to/workdir      # about 12 min
python3 grade723.py out723.txt > grade723.txt
