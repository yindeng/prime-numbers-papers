# Experiment 702: the zeros of p(n) mod 5, 7, 13 in the non-square class, a self-contained account

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

In `code/exp702_partition_zeros_writeup/`:

- `python3 limit702.py > limit702.txt` (instant).
- `python3 share702.py D699 D701 > share702.txt` (25 s). D699 is `./pc699 200000 2000000 dump` from exp 699's folder
  (8 min) and D701 is `./pc701 6000000 8000000 dump` from exp 701's folder (23 min). Neither is committed.
