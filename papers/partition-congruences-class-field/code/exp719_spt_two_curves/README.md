# Experiment 719: where the spt family is two curves, spt mod ℓ is a signed sum of both curves' L-value roots

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

`code/exp719_spt_two_curves/run719.sh B W` needs B, which holds the sptmod bins for 41 and 43 (`run714.sh`) and
for 61 and 73 (`run715.sh`). It runs four parallel jobs of `ecap` for the two curves to 10⁶ plus `two719.py` (1,402 s
in total), then `grade719.py`. The recorded outputs come from the same `two719.py` run again on the saved a_p files
(see Status). Outputs: `out719_l<ℓ>.txt`, `grade719.txt`, `time719.txt`.
