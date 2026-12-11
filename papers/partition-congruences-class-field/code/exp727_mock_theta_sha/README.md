# Experiment 727: Sha and Tamagawa parts of the f(q) mod 11 L-value roots

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

```
cd code/exp727_mock_theta_sha
./run727.sh WORKDIR          # a_p to 1.04e7, alpha mod 11 to n = 10^4, L-values; 883 s
python3 grade727.py out727.txt > grade727.txt
```
