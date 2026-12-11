# Experiment 718: spt mod ℓ squared is the central L-value of a twist of E_ℓ (Waldspurger mod ℓ)

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

`code/exp718_spt_waldspurger/run718.sh B W` needs B, which holds exp 714's `spt<ℓ>.bin` and `p<ℓ>.bin`
(`run714.sh`, about 32 min). W is a scratch directory. The script compiles `ap718.c`, computes a_p to 10⁶ and runs
`lval718.py` for the six primes in parallel (1,081 s total), then runs `grade718.py`. Outputs: `out718_l<ℓ>.txt`,
`grade718.txt`, `time718.txt`.
