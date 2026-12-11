# Experiment 31: Where the ½ comes from: the Fourier side of Var_h E(X,h)

Run 16 October 2026. Part of the computations behind the paper in the parent folder (see `../../README.md`).

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

`spectrum.py k` builds E(h) from `full_k.npz`, computes the FFT, checks Parseval, writes `P_k.bin` and runs `farey` (Farey dissection of order Q, default √N). `smoments.py k` computes |S(j/N)|² and |S|⁴ by FFT of Λ on [1,2ᵏ], dissects by denominator, prints the bump-model comparison and κ_eff per octave (k = 25 needs 3 GB). `farey.c`: `./farey N Q in.bin out.txt`. The finite-X prediction of §4 is the short script in `prediction.py`.
