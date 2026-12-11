Tests for tex/models.tex (Section "The cusp models and the reduction to the reduced setting").
Run:  sh run_all.sh      (python3 with numpy, mpmath, sympy; output in results.txt; 4 x "PASS" expected)

common.py       definitions (nu_p, gamma_p, reduced g_p), closed-form constants of Prop. md:prop:poly,
                sieve for the model values M^D_x(x+n), direct Fejer sums.
test_local.py   (a) Lemma md:lem:local and Corollary md:cor:red by brute force in exact arithmetic
                (21 values of d, primes <= 113, all residues); truncated identities s_D(2h')=2s(h'),
                M^D_x(2h')=2M_{x/2}(h'); the exact identity R_D(H)=2R(H/2)-2(Ev-Od) of Corollary mn:cor
                and |Ev-Od|<=6/H for integral and non-integral H.
test_coeffs.py  (c) coefficients of Q_0, Q_{+-d}, Q_D: closed forms vs. a numerical residue on a circle
                (independent code path) vs. the values of experiment 7 (../exp07_proof_attempt/cusp_cache.json);
                prints the table of Remark md:rem:num.
test_model.py   (b) Theorem md:thm:model: direct sums for d=2,6,10, all cusps, 18 values of H <= 4e6
                (integers and non-integers) against w_H(x)+Q_x(ln H); the two steps of the proof
                (centred sum, off-centre correction) checked separately; decay of the error.
test_misc.py    steps of the proof: a = 1*eta and sum eta(e)/e = 1 (exact); Z_x = zeta(s) zeta(s+1)^k G_x(s)
                at s=3 and 2.5+3i; the Cesaro kernel; the local bound 125 p^{-3/2}; sanity samples of the
                zeta bounds and of |G_x| on Re s = -1/8; sum_{n!=0} w_H(n); n/phi(n) <= 1+log_2 n.
