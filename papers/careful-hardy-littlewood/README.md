# Careful Hardy–Littlewood: a random-model formulation, three conditions, and a set of numerical test cases

*Note (9 pp.), November 15, 2026.* Author: Yindeng Jiang.

States the Hardy–Littlewood heuristic for primes in a general set as a Cramér–Granville random-model claim, isolates three conditions under which it should hold, and collects numerical test cases (shifts of p, digit reversal, Piatetski-Shapiro sequences, parity dials).

**Status.** Note; heuristic; nothing is claimed to be new.

## Contents

| Path | What |
|---|---|
| [`paper.pdf`](paper.pdf) | The paper |
| [`source/`](source/) | LaTeX source (`paper.tex` is the main file) |
| [`code/`](code/) | Code, recorded outputs and pre-registration files of the computations the paper cites, one folder per computation |
| [`lib/`](lib/) | The parts of the author's shared library (`primelab`) that this code uses, with their tests |

## Build the PDF

```bash
make pdf      # runs pdflatex twice in source/ and copies the result to paper.pdf
```

Needs a TeX Live installation with the standard AMS packages, `geometry`, `booktabs`, `hyperref` and `xurl` (on Debian/Ubuntu: `texlive-latex-extra texlive-science texlive-fonts-recommended`).

## Reproduce the computations

Requirements: Python 3.10+ with the packages in [`../../requirements.txt`](../../requirements.txt), and for the C programs `gcc` with OpenMP and GMP (`libgmp-dev`).

```bash
make -C lib          # build the C programs of the library
make -C lib test     # run the library tests
```

Computations are cited in the paper as "experiment N" or "exp. N"; the code of computation N is in `code/expN_*`. Each folder has a README with the commands that were run, their running times, and which output file each command writes. Commands are run from the paper folder unless they `cd` into the computation folder. Most outputs are small and committed, so the grading and analysis scripts can be rerun without repeating the long counts.

| Computation | Topic |
|---|---|
| [`exp124_two_dial_pairs`](code/exp124_two_dial_pairs/) | Two-dial pair correlations of z^Ω — a two-variable singular series that contains Hardy–Littlewood, with an exact 1/log x correction |
| [`exp266_hl2_pattern`](code/exp266_hl2_pattern/) | an admissible pattern that breaks the second Hardy–Littlewood conjecture. 1622 admissible slots fit in 13 700 consecutive integers, more than the 1620 primes up to 13 700; known in principle (Hensley–Richards 1974) and beaten… |
| [`exp269_ps_sequences`](code/exp269_ps_sequences/) | a fixed, natural, non-polynomial pattern on which the Hardy–Littlewood heuristic fails at reasonable heights. Primes in ⌊n^{3/2}⌋ fall 0.74% short of the heuristic for n ≤ 10⁹ (1.3% below 10⁸; −24σ with a separate noise… |
| [`exp270_ps_residual`](code/exp270_ps_residual/) | the remaining deficit in primes of ⌊n^{3/2}⌋ comes from small primes acting through the hidden polynomial. With exact divisibility by m = round(√n) and by the primes ≤ 30–100, the prediction fits fresh data to +0.008% (+0.8σ),… |
| [`exp271_ps_kappa`](code/exp271_ps_kappa/) | the N^{3/4} law for the prime deficit in ⌊n^{3/2}⌋. The forced-composite count is (2/3)√(8/3)·N^{3/4} (proved; checked to 5 digits); the averaged local factors give κ = −1.8710; fresh primes to 10¹⁰ fit the exact-residue model… |
| [`exp272_kappa_gap`](code/exp272_kappa_gap/) | the 4.5% gap in κ comes from secondary stretches around n ≈ (m ± ⅓)² and (m ± ½)². There the leftover r is tied to m's prime factors, which the κ derivation assumed it was not. Adding them gives κ ≈ −1.937 ± 0.02, against the… |
| [`exp273_window_terms`](code/exp273_window_terms/) | the window terms of κ, derived. Near n ≈ (P/q)² with P = qm + j, a_n = (N − R)/(2q³) + k exactly, so the primes of P see a shared small residue, and the special primes {2, 3} ∪ primes(q) are coupled to R for every P. With… |
| [`exp274_other_exponents`](code/exp274_other_exponents/) | the local-singular-series model predicts primes in ⌊n^{4/3}⌋, ⌊n^{5/4}⌋ and ⌊n^{6/5}⌋ on fresh data, with no fitting (|z| ≤ 1.2). The plain heuristic overcounts 4/3 by 0.042% (−4.7σ); 5/4 and 6/5 show the predicted negative… |
| [`exp275_related_sequences`](code/exp275_related_sequences/) | the framework predicts the sign and size for ⌊n^{3/2}⌋ + c. Shifting by ±1 turns the 0.74% deficit into surpluses of +0.48% and +0.30% (about 9σ), as predicted; +2 gives −0.12%; the irrational control ⌊√2·n²⌋ follows the plain… |
| [`exp276_divisor_term`](code/exp276_divisor_term/) | #{n ≤ N : p | ⌊n^{3/2}⌋} = N/p + C_p N^{3/4} + …, and C_p is the stationary-phase main term of the van der Corput B-process. Window formula, stationary-phase series and exact counts agree to about 1% (p = 2, 3, 5, 7, 11, 13) |
| [`exp277_p_plus_pi`](code/exp277_p_plus_pi/) | p + π(p) is prime exactly as often as Hardy–Littlewood predicts. Up to 10¹¹: 169 636 206 observed vs 169 636 441.8 predicted (−0.00014%, z = −0.02); every class of k mod 30 within 1.4σ; p_k mod ℓ independent of k mod ℓ |
| [`exp278_dual_exponent`](code/exp278_dual_exponent/) | the secondary divisibility term C_p N^{c/2} appears for ⌊n^{c}⌋ exactly when c = 1 + 1/b. For 4/3 the six constants predicted by stationary phase match the counts to within 0.009 at 10⁹; for 5/4 the signs and the zero match… |
| [`exp279_zero_rule`](code/exp279_zero_rule/) | the zero rule, corrected and proved at the level of the series. For c = 1 + 1/b, the secondary divisibility constant C_p vanishes when p | b+1 *and* gcd(b+1, p−1) = 1, because then x ↦ x^{b+1} permutes the residues mod p and… |
| [`exp280_wave_shift`](code/exp280_wave_shift/) | p + 2·round(5 sin p) is prime as often as Hardy–Littlewood predicts (to 10¹⁰: +0.007%, z = +0.4), although the wave is strongly tied to p mod 71 and p mod 5 below 10⁹ through 2π ≈ 710/113. The correlation fades exactly as the… |
| [`exp281_gap_repeat`](code/exp281_gap_repeat/) | does the gap repeat? p + 2g (next prime + the same gap) is prime 1.1–1.2% more often than Hardy–Littlewood predicts from the pair (p, p + g) alone (20σ and 53σ). Using p's actual residues, which carry the information that the… |
| [`exp282_gap_model`](code/exp282_gap_model/) | HL's random model alone, with no look at any real p + 2g, predicts the gap-repeat correction. On a fresh range (10¹⁰, 10¹¹], +1.062% over the triple rule was predicted and +1.080% observed (z = +2.0), while the triple rule… |
| [`exp283_reverse`](code/exp283_reverse/) | p + rev(p). Digit reversal hides strong local structure (101 divides N up to 5.7× as often as chance, 9901 up to 19×, 37 almost never), and a random model reproduces all of it a priori. The registered prime-count prediction… |
| [`exp284_liouville_ps`](code/exp284_liouville_ps/) | the hidden algebra of ⌊n^{3/2}⌋ does not reach the parity side. Σ λ(⌊n^{3/2}⌋) behaves like a random walk (|S| ≤ 1.27√N up to 10⁹; S/N^{3/4} = 0.007 at 10⁹, against 0.1–0.2 for the divisibility term), inside and outside the… |
| [`exp285_pminus1`](code/exp285_pminus1/) | p + f(p − 1). Shifts built from the factorisation of p − 1 break plain HL by 2.9% (twice the largest prime factor) and 1.1% (the number of divisors), at 140σ and 63σ. A random model with no primality information predicts both… |
| [`exp293_omega_sequence`](code/exp293_omega_sequence/) | the prime-factor count Ω(n), read as a sequence, has memory only through divisibility. Its covariance at lag h tends to an additive function K(h) of the lag (K(1) = −1.375), approached with a 1/ln N correction. The parity λ(n)… |
| [`exp294_omega_modq`](code/exp294_omega_modq/) | memory of Ω(n) mod q across lags. Exp 124's two-dial law predicts it a priori at q = 3, 4, 6 (42/42 cells), with strength falling steeply from q = 6 to q = 3. For parity (q = 2) the law has no main term at all, because 1/Γ(z)… |
| [`exp295_parity_split`](code/exp295_parity_split/) | how Pólya's drift splits by the factor count of the neighbour. To 10¹¹ the total Σ λ(n+1) keeps the drift (−0.70√x) and is far more tightly controlled than a coin walk, yet the parts split by Ω(n) are ordinary coin-like walks.… |
| [`exp296_lag_split`](code/exp296_lag_split/) | the prime-neighbour parity bias across lags is not a square-class effect (10 of 14 lags negative, uncorrelated with the square-class prediction). Split by Ω(n), the parity sum is not a random split: the prime and semiprime… |
| [`exp297_smooth_classes`](code/exp297_smooth_classes/) | square classes with a logarithmic taper do not reach Pólya's drift at any computable cutoff (−0.38 at Y = 10⁵ against −0.685), and with one λ path to 10¹¹ the per-class drift shares and per-lag prime biases cannot be told… |
| [`exp298_linear_forms`](code/exp298_linear_forms/) | the parity principle holds for linear forms, uniformly in the coefficient. For n ≤ 10⁸, λ(n)λ(dn+h) and λ(dn+h) given Ω(n) are at noise level for all 50 forms (d from 2 to 10⁸, h = 1, 2), with no growth as d increases |
| [`exp299_polynomials`](code/exp299_polynomials/) | the parity principle for polynomials. λ(f(n)) is a fair coin, independent of λ(n) and of Ω(n), for ten admissible polynomials to 10⁷. The three algebraic exceptions (n³, n(n+1)², 2n²) come out exactly as the exception clause… |
| [`exp300_multi_condition`](code/exp300_multi_condition/) | the parity principle with several conditions. Knowing the factor counts of two or three neighbours moves the next number's count from 2.7 to 7.2 on average, yet leaves its parity a fair coin (63, 64 and 426 cells at noise… |
| [`exp301_admissibility`](code/exp301_admissibility/) | hunting admissibility counterexamples for the parity principle. Hidden multiplicative links break it at the √N scale but never at the o(N) scale: rev(n) has an exact link on palindromes (predicted exactly, +4.4σ, removed by… |
| [`exp302_pretentious`](code/exp302_pretentious/) | pretentiousness and the parity principle. Non-pretentious multiplicative ±1 functions all behave like λ; the pretentious one fails exactly on residues; coins fail exactly the exception clause. A multiplicative-echo formula… |
| [`exp303_single_echoes`](code/exp303_single_echoes/) | single echoes. On perfect squares n = m², ⌊n^{3/2}⌋ = m³, so λ(⌊n^{3/2}⌋) = (−1)^{Ω(n)/2} exactly: a thin set of n whose parity is fixed by n's own factor count, with a sign that depends on Ω(n) mod 4. The predicted… |
| [`exp304_parity_input`](code/exp304_parity_input/) | what parity input gives primes in one sequence. Parity randomness inside divisibility classes (Hooley's Möbius condition) is known NOT to suffice when the two levels of distribution add up to less than 1 (Ford), and is open… |
| [`exp305_near_parity`](code/exp305_near_parity/) | dials near −1. For z = −e^{iε}, the mean of z^{Ω(n)} vanishes linearly as ε → 0, and the sum crosses over from parity-like to bias-dominated near the predicted ε* (6.7·10⁻⁴ at 10¹¹). The size information hidden in parity is… |
| [`exp306_parity_slope`](code/exp306_parity_slope/) | the slope of the parity zero. At z = −1 the two-dial correlation vanishes for every conditioning, but its slope does not: the factor-weighted neighbour parity Σλ(n+h)Ω(n+h), split by Ω(n), follows exp 124's law in all 48 cells… |
| [`exp307_cutoff_dials`](code/exp307_cutoff_dials/) | two cutoff dials on parity. Counting only prime factors ≤ y (the sieve's view) gives a genuine main term for every fixed u > 1 and every fixed K > 1 (y = x^{1/u} or x/K); the parity zero appears only once no prime lies in (y,… |
| [`exp308_density_dial`](code/exp308_density_dial/) | the density dial. Flipping the sign on a set of primes of density θ gives a mean ≈ H·(log x)^{−2θ}/Γ(1 − 2θ), confirmed across θ with the predicted sign flip. At θ = ½ there is a second parity-type zero (1/Γ(0) = 0): a… |
| [`exp309_running_dial`](code/exp309_running_dial/) | a running dial. For f(p) = −e^{iε(p)}, only the rotation at the large primes creates a bias: rotating only primes ≤ 1000 leaves square-root (λ-like) cancellation, while rotating only primes > 1000 gives a log-power bias. Even… |
| [`exp310_unbiased_rotations`](code/exp310_unbiased_rotations/) | rotations of the large primes that leave no bias. A smooth twist (f(n) = λ(n)n^{i}) and scattered phases (f(p) = −e^{2πi{p√2}}, average 0) keep square-root cancellation; a symmetric ±1 rotation (average −cos 1, inside the… |
| [`exp311_modular_form`](code/exp311_modular_form/) | the parity-principle tests on Ramanujan's τ, side by side with λ. The modular form passes the conditional and coupling tests like λ, but its one- and two-point sums are far smaller than random: partial sums grow like x^{0.26}… |

## Notes on the recorded files

- Output files start with a line `# primelab commit <sha>` naming the commit of the author's private working repository that produced them; those commits are not public. The library copy in `lib/` contains the same functions; changes to it after a run were bug fixes recorded in its README or new options.
- Pre-registration files (`pred*.txt`) were committed before the runs they describe. They are reproduced here with internal cross-references (issue numbers and to-do items of the working notebook) removed; references to other computations by number point to folders in `code/` where those are part of this paper.
- File names keep the computation numbers they were written with, because the scripts refer to one another by name.

## Cite

```bibtex
@unpublished{jiang2026carefulhardylittlewo,
  author = {Jiang, Yindeng},
  title  = {Careful Hardy–Littlewood: a random-model formulation, three conditions, and a set of numerical test cases},
  note   = {Note, November 15, 2026. https://github.com/yindeng/prime-numbers-papers/tree/main/papers/careful-hardy-littlewood. Archived at Zenodo, doi:10.5281/zenodo.25105743},
  year   = {2026}
}
```
