# Partition congruences forced by the ℓ-class field of Q(√(1−24n))

*Numerical account (9 pp.), December 10, 2026.* Author: Yindeng Jiang.

Computations to n = 2.2·10⁷ supporting congruences for spt(n) and p(n) mod ℓ (5 ≤ ℓ ≤ 23) whenever the primes above 2 and 3 fail to generate the ℓ-part of the class group of Q(√(1−24n)), with related statements for mock theta functions and quadratic twists of elliptic curves.

**Status.** Numerical account; every statement is numerical or heuristic.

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

Requirements: Python 3.10+ with the packages in [`../../requirements.txt`](../../requirements.txt), and for the C programs `gcc` with OpenMP.

```bash
make -C lib          # build the C programs of the library
make -C lib test     # run the library tests
```

Computations are cited in the paper as "experiment N" or "exp. N"; the code of computation N is in `code/expN_*`. Each folder has a README with the commands that were run, their running times, and which output file each command writes. Commands are run from the paper folder unless they `cd` into the computation folder. Most outputs are small and committed, so the grading and analysis scripts can be rerun without repeating the long counts.

| Computation | Topic |
|---|---|
| [`exp633_partition_mod_l`](code/exp633_partition_mod_l/) | partition numbers mod ℓ, split by the quadratic class of 1 − 24n |
| [`exp684_partition_hecke`](code/exp684_partition_hecke/) | the zero excess of p(n) mod 5, 7 and 13 comes from Hecke multipliers on square factors of 24n − 1 |
| [`exp699_partition_classno`](code/exp699_partition_classno/) | the leftover p(n) mod 5, 7, 13 zero excess sits on 24n − 1 with ℓ | h(−(24n − 1)) |
| [`exp700_partition_classno_fresh`](code/exp700_partition_classno_fresh/) | fresh test of the class-number effect on p(n) mod 5, 7, 13 zeros |
| [`exp701_partition_classfield`](code/exp701_partition_classfield/) | p(n) ≡ 0 mod 5, 7, 13 is forced when 2 and 3 split completely in an unramified ℓ-extension of Q(√(1 − 24n)) |
| [`exp702_partition_zeros_writeup`](code/exp702_partition_zeros_writeup/) | the zeros of p(n) mod 5, 7, 13 in the non-square class, a self-contained account |
| [`exp703_spt_classfield`](code/exp703_spt_classfield/) | spt(n) mod ℓ also has forced zeros from the ℓ-class field, in the square class too |
| [`exp704_spt_rank`](code/exp704_spt_rank/) | the class-field rule for spt(n) holds for every ℓ up to 23 and for every class-group shape |
| [`exp705_mock_theta_f`](code/exp705_mock_theta_f/) | zeros of Ramanujan's mock theta coefficients mod ℓ come from small prime factors, not the class field |
| [`exp712_classfield_cut`](code/exp712_classfield_cut/) | where the partition class-field rule stops |
| [`exp713_forced_congruence`](code/exp713_forced_congruence/) | in forced cases, 6·spt(n) + (24n − 1)·p(n) ≡ 0 mod ℓ for ℓ = 11, 17, 19, 23 |
| [`exp714_spt_hecke`](code/exp714_spt_hecke/) | 12·spt(n) + (24n − 1)·p(n) mod ℓ is a Hecke eigenform in the non-square class for ℓ = 11, 17, 19, 29, 31, 37 |
| [`exp715_spt_curves`](code/exp715_spt_curves/) | the spt Hecke eigenvalues mod ℓ are those of an elliptic curve of conductor 6ℓ |
| [`exp716_spt_newspace`](code/exp716_spt_newspace/) | spt mod ℓ carries the Hecke module of the level-6ℓ newspace with Atkin–Lehner signs (−, −, −) |
| [`exp717_spt_alone`](code/exp717_spt_alone/) | spt(n) mod ℓ in the non-square class = level-6ℓ newspace + Eisenstein + level-6 forms of weight ℓ + 3 |
| [`exp718_spt_waldspurger`](code/exp718_spt_waldspurger/) | spt mod ℓ squared is the central L-value of a twist of E_ℓ (Waldspurger mod ℓ) |
| [`exp719_spt_two_curves`](code/exp719_spt_two_curves/) | where the spt family is two curves, spt mod ℓ is a signed sum of both curves' L-value roots |
| [`exp720_spt_square_class`](code/exp720_spt_square_class/) | spt(n) mod ℓ in the square class = Eisenstein + level-6 forms of weight ℓ + 3 (no weight-2 part) |
| [`exp721_mock_theta_hecke`](code/exp721_mock_theta_hecke/) | Ramanujan's mock theta f(q) mod ℓ is a Hecke module of weight-2 forms of level 3ℓ and 6ℓ |
| [`exp722_mock_theta_waldspurger`](code/exp722_mock_theta_waldspurger/) | Ramanujan's mock theta f(q) mod 11 squares to central L-values of twists of the curve 66a |
| [`exp723_mock_theta_two_curves`](code/exp723_mock_theta_two_curves/) | f(q) mod 19 as a signed sum of two curves' L-value roots (conductor 57) |
| [`exp724_mock_theta_selmer`](code/exp724_mock_theta_selmer/) | zeros of mock theta f(q) mod 11 follow the 2-Selmer bound of the twisted curve 66a |
| [`exp725_mock_theta_genus`](code/exp725_mock_theta_genus/) | the 2-Selmer bound predicts exp 705's genus split of f(q) mod 11 zeros |
| [`exp726_mock_theta_tamagawa`](code/exp726_mock_theta_tamagawa/) | Tamagawa factors explain the shortage of f(q) mod 11 zeros at rank 0 |
| [`exp727_mock_theta_sha`](code/exp727_mock_theta_sha/) | Sha and Tamagawa parts of the f(q) mod 11 L-value roots |
| [`exp728_sha_tamagawa`](code/exp728_sha_tamagawa/) | Sha divisibility in quadratic twists falls with the Tamagawa product (37a, 66a) |
| [`exp729_twist_tamagawa_class`](code/exp729_twist_tamagawa_class/) | twist central values depend on the Tamagawa class, not on ω (37a, 66a) |
| [`exp730_sha_size_model`](code/exp730_sha_size_model/) | a size-only model for Sha divisibility in quadratic twists |
| [`exp731_twist_discretisation`](code/exp731_twist_discretisation/) | a discretisation model for twist central values by Tamagawa class |
| [`exp732_rmt_lower_tail`](code/exp732_rmt_lower_tail/) | a random-matrix low tail for twist vanishing by Tamagawa class |
| [`exp736_twists_11a`](code/exp736_twists_11a/) | Tamagawa rounding in quadratic twists of a third curve (11a) |
| [`exp737_11a_mod5_cap`](code/exp737_11a_mod5_cap/) | a class-number congruence mod 5 confines vanishing in 11a twists |
| [`exp738_torsion_gates`](code/exp738_torsion_gates/) | class-number gates in twists of 14a (mod 3) and 26b (mod 7) |
| [`exp739_rank_vanishing`](code/exp739_rank_vanishing/) | vanishing of torsion-curve twists rises with the ℓ-rank of the class group |
| [`exp740_two_gates`](code/exp740_two_gates/) | two gates for vanishing in 11a twists (Tamagawa step and 5-rank) |
| [`exp741_vatsal_gates`](code/exp741_vatsal_gates/) | the class-number gate is Vatsal's Euler-factor congruence (blind test on conductors 35 and 38) |
| [`exp757_l13_fragility`](code/exp757_l13_fragility/) | the class-field rule for p(n) mod ℓ stays exact at ℓ = 13 (Δ in weight 12) |
| [`fetch_lmfdb6.sh`](code/fetch_lmfdb6.sh) | Downloads two LMFDB data pages (18 MB and 21 MB) that are too large to keep here; run `sh code/fetch_lmfdb6.sh` before `exp717` or `exp720` |

Some computations read newform data from the LMFDB (www.lmfdb.org); the URLs are in the computation READMEs. A few use `python-flint` (see `requirements.txt`); with it installed, run the library tests with `SYMPY_GROUND_TYPES=python`.

## Notes on the recorded files

- Output files start with a line `# primelab commit <sha>` naming the commit of the author's private working repository that produced them; those commits are not public. The library copy in `lib/` contains the same functions; changes to it after a run were bug fixes recorded in its README or new options.
- Pre-registration files (`pred*.txt`) were committed before the runs they describe. They are reproduced here with internal cross-references (issue numbers and to-do items of the working notebook) removed; references to other computations by number point to folders in `code/` where those are part of this paper.
- File names keep the computation numbers they were written with, because the scripts refer to one another by name.

## Cite

```bibtex
@unpublished{jiang2026partitioncongruences,
  author = {Jiang, Yindeng},
  title  = {Partition congruences forced by the ℓ-class field of Q(√(1−24n))},
  note   = {Numerical account, December 10, 2026. https://github.com/yindeng/prime-numbers-papers/tree/main/papers/partition-congruences-class-field. Archived at Zenodo, doi:10.5281/zenodo.25105743},
  year   = {2026}
}
```
