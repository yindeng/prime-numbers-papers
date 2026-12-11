# Reflection and translation symmetries of consecutive primes in residue classes: gap distributions and triples up to 10¹³

*Paper draft (3 pp.), November 12, 2026.* Author: Yindeng Jiang.

The Lemke Oliver–Soundararajan reflection symmetry written out gap by gap as a conditional proposition, its forms for composite moduli and for triples, and tests to 10¹³.

**Status.** Draft; conditional and numerical; not refereed.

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
| [`exp255_mirror_gaps`](code/exp255_mirror_gaps/) | the mirror symmetry of consecutive primes holds for gap lengths. The mean gap after primes ≡ a equals the mean gap before primes ≡ −a to 10⁻⁵ relative at 10¹², although forward gaps differ by class by up to 3 |
| [`exp256_mod4_tilt`](code/exp256_mod4_tilt/) | exp 255's mod-4 tilt is not real. On fresh primes in (10¹², 10¹³], 1→1 gaps and 3→3 gaps have the same mean length (z = −1.0), and the gap-length mirror holds again |
| [`exp262_mirror_proof`](code/exp262_mirror_proof/) | the mirror symmetry of consecutive primes follows from Hardy–Littlewood gap by gap, as does a translation by multiples of rad(q). Both are already in Lemke Oliver–Soundararajan's derivation (§2 and Conjecture 1.6); this note… |
| [`exp263_mirror_identities`](code/exp263_mirror_identities/) | whole gap distributions of consecutive primes obey the mirror (a,b) ↔ (−b,−a) and the shift by multiples of rad(q); consecutive triples obey the mirror with their two gaps swapped. All pass to 10¹², while the control… |

## Notes on the recorded files

- Output files start with a line `# primelab commit <sha>` naming the commit of the author's private working repository that produced them; those commits are not public. The library copy in `lib/` contains the same functions; changes to it after a run were bug fixes recorded in its README or new options.
- Pre-registration files (`pred*.txt`) were committed before the runs they describe. They are reproduced here with internal cross-references (issue numbers and to-do items of the working notebook) removed; references to other computations by number point to folders in `code/` where those are part of this paper.
- File names keep the computation numbers they were written with, because the scripts refer to one another by name.

## Cite

```bibtex
@unpublished{jiang2026mirrorsymmetryprimeg,
  author = {Jiang, Yindeng},
  title  = {Reflection and translation symmetries of consecutive primes in residue classes: gap distributions and triples up to 10¹³},
  note   = {Paper draft, November 12, 2026. https://github.com/yindeng/prime-numbers-papers/tree/main/papers/mirror-symmetry-prime-gaps. Archived at Zenodo, doi:10.5281/zenodo.25105743},
  year   = {2026}
}
```
