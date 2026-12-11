# A boundary term in the Hardy–Littlewood model of Goldbach's variance

*Proof sketch (3 pp.), November 4, 2026.* Author: Yindeng Jiang.

Identifies the four-point term B that accounts for the shortfall of the centred variance of Goldbach counts below the pair formula, shows it is a Montgomery–Soundararajan-type boundary term, and derives its asymptotics with explicit constants.

**Status.** Proof sketch; not refereed.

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
| [`exp173_two_prime_wobble`](code/exp173_two_prime_wobble/) | The two-prime wobble — exp 171's consistent formula predicts prime pairs across shifts with no fitted constant; Goldbach sits a steady 11% below it |
| [`exp197_exact_centring`](code/exp197_exact_centring/) | Goldbach's shortfall survives exact per-N centring over Z: with each count centred on its exact Hardy–Littlewood mean given which primes divide N, and the model built the same way, the Goldbach–pairs gap is 0.021 ± 0.005… |
| [`exp207_parallelogram_count`](code/exp207_parallelogram_count/) | Prime parallelograms in Goldbach's shortfall region. Raw counts fit Hardy–Littlewood's 4-point law to 3·10⁻⁴, far too coarse to see the deficit (4·10⁻⁶ of the count). In the centred count, HL's own 4-point structure at the… |
| [`exp208_second_band`](code/exp208_second_band/) | Second band for exp 207's centred parallelogram count (N = 2–4·10⁶). HL's k-resolved 4-point law fits the upper region (remainder −0.0008 ± 0.0012, registered "fits"); combined over both bands −0.0018 ± 0.0009 ("undecided").… |
| [`exp210_b_zdepth`](code/exp210_b_zdepth/) | exp 207's 4-point correction $B$ against centring depth $z$ at two heights: the height dependence crosses from falling ($z=7$, ratio 0.917 ± 0.007) to rising ($z=31$, 1.108 ± 0.009), so exp 209's flat $z=13$ is a crossing… |
| [`exp211_b_asymptotic`](code/exp211_b_asymptotic/) | how exp 207's 4-point correction $B$ depends on $N$, on paper. It is a Montgomery–Soundararajan-type secondary term: $B\cdot\mathrm{diag}/2N^2 = (\tfrac38\ln2+\alpha_\Phi(z))\ln N+\beta(z)$, with $\alpha_\Phi$ small and… |
| [`exp212_b_cent197`](code/exp212_b_cent197/) | exp 207's 4-point correction $B$ in exp 197's exact per-N centring. Same law as exp 211 with no centring depth ($B\cdot\mathrm{diag}/2N^2=\tfrac38\ln2\cdot\ln N-0.339$; diagonal profile identically zero), so $B$ is past its… |
| [`exp213_b_proof`](code/exp213_b_proof/) | exp 211's law for $B$ as a proof sketch. The $-0.002$ offset was a missed boundary term (now derived and confirmed at new depths), the Mellin step is made precise with remainder $O(N^{-1/4+\varepsilon})$, and the reduction to… |

## Notes on the recorded files

- Output files start with a line `# primelab commit <sha>` naming the commit of the author's private working repository that produced them; those commits are not public. The library copy in `lib/` contains the same functions; changes to it after a run were bug fixes recorded in its README or new options.
- Pre-registration files (`pred*.txt`) were committed before the runs they describe. They are reproduced here with internal cross-references (issue numbers and to-do items of the working notebook) removed; references to other computations by number point to folders in `code/` where those are part of this paper.
- File names keep the computation numbers they were written with, because the scripts refer to one another by name.

## Cite

```bibtex
@unpublished{jiang2026goldbachvarianceboun,
  author = {Jiang, Yindeng},
  title  = {A boundary term in the Hardy–Littlewood model of Goldbach's variance},
  note   = {Proof sketch, November 4, 2026. https://github.com/yindeng/prime-numbers-papers/tree/main/papers/goldbach-variance-boundary-term. Archived at Zenodo, doi:10.5281/zenodo.25105743},
  year   = {2026}
}
```
