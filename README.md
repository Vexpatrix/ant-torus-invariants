# Affine invariants and exact recurrence scales for Langton's ant on a torus

**Daniel Duncan** · Independent Researcher · ORCID [0009-0007-4983-5980](https://orcid.org/0009-0007-4983-5980) · [Research website](https://danielduncanresearch.com/)

[![Zenodo DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24489039.svg)](https://doi.org/10.5281/zenodo.24489039) · [CC BY 4.0](LICENSE)

**Keywords** · Langton's ant, conserved quantities, reversible permutations, binary matrices, combinatorics, cellular automata, affine invariants

[Paper (PDF)](ant-torus-invariants.pdf) · [LaTeX source](ant-torus-invariants.tex) · [Verification files](anc/README.txt)

## Abstract

On a finite rectangular torus, Langton's ant preserves row and column parities with corrections for the ant's position and heading. I classify all affine invariants with coefficients in any abelian group by closing a local charge potential around both periodic directions. On even-by-even boards, checkerboard complementation reduces the blank state's invariant class to binary matrices with prescribed margins modulo four. Exact counts of this class and its time-symmetric states give a recurrence reference scale without orbit simulation. On the 10 × 10 torus the scale is approximately 7.1891 × 10<sup>11</sup> steps. I independently reproduce Harris's reported blank period of 150 192 928 160 steps. A 24-step orbit in the blank invariant class on every even m × 6 torus with m ≥ 6 illustrates what the invariants leave undetermined.

## Main results

**Theorem 1.** For an m × n torus (m, n ≥ 2) and any abelian group G, the group I<sub>G</sub> of affine invariants is isomorphic to

I<sub>G</sub> ≅ G<sup>c</sup> ⊕ G[4]<sup>r − c</sup> ⊕ G[2]<sup>s</sup>,

where the G<sup>c</sup> terms are constants on the connected components of the move graph on positions and headings, and in particular I<sub>ℤ/4</sub> ≅ (ℤ/4)<sup>r</sup> ⊕ (ℤ/2)<sup>s</sup>. The exponents are given below.

| Side lengths | c | r | s |
| --- | --- | --- | --- |
| Both odd | 1 | 2 | m + n − 2 |
| m even, n odd | 1 | n + 1 | m − 1 |
| m odd, n even | 1 | m + 1 | n − 1 |
| Both even | 2 | m + n − 1 | 2 |

**Proposition.** For every even m ≥ 6, the invariant fibre of the north-facing blank state on m × 6 contains a half-turn symmetric state of reduced period 24.

## Reproducing the verification

Python 3.10 or newer and Node.js. The archived checks used Python 3.14.2 and Node.js 24.13.0. The Python scripts use the standard library.

Run from the repository root.

```sh
cd anc
python -B count_blank_class.py 10 10 --check
python -B count_blank_class.py 12 12
python -B verify_ant.py
python -B orbit_distribution.py
```

The verifier reports 151 checks and ends with `ALL PASSED`. The 12 × 12 count took about two seconds in the recorded check. For a short Node.js check, run `node ant.js blank 4 6 696` inside `anc/`.

The [saved 10 × 10 run](anc/blank-10x10.json) reports reduced and full periods of 150,192,928,160 steps in 1,561.883 seconds. To repeat it, run `node ant.js blank 10 10 150192928160` inside `anc/`.

## Repository contents

| File | Contents |
| --- | --- |
| [ant-torus-invariants.pdf](ant-torus-invariants.pdf) · [ant-torus-invariants.tex](ant-torus-invariants.tex) | Manuscript and LaTeX source |
| [anc/count_blank_class.py](anc/count_blank_class.py) | Exact blank-class counts and recurrence scales, with direct enumeration checks on small tori |
| [anc/verify_ant.py](anc/verify_ant.py) | Checks of the invariant formulas, counts, and short orbits |
| [anc/orbit_distribution.py](anc/orbit_distribution.py) | Small-board orbit histograms and width-and-back walks |
| [anc/ant.js](anc/ant.js) | Blank-state simulator and exact period replay |
| [anc/blank-10x10.json](anc/blank-10x10.json) | Saved 10 × 10 period calculation |
| [anc/README.txt](anc/README.txt) | Detailed verification instructions |

## Citation

Cite the [Zenodo version of the manuscript](https://doi.org/10.5281/zenodo.24489039). Verification code and data are also covered by [CC BY 4.0](LICENSE).

```bibtex
@misc{duncan2026langtonant,
  author       = {Duncan, Daniel},
  title        = {{Affine invariants and exact recurrence scales for Langton's ant on a torus}},
  year         = {2026},
  month        = nov,
  publisher    = {Zenodo},
  doi          = {10.5281/zenodo.24489039},
  url          = {https://doi.org/10.5281/zenodo.24489039},
  keywords     = {Langton's ant, conserved quantities, reversible permutations, binary matrices, combinatorics, cellular automata, affine invariants},
  copyright    = {Creative Commons Attribution 4.0 International}
}
```

## Related work by the author

[Recovering Oriented Window Counts on Circular Words](https://github.com/Vexpatrix/recovering-oriented-window-counts)
