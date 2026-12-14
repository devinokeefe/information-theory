# Universal Sections and Noncomputable Optima for Entropy Inequalities

Anonymous manuscript and reproducibility supplement, 14 December 2026.

## Building the paper

Extract this archive into its own directory. From that directory run the following command three times to produce **main.pdf** with resolved cross-references.

~~~text
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error main.tex
~~~

The manuscript uses the AMS article class (amsart), Latin Modern, the AMS math packages, mathtools, array, booktabs, needspace, enumitem, geometry, xcolor, microtype, hyperref and bookmark. The test build used pdfTeX 1.40.28 with MiKTeX 25.12. Pagination can vary with fonts and package versions. The bibliography is in **references.tex**. No BibTeX, Python, external graphics, network access or shell escape are needed to compile the manuscript.

## Reading and checking the arguments

The paper compiles independently. It uses two mathematical inputs proved in companion manuscripts. Section 2 states the needed results and records the extra properties of the witnesses and the marginal estimate for the retraction. The classical results can be checked without the quantum companion.

| File | Contents |
| --- | --- |
| main.tex, style.tex, notation.tex | Document structure, typography, notation and PDF metadata |
| introduction.tex | Overview, numerical results and disclosure |
| inputs.tex | Entropy cones, the two inputs and the reduction for quantum validity |
| laws.tex | Uniform selection of enumerable sets, exact images, sections, definability, ranks and stabilizer states |
| optimization.tex | Normalized costs, support functions, noncomputable values, attainment and certifying weights |
| conclusion.tex | Open questions |
| references.tex | Bibliography, including both companion manuscripts |

The first input is Theorem 2.1 of *Undecidability of Linear Information Inequalities and Bag Containment*. The end of its Section 2 gives witnesses over other fields. Its Theorem 3.1 supplies the explicit classical arity. The second input is Theorem 6.1 of *Unconditional Quantum Entropy Inequalities and the Classical Entropy Cone*, with the bound after (5.1) and the correction in (5.16). Both companion manuscripts accompany this paper as separate files in the collection.

## Optional arithmetic checks

Python 3.10 or later with the standard library suffices. Run with assertions enabled.

~~~text
python -I -S -B check_bounds.py
~~~

This checks entropy identities for the simulation and both normalizations, error budgets, selector and program penalties, the formula for the two fixed costs, finite population recurrences and 81 rational tests of the support grid criterion. Some calculations concern the underlying simulation estimates in the first companion. All arithmetic is exact. These checks illustrate the constructions. They do not prove the general theorems or certify a noncomputable value.

## Disclosure

OpenAI Codex and parallel AI agents were used extensively in developing the results and proofs, searching the literature, writing the manuscript, implementing the checks and conducting critical reviews. These reviews were AI-assisted. Neither external peer review nor formal verification is claimed.
