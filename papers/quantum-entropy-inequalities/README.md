# Unconditional Quantum Entropy Inequalities and the Classical Entropy Cone

Anonymous manuscript and reproducibility supplement, 14 December 2026.

## Building the paper

Keep all files in one directory. Run the following command there three times to resolve cross-references and produce **main.pdf**.

~~~text
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error main.tex
~~~

The manuscript uses the AMS article class (amsart), Latin Modern, the AMS math packages, mathtools, array, booktabs, needspace, enumitem, geometry, xcolor, microtype, hyperref and bookmark. The figure uses TikZ. A current TeX Live or MiKTeX installation with these packages suffices. The test build used pdfTeX 1.40.28 with MiKTeX 25.12. Pagination may vary with fonts and package versions.

The bibliography is in `references.tex`. Compilation requires no Python, BibTeX, external graphics, shell escape or network access once the TeX packages are installed.

## Reading the source

| Files | Contents |
| --- | --- |
| `main.tex`, `style.tex`, `notation.tex` | Document structure, typography, notation and PDF metadata |
| `introduction.tex`, `basics.tex` | Theorems A and B, guide to the proofs, disclosure, conventions for cones, purification and relative entropy |
| `entanglement.tex`, `transfer.tex` | Pure-state identity for regularized relative entropy of entanglement, bounds for extensions and transfer between partitions |
| `extraction.tex`, `faces.tex` | Classical extraction, integer retraction and exposed faces |
| `inequalities.tex`, `section-figure.tex` | Eight-system inequalities, finite examples, nonsemialgebraic sections of the cone and its dual, and Figure 1 |
| `conclusion.tex`, `references.tex` | Comparison of the two constructions, open questions and bibliography |

Section 6 gives the general retraction onto the classical entropy cone. Section 7 proves the eight-system inequalities using selected estimates from Sections 3 and 5. The guide at the end of Section 1 identifies these estimates for readers going directly to Section 7.

## Evaluating the eight-system inequalities

`eight-system-forms.tsv` is a tab-separated sparse coefficient matrix for the forms G, Z and w_A of Section 7. The first column is a decimal subset mask. Bits 0 through 7 correspond in order to A1, A2, B1, B2, C1, C2, D1, D2. The final column lists the systems in the subset. For example, mask 17 selects A1 and C1. The table contains 32 data rows. Every omitted mask has three zero coefficients.

For each row, multiply the three coefficients by the entropy in bits of the indicated subsystem. Summing each column gives G, Z and w_A. The inequalities of Theorem 7.1 require Z ≥ 0 and

~~~text
(2^s − 1) G + ((s − 2) 2^(s−1) + 1) Z + w_A ≥ 0    for integers s ≥ 1.
~~~

The opening table gives (G, Z, w_A) = (−1, 0, 2). At s = 2 the left side is −1. This excludes the table from the closed quantum entropy cone even though it satisfies the basic inequalities.

## Optional finite checks

Use Python 3.10 or later with the standard library. The test run used Python 3.12.10. Run the following command from the source directory.

~~~text
python -I -S -B run_checks.py
~~~

The launcher runs each script in a fresh isolated interpreter with assertions enabled. It stops at the first failure and compares the full output table from `check.py --terms` with `eight-system-forms.tsv`. A successful run prints “Distributed coefficient table matched.” and ends with “All finite checks passed. These checks do not prove the general theorems.”

| Script | Scope |
| --- | --- |
| `check_faces.py` | Retraction identities on a basis and identifications of subsystem cuts for the flagged and four-copy constructions at k = 1, 2, 3, 4 |
| `check.py` | Entropy identities, conditional-copy recurrence, Zhang–Yeung comparison, truncation and packing exponents, the opening table and its pure lift, face dimension, balance, section decompositions, Figure 1 intersections and finite irredundancy examples |
| `check_encoding.py` | Affine encoder at j = 1 over GF(256), all 513 tag pairs, a zero word, 170 basis words and a dense word per pair, matrix minors and support-size identities |

To regenerate the coefficient table separately, run the command below. The table goes to standard output and progress messages go to standard error.

~~~text
python -I -S -B check.py --terms
~~~

The scripts check finite instances and arithmetic. The affine encoding test checks decoding and counting at the first instance. The growth argument uses a sequence of instances. The proofs in the paper are independent of the scripts.

## Disclosure

OpenAI Codex and parallel AI agents were used extensively in developing the results and proofs, searching the literature, writing the manuscript, implementing the checks and conducting critical reviews. These reviews were AI-assisted and do not constitute external peer review or formal proof verification.
