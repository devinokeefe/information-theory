# Eight-System Entropy Inequalities and an Integer Retraction onto the Classical Cone

[Paper](unconditional-quantum-entropy-inequalities.pdf) · [LaTeX](main.tex) · [Prior work](PRIOR_ART.md) · [Checks and expected output](CHECKS.md)

First posted 14 December 2026. Revised 15 December 2026. The existing PDF filename is retained for links to the original posting.

**Attribution and scope.** The original paper cited [Peng](https://hexagonmath.org/2612.02058v1), whose concurrent work gives separation at twelve systems and nonpolyhedrality at twenty, even after quotienting by modular functions and taking the closure. Our eight-system laws are unbalanced. We claim no priority for unconditional quantum separation or nonpolyhedrality. The [comparison](PRIOR_ART.md) also credits the earlier classical results of [Franks](https://github.com/brofranks/math/blob/038bfc42fad22190f458a4e66233c69429cdc0ef/information-inequalities/paper/main.pdf), [Chen on containment](https://github.com/Crykkkk/math/blob/3075afae29b43fb649e9905bd6183f7265a6246b/preprints/bag-containment/source/main.tex#L53-L67), [Chen on images](https://github.com/Crykkkk/math/blob/3075afae29b43fb649e9905bd6183f7265a6246b/preprints/universal-images/source/main.tex#L372-L389), [EW](https://github.com/EwigeKlarheit/bag-containment/blob/103d74c2b881206bed229d6fa22b588fb63f375d/PAPER.md#L6-L26) and the [note posted by Jaakkola](https://github.com/ReijoJaakkola/ReijoJaakkola.github.io/blob/8fc5b8b906334d809d98173125695b61a042a1ed/cqc-lean/note.pdf). Those classical decision results can be transferred using the retraction. They are not assumptions of its proof.

## Abstract

We give an infinite family of unconditional linear inequalities for eight quantum systems. The first nonbasic member excludes a table satisfying strong subadditivity and weak monotonicity. Both the closed quantum entropy cone and its dual have nonsemialgebraic three-dimensional linear sections. For any $k$, the closed classical entropy cone on $k$ variables is an exposed face and an integer linear retract of the quantum cone on $3k+1$ systems. The proof uses an identity for the regularized relative entropy of entanglement. Discarding one laboratory of a pure state lowers that quantity by exactly the entropy of the laboratory.

## Main results

* **Eight systems.** The bound $Z\ge0$ and the law at $s=1$ are basic. The first nonbasic member is at $s=2$. It follows from the index-three bound and basic inequalities. Each member with $s\ge3$ is irredundant on the stated section. The primal and dual section results extend to all $n\ge8$, and purification gives a pure-state result from nine systems. The four- through seven-system cases remain open in this paper.
* **Classical retraction.** The integer maps $J,R$ satisfy $R\mathcal Q_{3k+1}=\mathcal C_k$ and $RJ=I$. This lifts an arbitrary classical linear law with extra registers and correction terms. Applying the very same coefficients directly on the original registers can fail.
* **Entanglement.** The pure-state identity concerns the regularization on both sides. The bound on marginal entanglement for each extension uses ordinary quantum relative entropy against fully separable states. Applied to antisymmetric states it gives an unbounded ratio between conditional entanglement of mutual information and squashed entanglement.

## Claims and checks

Each numbered statement received an internal proof review. Separate AI readers worked from the statements and specified inputs without the draft proofs or scripts. An outside review by Claude used its own code on the earlier version. The entries below specify the scope of those checks. Detailed commands and outputs are in the [original checks](CHECKS.md) and [independent calculations](replication/CHECKS.md).

| Claim | Checks and dependencies |
| --- | --- |
| Theorem 3.1 | The pure-state lower and upper bounds and the regularized identity were independently derived. The outside reviewer also re-derived the identity. One-copy equality is not asserted. |
| Lemma 3.2 and Theorem 3.3 | Fresh derivations cover permutation averaging, local continuity and iteration with an independent auxiliary state. The expanded text received a further proof read. Code tests the permutation and chain calculations in 27 small cases. The outside reviewer checked the bound and exact stabilizer examples. |
| Corollary 3.4 | The cost implication and both antisymmetric estimates were re-derived. Numerical checks cover dimensions 2 through 6. The asymptotic consequence uses the proof. |
| Theorem 4.1 and Lemma 4.2 | Statement-only transfer and cutoff derivations. The outside reviewer reported exact stabilizer checks of transfer and its pure-state specialization. |
| Theorem 5.1, Lemmas 5.2–5.3 and Corollary 5.4 | The independent derivation covers product frames, the three-color induction, tightening and the integer correction. The outside review re-derived the lemmas used by Theorem 7.1. |
| Theorem B and Theorem 6.1 | The maps and exposing equalities were independently derived and reviewed outside. Code checks basis identities through $k=4$. |
| Corollary 6.2 and §6.1 | Separate reconstructions of identification and the flagless variant. The latter tests **balanced classical** input laws. No balanced quantum lift is claimed. The outside review read these arguments. |
| Theorem A and Theorem 7.1 | The outside reviewer twice re-derived the original proof. Separate statement-based derivations cover the strengthened rates in (7.5), common subexponential bounds, cutoffs on the modified vector, the truncated stack and all five marginal caps. Two exact certificates check the basic bounds and the deduction of (7.16) from the stronger index-three law. The universal packing estimate is analytic. |
| Proposition 7.2 | A separate exact calculation gives determinant $-1$ in the paper’s order. The exposed-face and repetition arguments were reconstructed. |
| Proposition 7.3 and §7.10 | Independent checks cover definability, growth, irredundancy and the affine inverse. Code tests 87,723 affine inputs at $j=1$, 568,125 discrete seeds at $j=2$, a composite-modulus example at $j=3$ and sparse instances at $j=9$. The large case uses compressed arithmetic. |
| Corollary 7.4 | Separate derivations check the closed three-coordinate image, polarity and injectivity of the dual parametrization. The outside review read the corollary. |

**Outside numerical checks.** The reviewer’s coefficient expansion matched [the table](eight-system-forms.tsv). The excluded example passed 58,975 strong-subadditivity and weak-monotonicity triples. Searches on Haar, sparse and mixed states, qubits, qutrits and mixed dimensions, stabilizers, GHZ, Dicke, Page and holographic examples and classical laws found no violation. The reviewer also reported zero slack in the tested stabilizer identities for (3.4), (3.8), (4.1) and (4.5). These are reports of an outside run. The outside scripts are not included. The new bounds in this revision have separate derivations.

## How the paper was produced

OpenAI Codex and parallel AI agents developed the mathematical arguments, searched the literature, wrote and ran the checks and drafted and revised the paper. The outside model review is distinct from the internal statement-only derivations. Neither is peer review or formal verification.

## Building the paper

Keep the top-level TeX files together. Run the following command there three times to resolve cross-references and produce **main.pdf**.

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
| `inequalities.tex`, `basic-certificates.tex`, `section-figure.tex` | Eight-system inequalities, finite examples, nonsemialgebraic sections of the cone and its dual, and Figure 1 |
| `conclusion.tex`, `references.tex` | Comparison of the two constructions, open questions and bibliography |

Section 6 gives the general retraction onto the classical entropy cone. Section 7 proves the eight-system inequalities using selected estimates from Sections 3 and 5. The guide at the end of Section 1 identifies these estimates for readers going directly to Section 7.

## Evaluating the eight-system inequalities

`eight-system-forms.tsv` is a tab-separated sparse coefficient matrix for the forms G, Z and w_A of Section 7. The first column is a decimal subset mask. Bits 0 through 7 correspond in order to A1, A2, B1, B2, C1, C2, D1, D2. The final column lists the systems in the subset. For example, mask 17 selects A1 and C1. The table contains 32 data rows. Every omitted mask has three zero coefficients.

For each row, multiply the three coefficients by the entropy in bits of the indicated subsystem. Summing each column gives G, Z and w_A. The inequalities of Theorem 7.1 require Z ≥ 0 and

~~~text
(2^s − 1) G + ((s − 2) 2^(s−1) + 1) Z + w_A ≥ 0    for integers s ≥ 1.
~~~

The opening table gives (G, Z, w_A) = (−1, 0, 2). At s = 2 the left side is −1. The table therefore lies outside the closed quantum entropy cone even though it satisfies the basic inequalities.

**Correction terms.** The coefficient table for $G,Z,w_A$ is unchanged. Use (7.2)–(7.3) to evaluate $\epsilon$ and $\Lambda$. In (7.5) replace $G,Z$ by $G-6\Lambda,Z-14\Lambda$. At $s=2$ equation (7.16) gives the stronger lower bound $(208\Lambda+76\epsilon)/5$ on $3G+Z+w_A$. In the expanded expression the coefficient of $\Lambda$ falls from 67 to $127/5$. The outside search at a coefficient of 5.5 is a numerical observation only.
