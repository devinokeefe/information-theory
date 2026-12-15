# The values of quantum channel capacities and entanglement rates

[Paper](values-of-quantum-channel-capacities.pdf) · [LaTeX](src/main.tex) · [Claims and checks](#claims-and-checks) · [Prior art](PRIOR_ART.md) · [Run the checks](CHECKS.md)

**Research manuscript, 15 December 2026.** The manuscript and its programs were produced during an AI research session. Separate AI readers worked from statements, tried to disprove the main reductions and read the connected proofs. These are internal checks. The paper has not been peer reviewed, externally refereed or formally verified.

## Abstract

Which numbers can be the capacity of a single finite quantum channel with rational entries, used repeatedly without memory? For each of quantum, private and classical communication, the answer is every finite nonnegative real that can be approximated computably from below. The private and classical rates can be equal to the **same** prescribed number while the quantum capacity is smaller than an arbitrary positive tolerance. For bipartite states, one-way distillable entanglement and one-way secret key have the same range. Entanglement cost instead has the range of finite nonnegative reals that can be approximated computably from above. A separate construction realizes all the classical values using random Weyl displacements with rational probabilities.

## Main theorems

A **left-c.e.** number is the limit of a nondecreasing computable sequence of rationals. A **right-c.e.** number is the limit of a nonincreasing one. Either class includes noncomputable numbers. We state rates in nats. The same ranges hold in bits. The channels are memoryless and the communication capacities are unassisted, with vanishing error. The Choi matrices and the bipartite density matrices have real rational entries, subject to the separate basis convention for the Weyl result.

| Result | Exact range and restrictions |
|---|---|
| Theorem 1.1(i) | Quantum capacity Q realizes all nonnegative left-c.e. numbers. For every R > 0 a fixed pair of dimensions works throughout [0,R]. |
| Theorem 1.1(ii) | Classical and private capacity realize that same range, even with C = P = x and Q < γ on **one channel** for any γ > 0. One choice of dimensions suffices for zero and any compact interval of positive x at fixed γ. The bound does not assert Q = 0. |
| Theorem 1.2 | One-way distillable entanglement and one-way key separately realize all nonnegative left-c.e. values. Entanglement cost realizes all nonnegative right-c.e. values. Dimensions can be fixed on [0,R]. For key, one can also require one-way distillable entanglement below any positive tolerance. |
| Theorem 1.3 | The classical range holds for unflagged random Weyl displacements on seven-level systems with rational probabilities. A second construction permits a single common change of input and output basis yielding a real rational Choi matrix. The standard Weyl basis alone gives no such guarantee. Fixed dimension suffices on compact positive intervals, and cannot suffice throughout [0,R]. |
| Theorem 14.2 | Every sufficiently large right-c.e. number occurs as regularized minimum output entropy and as regularized minimum pure entanglement on a rational projection range. The normalized projection has that entanglement cost. No full small-value range for these two minima is claimed. |

These are existence results. A finite prefix of the desired number and sufficiently large fixed constants are chosen in the proof. Even for a fixed interval the dimensions may be enormous. There is no claimed uniform procedure mapping an arbitrary one-sided description of a number to a channel table. No script constructs such a table.

## Dependencies and reading guide

The argument uses two companion papers. The section and theorem numbers below refer to their 15 December 2026 versions.

* *Noncomputable capacities of a single quantum channel*, 164 pages, folder `one-channel-capacities`. We use the Weyl expectations, the inverse and projection estimates of Parts III–V, the rank and comparison arguments, and the compilation of finite permutation tests. In particular the changed experiment in Section 6 uses the hypotheses and intermediate estimates of the earlier inverse proof. The numerical capacity values in the earlier paper are insufficient on their own.
* *The values of finite nonlocal games with independent uniform questions and binary answers*, 52 pages, folder `values-of-nonlocal-games`. Sections 2–3 and Appendix A supply the verifier and the tracial equations. This paper uses the signed witnesses in the proof of [Bowen, Chapman and Vidick, Theorem 4.36](https://arxiv.org/abs/2501.00173v1).

Section 2 explains why prescribing initial digits suffices even when they cannot be found uniformly from a one-sided name. Sections 3–5 construct one finite list of permutation tests that works for all prefixes. Sections 6–8 give the entropy estimate with a tunably small constant term, using the fixed-channel companion and the martingale convexity inequality of [Ricard and Xu](https://arxiv.org/abs/1405.0431v4). Sections 9–10 use a different split of the random displacements to control coherent information exactly. Sections 11–12 bound arbitrary coherent input superpositions in the joint classical and private construction. Section 13 gives a separate Weyl realization. Section 14 passes to states with local spectral labels.

The nearest earlier numerical spectra include the [automaton and memory-channel results](https://doi.org/10.5281/zenodo.24617126) and [stationary quantum links](https://doi.org/10.5281/zenodo.25167150) of Douglas and Mghirbi. The present rates come from tensor powers of the same finite map with no retained state. Uniform hardness, particular noncomputable channels, equality at special rates and delayed additivity failures all have prior examples. [PRIOR_ART.md](PRIOR_ART.md) distinguishes these statements and lists the proof inputs.

## Claims and checks

“Reconstruction” means a separate reader derived the indicated step before inspecting the proposed proof. The later connected reading checked the interfaces between steps. No entries refer to an outside pass on this manuscript.

| Claim | Internal evidence | Scope and dependencies |
|---|---|---|
| 1.1(i), 9.1–9.3, 10.1–10.2 | Separate derivations of the entropy of the dual twirl, projected stabilizer intersections, conditional entropy interpolation and equality on matched inputs. Integrated review and finite branch and rank tests. | Uses the comparison proposition and the particular bridge law in Section 8. Zero is included without a positive minimum activation probability. |
| 1.1(ii), 11.1–11.4 | Independent proof of the controlled swap purity bound and repeated-block cutoffs. Phase, partial trace, collision and coherent two-site tests. | The zero mode resets within the allowed output space for each flag. A uniform reset on padded, unused failure labels can violate the claimed rate. A negative control reproduces this. |
| 12.1–12.2 | Independent proof of the partial environment purity bound, the two truncations and averaging the displacement tables. Checked the joint key support and the coherent-information converse. | Uses a finite additional input and public random table. Their sizes may depend on the desired tolerance. |
| 1.2, 14.1–14.2 and Corollary 14.3 | Separate transfer derivations and a connected reading of both Choi reductions, the rational isometry, displacement ensembles and both directions of the flag simulation using forward communication. Exact small projector and marginal tests. | Uses the per-copy one-way coding formulas, purifying Eve and the regularized entanglement of formation formula. Theorem 14.2 concerns a tail of the range. |
| 1.3, 13.1–13.2 and Proposition 13.3 | Independent reconstruction of fixed-size flag splitting and cyclotomic descent. Checked Gram matrices and normalization for all orbit types, and the small-rate obstruction. | The obstruction uses unitality and covariance. It leaves unrestricted channels open at fixed dimensions near zero. |
| 2.1–2.2, 3.1–3.2, 4.1–4.2, 5.1–5.2 | Statement-based verifier, interpreter and score checks, a second full reading of the chain, and finite tests of signed columns, local counts, address separation and both cut directions. | Requires the specified compression and tracial-list inputs. Finite examples do not run a universal verifier. |
| 6.1–6.4, 7.1–7.2, 8.1–8.2 | Independent reconstruction of the altered row dimension, list and marginal bounds, contraction and positive charge. Additional review followed the two scales of the inverse proof and checked the counting exponents. Rank and activation checks included. | Uses the earlier fixed-scale inverse and comparison machinery. The uniform-in-length estimates, large-dimension limits and all spectral truncations are analytic. |

## Reproduction

Use [CHECKS.md](CHECKS.md) for the five Python commands and their expected output. They require only the standard library. For the paper, use pdfLaTeX with the packages in [style.tex](src/style.tex) and run from the folder containing this README.

```sh
cd src
pdflatex -no-shell-escape -halt-on-error main.tex
pdflatex -no-shell-escape -halt-on-error main.tex
pdflatex -no-shell-escape -halt-on-error main.tex
```

The bibliography is in the source. The resulting paper is `src/main.pdf`. TeX installations can differ in fonts, pagination and binary hashes.
