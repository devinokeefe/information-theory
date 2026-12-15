# Joint values of nonlocal games and pairs of norms in free group algebras

[Paper](joint-values-of-nonlocal-games.pdf) · [Source](src/main.tex) · [Prior art](PRIOR_ART.md) · [Numerical checks](CHECKS.md) · [Lean source checks](SOURCE_CHECKS.md)

**Research manuscript, 15 December 2026.** The paper and programs were produced during an AI research session. Separate AI readers reconstructed the principal mathematical steps from their statements, tested finite instances and read the assembled argument. The new arguments have not been formally verified or peer reviewed. There has been no outside referee pass on this paper.

## Abstract

How much can the four optimal scores of one finite two-player game differ? Except at zero, the answer is determined by the order of the scores, rationality at the two ends and opposite one-sided computability conditions in the middle. Every allowed quadruple occurs with independent uniform questions and a symmetric win-or-lose rule. Each quantum score considered separately can be prescribed using only two answers. The same pair of one-sided conditions describes two norms of one rational square over the direct product of two free groups and two trace extrema of one rational square over a single free group.

## Results

**Theorem 1.1** concerns, in order, classical play, finite-dimensional tensor strategies, commuting-operator strategies and nonsignalling tables. The joint range is the all-zero quadruple together with

\[
0<r\le\alpha\le\beta\le t\le1,\qquad
r,t\in\mathbb Q,\quad
\alpha\text{ lower semicomputable},\quad
\beta\text{ upper semicomputable}.
\]

One symmetric game with a common finite question set and a finite answer alphabet realizes each quadruple. For positive targets the game requires exactly matching answers on equal questions. Synchronous strategies realize the endpoints. A matrix tracial strategy approaches the finite tensor optimum, and a tracial strategy attains the commuting optimum. The upper bounds allow arbitrary measurements in each model.

**Theorem 1.2** gives the corresponding individual ranges for binary answers. One game can have both quantum values equal to any prescribed computable number in the unit interval. The joint four-value theorem allows more answers. With binary answers independent guessing already guarantees at least one quarter of the nonsignalling value.

**Theorem 1.3** uses the free group $F_2$ on two generators. Each of the following pairs ranges over $(0,0)$ and all $0<\alpha\le\beta<\infty$ with the same one-sided computability conditions.

* The minimal and maximal tensor norms of $g^*g$ for $g\in\mathbb Q[F_2\times F_2]$, using the two **full** group algebras.
* The supremum over normalized matrix traces and the maximum over all tracial states of $g^*g$ for $g\in\mathbb Q[F_2]$. Matrix traces here are evaluated after finite-dimensional unital representations.

Both constructions can use positive contractions when $\beta\le1$. One fixed square can have two noncomputable values. Realization is existential. The proof selects a finite prefix of a one-sided real and uses sufficiently large constants. It does not supply an algorithm producing the game or polynomial uniformly from arbitrary descriptions of the two cuts.

## What the proof uses

The companion *The values of finite nonlocal games with independent uniform questions and binary answers* is the 52-page manuscript distributed as `values-of-nonlocal-games`. Its Sections 3–8 supply the finite system, weighted equations, word readout and Bell construction. The finite tensor assertion alone already appears there. The present manuscript gives the changes for the commuting model and for a common computable value.

The uniform games in Section 2 use a [fixed revision of the MIPRE formalization](https://github.com/vidick/MIPRE-formalization/tree/5926bdff5db621f44682a101007ef2fe3ae8d970). Its precise completeness, soundness, sampler and cost statements matter. Merely knowing the two complexity equalities would leave missing hypotheses. The same revision supplies tracial density and tensor repetition. The required density allows general finite tracial von Neumann algebras, without any assumption of approximation by matrices. The section choices, three-language construction and subsequent reductions are mathematical proofs in this paper.

## Claims and checks

All passes in the table are internal. “Independent” denotes a separate AI reconstruction before seeing the proposed proof of the specified step. The checks cover finite identities and include negative controls. They do not establish universal estimates by experiment.

| Claim | What was checked | What remains an input |
|---|---|---|
| Theorem 1.1, simultaneous values | Independent derivation of all eight equality patterns, separate reconstruction of the binary conversion and tag bound, and connected proof review. Exact square-game, parity, mask and adaptive-choice tests. | The three section constructions and free repetition. Arbitrary answer size is allowed. |
| Theorem 1.2, binary values | Independent finite and tracial derivations. A second derivation checked modular thresholds, uniform row and column sums and the diagonal loss. | Theorem 4.1. Finite tensor optima need only be approached. |
| Theorem 1.3, both pairs | Independent square and word constructions and connected review. Tests of effect inequalities, polar decompositions, singular columns and word traces. | Theorem 1.1 with tracial witnesses. The two pairs are realized in their respective rings. |
| Theorem 2.1, three verifier rows | Independent reconstruction of the two searches and extraction of the input. The pinned code declarations, tree paths, seed maps, support and cost conventions were checked. | The specified compressor, its cost theorems and the pre-existing verifier construction. |
| Lemmas 2.2 and 2.3 | Checked the density and repetition statements against the imported declarations and the model identifications in the paper. | External results. Only the free uniform case of repetition is needed. |
| Theorem 3.1, tracial systems | Independent reconstruction of the corner and commuting repairs. Conditional fibres, Pauli corrections and supported versus unsupported edges were tested. | Theorem 2.1. The trace on an amplification is specified separately from the normalized corner trace. |
| Theorem 4.1, Bell bound | Independent reconstruction of the weighted transfer. The complete review checked the reused companion estimates, cut directions, polynomial losses and passage to arbitrary commuting strategies. Finite spectral cuts, carry identities and dilations were tested. | Theorem 3.1, tracial density and the weighted construction in the companion. Continuous spectra and infinite digit limits are treated analytically. |
| Lemmas 5.1, 6.1, 7.1 and 7.2 | Separate proofs and finite checks of the cyclic masks, abstention bound, two-generator evaluation and conversion of a column into one square. | The estimates are proved in the text. The finite examples do not bound the required dimensions in general. |

## Reproduction

From the root of this folder, run the four Python commands in [CHECKS.md](CHECKS.md) for the finite checks. The two Lean files, their expected results and the distinction between local elaboration and rebuilding the upstream project are documented in [SOURCE_CHECKS.md](SOURCE_CHECKS.md).

For the paper use pdfLaTeX with the packages listed in [style.tex](src/style.tex). The bibliography is in the source. Run these commands from the paper folder.

```sh
cd src
pdflatex -no-shell-escape -halt-on-error main.tex
pdflatex -no-shell-escape -halt-on-error main.tex
pdflatex -no-shell-escape -halt-on-error main.tex
```

The resulting `src/main.pdf` is the paper. Fonts and TeX versions can affect pagination and file hashes.
