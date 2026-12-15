# A two-user interference channel with noncomputable capacity

[Read the paper](interference-channel.pdf) · [LaTeX source](src/main.tex) · [The channel](instance/channel.py) · [Prior work](PRIOR_ART.md) · [Reproduce the checks](CHECKS.md)

## Abstract

We give a fixed pair of maps between finite alphabets for which the sum capacity and the largest equal rate of a two-user interference channel each have the Turing degree of the halting problem. Both values agree for zero error, vanishing maximal error and vanishing average error. We determine a common boundary arc whose interior points are exposed. No finite grouping of channel uses makes the Han–Kobayashi region exact, even for the sum rate. The first grouping that achieves a gap at most $2^{-j}$ eventually exceeds every total computable function of $j$.

Two ingredients allow this construction. We combine a sequence of sofic values of subgroup tests into one bounded local score on finite permutation actions. We then show that one permutation of bit positions matches the masks used to select subwords, with expected disagreement bounded linearly in the entropy loss. Its action on a finite forest implements the permutations required by the score. The channel itself acts separately at each use.

## What is fixed

Two independent senders each have their own receiver. The channel is deterministic and memoryless. There is no feedback, shared state or communication between senders. [Section 6.1](src/channel.tex) and [Appendix A](src/spec.tex) give the two output maps. The alphabet is large. A first-sender letter includes two binary strings of length 354,762, and a second-sender letter selects 10,200 positions in each. The [one-use implementation](instance/channel.py) uses finite rules to process a letter without enumerating the whole alphabet.

The capacity formula involves a noncomputable real $\mathcal V\in[0,1]$. No channel entry depends on an approximation to that number. For each of the three closed rate regions $\mathcal C$, the paper gives computable constants $A,B,\delta$ with $\delta>0$ such that

$$
\max_{(R_1,R_2)\in\mathcal C}(\lambda R_1+R_2)
=\lambda(A+\delta\mathcal V)+B+\log_2(1+2^\lambda),
\qquad 1\le\lambda\le4.
$$

Here $h_2$ denotes binary entropy in bits. The boundary points on this arc are $(A+\delta\mathcal V+p,B+h_2(p))$ for $2/3\le p\le16/17$. The left endpoint maximizes the sum. The point where the two rates coincide gives the largest common rate. No finite code has a rate pair exactly on this arc. The paper leaves equality of the full regions away from the arc open. It makes no strong converse claim at fixed positive error.

For any fixed computable weight $\lambda$ in the displayed interval, or for the common rate, **every uniformly computable sequence of lower estimates eventually has error larger than any prescribed effectively null sequence**. For an effectively null sequence of nonnegative errors one can compute, for each requested tolerance, a cutoff beyond which all errors are below that tolerance. In particular this rules out an effective rate of convergence for either the normalized Han–Kobayashi optima or the finite zero-error optima. Both sequences converge along all block lengths. The proof requires no monotonicity.

## Claims and checks

The [statements of Theorems 1.1 and 1.2](src/introduction.tex) are on page 2. The table links to their proofs and to each subsequent assertion. The middle column describes the mathematical reviews. The programs in the last column test finite examples and calculations. They cannot certify asymptotic statements or oracle reductions.

| Claim | What the mathematical review examined | Reproducible finite evidence |
| --- | --- | --- |
| [Theorem 1.1](src/channel.tex) · one channel, three error criteria | Average-error converse, zero-error selectors, support and common-rate inversion | [33,825 binary matrices against all 32 selectors](checks/check_selector.py) and [16 decoding blocks](checks/check_roundtrip.py) |
| [Theorem 1.2](src/grouping.tex) · convergence and block lengths | Seven inequalities, auxiliary sizes, approximate finite codes, equalization, repetition and padding | [Split-rate feasibility at 21,114 vertices from 7,096 small laws](checks/check_hk.py). Convergence and the eventual bound are analytical. |
| [Theorem 2.1](src/score.tex) · one local score | Game promise, repeated questions, all supported edges, duration and signal counts, recovery of the summands | [14,049 small permutation actions](checks/check_reduction.py), [positive score by multiplicities](checks/check_truncation.py), [8,192 control rows and perturbed witnesses](checks/check_score.py), [independent query counts](checks/counts.cjs) |
| [Corollary 2.2](src/score.tex) · one Boolean test | Converting colours to fixed points and preserving a known affine relation through the changes of alphabet | [Marked cycles and 70,245 three-generator configurations](checks/check_compiler.py) |
| [Lemma 3.1](src/metric.tex) · one mask permutation | Entropy inequalities and uniform versus pointwise approximation | [786,432 mask comparisons and a test of all four-bit Boolean functions](checks/check_masks.py) and [optimization over small permutations](checks/optimize_masks.py) |
| [Lemma 4.1](src/forest.tex) · forest automorphism | Conditional tag laws, coupling and component recovery | [Exact four-mask coupling test](checks/check_coupling.py) and [all 354,762 adjacency lists](checks/check_forest.py) |
| [Proposition 5.1](src/reports.tex) · action and reports | Inverse walks, declarations chosen from the law, probe and reward losses | [All 1,515 binary steps, odd cycles and false reports](checks/check_decoders.py) |
| [Lemma 7.1](src/grouping.tex) · eventual lower bound | Uniform rational lower sums, effective cutoffs and the order of quantifiers in the halting-time argument | The [interpreter check](instance/verify.py) exercises programs 1 through 982. It tests the enumeration used in the proof. The eventual bound is analytical. |

## How this work was produced and checked

AI models developed the arguments, manuscript and programs in a collaborative research session. This paper has not undergone journal peer review or formal proof verification.

**Initial checks.** Separate readers using the same model received statements and construction data without the draft proofs. One reconstructed the interference-channel argument, taking the score results as inputs. Another reconstructed the score and computability arguments and proposed the direct finite-orbit test in Section 2.1. Additional readers examined the written proofs, conventions in the cited papers and the channel implementation.

**Neon’s review of the earlier draft.** According to the project owner’s report, Neon, a separate model, examined the internal mathematics and executable checks. The review covered the finite-orbit argument. Neon reported finding no flaw in the proof forcing a single permutation with error linear in the entropy loss, the Fourier argument for the Blum–Luby–Rubinfeld (BLR) linearity test, the tag coupling, the converse or zero-error achievability. It identified an error in the grouping argument in Section 7.1. That review preceded the revision and did not retrieve every cited 2026 preprint.

**Correction and fresh check.** The earlier argument assumed a finite zero-error code at a boundary point. In fact, no finite code attains a point of the stated arc. [Section 7.1](src/grouping.tex) now starts with a finite code whose objective is within a prescribed tolerance of the optimum. For the common rate, both message sets are restricted to the smaller size. Repeating this code and padding with fixed symbols gives convergence through all sufficiently large lengths.

A fresh reader using the same model as the initial readers received the eight revised statements and construction data without the manuscript proofs. The reader reconstructed the conclusions, including the repaired grouping argument. Two clarifications mattered. The permutation aligns masks and need not identify raw bits. Fixing random seeds can preserve an average-error bound and need not preserve a maximal-error bound. The reader derived the grouped coding inequalities and wrote [a separate calculation of the query counts and constants](checks/counts.cjs) without using the Python implementation. The reader could use different proofs. This was a check of the conclusions, independent of the wording of the revised proof. The [check descriptions](CHECKS.md) distinguish independent calculations from tests that call the supplied code.

**External input.** Section 2.1 uses Bowen, Chapman and Vidick’s [Theorem 2.31](https://arxiv.org/pdf/2501.00173v1#page=20) and [Remark 5.8](https://arxiv.org/pdf/2501.00173v1#page=133), in the setting of [Bowen, Chapman, Lubotzky and Vidick](https://arxiv.org/pdf/2408.00110v1). The fresh reader checked the required promise and conventions against these sources, taking the underlying game compression theorem as given. Separate readers covered the cited works for the [prior-work comparison](PRIOR_ART.md). The programs implement the channel and finite tests. They do not implement game compression.

## Reproduce

The standard suite runs offline with Python 3.10 or later and its standard library. The two additional numerical programs use NumPy and SciPy. The independent count uses Node.js with no third-party packages. The [reference environment and expected outputs](CHECKS.md) specify the tested versions. From this directory run

~~~sh
python -I -B checks/run.py
python -B checks/run.py --numerical
node checks/counts.cjs
~~~

To print the channel dimensions and check the supplied finite examples, run

~~~sh
python -I -B instance/channel.py
python -I -B instance/verify.py
~~~

The vector figures and bibliography are included. To build the paper, use pdfLaTeX with the AMS classes, Latin Modern, mathtools, geometry, enumitem, microtype, xcolor, graphicx, booktabs, needspace, hyperref and bookmark. From this directory run

~~~sh
cd src
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
~~~

This produces the 23-page `src/main.pdf`. The third pass settles the cross-references. To regenerate the two included vector figures before compiling, run `python -B figures.py` inside `src` with ReportLab installed. The [figure generator](src/figures.py) uses standard PDF fonts.
