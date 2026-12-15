# The values of finite nonlocal games with independent uniform questions and binary answers

[Paper](values-of-nonlocal-games.pdf) · [LaTeX source](src/main.tex) · [Build and run the checks](CHECKS.md) · [Prior work](PRIOR_ART.md)

## Abstract

The finite-dimensional entangled values of finite nonlocal games with rational data are exactly the lower semicomputable real numbers in the unit interval. Every such value occurs with binary answers, independent uniform questions and a symmetric Boolean winning rule. At every positive target, identical questions can test equality of answers. Maximally entangled projective strategies approach the value. The proof constructs a finite objective that rewards valid digit prefixes and charges any excess reward to the squared errors of its tests. The exact realization is existential. Fixed-accuracy approximation, the dimensions needed near the optimum, and a minimal tensor norm formulation give further consequences.

## Main results

- **Theorem 1.1.** A real is left-c.e. if a computable nondecreasing sequence of rationals converges to it. Every left-c.e. real in $[0,1]$ occurs as the supremum of one fixed game in the class above, even when the upper bound permits arbitrary finite-dimensional states and measurements. For zero the game always rejects. A positive-probability equality test on identical questions would preclude zero.
- **Proposition 10.1 and Theorem 10.2.** For a fixed game, the least local dimension needed for error strictly below $2^{-n}$ has the Turing degree of its value. All computably enumerable degrees occur. One fixed game eventually needs larger dimensions than any total computable function of $n$.
- **Theorems 11.1 and 11.4 and Corollaries 11.2–11.3.** For each fixed positive rational accuracy there exists a polynomial-time approximation algorithm on explicit tables with independent questions and a fixed answer bound. The algorithms cannot be chosen effectively across accuracies. There is no uniform exact conversion of arbitrary lower approximation indices to such games, even on a fixed interval inside $(0,1)$. An inverse-polynomial gap is already undecidable. The family dimension bound exceeds that of each fixed game eventually.
- **Proposition 12.1 and Theorem 12.2.** For nonalgebraic targets the games can be chosen to have no normal spatial optimizer. The minimal tensor norms of rational group-ring elements that are positive contractions in $C^*(F_2)\otimes_{\min} C^*(F_2)$ run through precisely the left-c.e. reals of $[0,1]$. This statement concerns the spatial tensor product. It leaves the corresponding maximal tensor norm question outside its scope.

## What enters the proof

The external hardness input is the compression construction of Bowen, Chapman and Vidick, [arXiv:2501.00173v1](https://arxiv.org/abs/2501.00173v1). Section 2 uses its internal question and answer reductions and fixed point. It needs more structure than the headline halting reduction alone supplies. Appendix A uses the anchored repetition theorem of Bavarian, Vidick and Yuen, [arXiv:1509.07466v2](https://arxiv.org/abs/1509.07466v2). In particular it supplies a distributional comparison for the type labels. The anchoring issue was already recorded in [Remark 3.80 of the formalization blueprint](https://vidick.github.io/MIPRE-formalization/blueprint.pdf#page=96).

The argument takes those external compression and repetition results as inputs. Checking their statements and reviewing the source material does not certify the full proofs independently. Sections 3–9 give the passage to an actual number as an ordinary game value. A finite penalty must control excess score at arbitrarily small violations. The construction obtains a linear bound in the test loss before converting the objective to a uniform Boolean game. The final choice of a finite prefix of the target is nonuniform.

[Prior work](PRIOR_ART.md) compares constrained tracial optima, the finite-penalty method, binary Bell encodings, calibration in probabilistic finite automata, free games, dimension bounds and other operator norms.

## Production and claims table

The construction, proofs, writing and finite checks were developed in an AI research session. Different AI readers worked from mathematical statements on the main components and checked the joined arguments. The briefs identified the relevant hypotheses and intermediate goals. A further reader reviewed the assembled proof and identified an order-of-choice issue in Section 9. The projection penalty is now fixed first and the disagreement coefficient is computed from it. A separate reconstruction checked the corrected order and the index convention for the verifier. All review described here was internal. The work has not undergone journal peer review or formal proof verification.

| Claim | Mathematical checks | Executable checks and scope |
|---|---|---|
| Theorem 1.1 | Component reconstructions and review of the combined proof, including the nonuniform prefix and the zero endpoint | All five scripts cover finite components. No script constructs an arbitrary prescribed real or verifies the full limiting argument. |
| Lemmas 2.1 and A.1 | Independent examination of the typed verifier, repetition law, dimension comparisons and source hypotheses | [questions.py](checks/questions.py) tests small type laws, anchor domination and fibres. The cited external theorems are assumed. |
| Theorem 3.1 and Lemmas 3.2–3.4 | Independent tracial rounding, kernel averaging and decoder checks | [questions.py](checks/questions.py) checks finite fibre examples. The polynomial loss estimate is analytic. |
| Lemmas 4.1–4.2, Lemma 5.1 and Theorem 6.1 | Separate weighted and grid arguments, followed by a connected read including the uniformity of the grade estimates | [cells.py](checks/cells.py) tests finite shifts, localization and weighted slice identities. |
| Theorem 7.1 | Reconstruction of the score recursion, forbidden digits, finite truncations and the order of parameter choices | [readout.py](checks/readout.py) checks digit, carry, matching and prefix examples. |
| Theorem 8.1 and Lemma 8.2 | Independent reconstruction of projection support, affine tests, cross terms and the penalty comparison | [bell.py](checks/bell.py) tests binary and matrix identities. The bound for all dimensions uses the proof. |
| Lemma 9.1 and final calibration | Separate derivations of the shifts, strict diagonal loss, polynomial cost and exact adjustment | [normalization.py](checks/normalization.py) checks both orientations, complements, copies, sections and rational tuning. |
| Proposition 10.1 and Theorem 10.2 | Degree comparison and convergence arguments read against algorithmic randomness results | Analytic, with no numerical claim about uncomputable rates. |
| Theorem 11.1, Corollaries 11.2–11.3 and Theorem 11.4 | Fixed-error partition and self-application reviewed separately and in the complete paper | The existence of finite tables does not supply a way of finding all of them. No numerical complexity certification. |
| Proposition 12.1 and Theorem 12.2 | Review of strict loss, Schmidt-space decomposition, finite word restrictions and the free group realization | Analytic, with no tests of maximal or reduced norms. |

The five programs use only the Python standard library. [CHECKS.md](CHECKS.md) gives the exact commands, expected output, negative controls, build instructions and limitations.
