# Support Profiles and Finite Attainment in Entropy Optimization

[Paper](universal-sections-and-noncomputable-optima.pdf) · [LaTeX](main.tex) · [Prior work](PRIOR_ART.md) · [Checks and expected output](CHECKS.md)

First posted 14 December 2026. Revised 15 December 2026. The existing PDF filename is retained for links to the original posting.

**Correction of attribution.** The original posting omitted [Franks](https://github.com/brofranks/math/blob/038bfc42fad22190f458a4e66233c69429cdc0ef/information-inequalities/paper/main.pdf), [Chen on containment](https://github.com/Crykkkk/math/blob/3075afae29b43fb649e9905bd6183f7265a6246b/preprints/bag-containment/source/main.tex#L53-L67), [Chen on images](https://github.com/Crykkkk/math/blob/3075afae29b43fb649e9905bd6183f7265a6246b/preprints/universal-images/source/main.tex#L372-L389), [EW](https://github.com/EwigeKlarheit/bag-containment/blob/103d74c2b881206bed229d6fa22b588fb63f375d/PAPER.md#L6-L26) and the [note posted by Jaakkola](https://github.com/ReijoJaakkola/ReijoJaakkola.github.io/blob/8fc5b8b906334d809d98173125695b61a042a1ed/cqc-lean/note.pdf). We claim no priority for classical undecidability, the classical or rank image theorem, universality of sections or the classification of certifying weights. The [comparison with Chen](PRIOR_ART.md#inputs-and-exact-images) gives an explicit deduction of Theorem 3.2, including its uniformity and the exposed face.

## Abstract

We optimize several linear forms with a shared denominator, the entropy of one designated classical variable or of the entire quantum state. At fixed parameter dimension the finite support profiles on a simplex are exactly the lower semicontinuous convex functions whose values on rational weights are uniformly approximable from below. Two fixed nonnegative costs suffice to encode all left-c.e. reals in $[0,1]$. Deciding whether a ratio attains its supremum at a finite example with positive denominator is $\Sigma^0_2$-complete at sufficiently large fixed arity. Hardness holds even for a family with uniformly computable suprema.

## Main results and scope

* **All weights at once.** For any nonempty computably enumerable list $V$ of nonnegative rational vectors, the cost image on the unit slice of the closed cone can be made exactly $\operatorname{conv}(V)+\mathbb R_+^d$. Taking the closure of this image could change attainment. Every listed vector occurs as a ratio on a finite example. Unit entropy on actual examples gives the same supremum, with no guarantee of preserving a maximizer.
* **Two fixed costs.** For a suitable pair $A,B$, varying only the integer $k\ge1$ makes $\sup_{H_*=1}(3k^2H_*-A-2k^3 B)$ range over all left-c.e. reals in the unit interval. Here $H_*$ includes **every** auxiliary register in the quantum case. Neither normalization bounds all remaining entropies. The compact classical problem with unit joint entropy remains open here.
* **Sections and weights.** The conical statement follows by polarity from Chen’s classification. We give the homogenization argument for unbounded affine sets with rational lineality, including the data required for effectivity. We realize the distance to a prescribed certifying set. Deciding the existence of rational or real algebraic weights is $\Sigma^0_2$-complete even under a promise of a unique real certificate.

## Claims and checks

The independent derivation below used theorem statements and the specified companion inputs. It did not use the manuscript’s proofs or its code. The [optional arithmetic checks](CHECKS.md) use exact integer and rational calculations. They do not compute a noncomputable value.

| Result | Evidence and scope |
| --- | --- |
| Theorems 2.1 and 2.2 | Inputs from [Arity and Witness Bounds for Information Inequalities and Bag Containment](https://github.com/devinokeefe/information-theory/tree/main/papers/linear-information-inequalities/) and [Eight-System Entropy Inequalities and an Integer Retraction onto the Classical Cone](https://github.com/devinokeefe/information-theory/tree/main/papers/quantum-entropy-inequalities/). The independent derivation assumed their statements, including the common approximant, structured witnesses and marginal bound. |
| Theorem 2.3 | The passage from 6,048 classical variables to 18,145 quantum systems and the three-form test were re-derived. The arity 6,048 comes from the classical companion. |
| Lemma 3.1 and Theorem 3.2 | The selector, exact image before closure and finite witnesses were re-derived. The code checks the quadratic tag and the error budget. A separate comparison traced the classical and rank statements to Chen’s Theorem 4. |
| Theorem A, Theorem 3.3 and Corollaries 3.4–3.5 | The polarity, affine homogenization, definability, rank and mixed stabilizer arguments were reconstructed. The uniform affine construction needs a rational lineality basis and a bounded box meeting the set. |
| Theorem 4.1 and Lemma 4.2 | Both denominator arguments and the dilution limit were re-derived. The script checks the normalization identities. |
| Theorem 4.3 | An independent derivation recovers the boundary values by effective compactness. The uniform construction takes a vertex upper bound. Code checks the manuscript’s finite grid criterion on 81 rational pairs. |
| Theorem B and Corollary 4.4 | The cubic selection formula was re-derived and checked by polynomial identities and finite examples. |
| Corollary 4.5 | The compactness upper bound and reduction for finite **ratio** attainment were re-derived. The result concerns arbitrary finite positive denominators. |
| Corollary 4.6 | Real separation, singleton coding, balancing and the distance construction were re-derived. The classical tightening theorem is an input. |

## How the paper was produced

The research was carried out in an AI research session using OpenAI Codex and parallel agents. AI agents developed the mathematical arguments, checked proofs, searched the literature, wrote and ran the scripts, and drafted and revised the text. The separate statement-only review was an AI review with the statements and definitions as input. It was conducted without the draft proofs or their check scripts. These checks are not peer review or machine-checked formal verification. No outside-model check of this manuscript is claimed.

## Build and reproduce

Run the following command three times in this directory to produce `main.pdf` with the references resolved. The PDF linked above uses the original repository filename.

~~~sh
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error main.tex
~~~

Use a TeX distribution with AMS classes, Latin Modern, mathtools, array, booktabs, needspace, enumitem, geometry, xcolor, microtype, hyperref and bookmark. The bibliography is in [references.tex](references.tex). Compilation is offline. The [check instructions](CHECKS.md) include the exact invocation and expected output for Python 3.10 or later.
