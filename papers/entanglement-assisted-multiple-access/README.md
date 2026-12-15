# Unbounded block lengths for the entanglement-assisted classical capacity region of a multiple-access channel

[Read the paper](entanglement-assisted-multiple-access.pdf) · [LaTeX](src/main.tex) · [Prior work by result](PRIOR_ART.md) · [Tests and expected output](CHECKS.md)

## Abstract

We give a two-sender quantum multiple-access channel for which no finite cutoff in the Hsieh–Devetak–Winter formula yields the full entanglement-assisted classical capacity region. The input dimensions are 2 and 6 and the output dimension is 4. Each sender shares unlimited entanglement independently with the receiver. One use attains the maximum sum rate. Near that point, any fixed cutoff misses some tradeoffs between the first sender’s rate and the loss in sum rate. The proof detects correlations between rare active positions and quantifies how distributing a pattern over a longer block reduces their cost. The construction also works with a fixed amount of depolarizing noise, giving a positive definite Choi matrix.

## The question

[Hsieh, Devetak and Winter, §VI, p. 10](https://arxiv.org/pdf/quant-ph/0511228v2#page=10) ask whether their regularization is necessary. Their Theorem 6 takes a union of information regions over all block lengths. Equation (45) separately bounds the sum rate using one channel use.

At length $k$, the two sender inputs have independent purifications. Each sender may correlate its own inputs across the $k$ uses. Write $f,g,s$ for the two individual mutual information bounds and the sum bound from (1.1). The cutoff region $\mathcal R_b$ allows any average of triples $(f,g,s)/k$ over $1\le k\le b$ and any inputs. It then requires $(R_1,R_2,R_1+R_2)$ to lie below that average, with nonnegative rates. For these bounds this is also the convex hull of the individual rate polygons. The cutoff limits the inputs in the information formula. Coding can use many independent repetitions of each input.

## Result

[Theorem 1.1](src/main.tex) gives two channels with Choi entries in $\mathbb Q(i)$. Both use a phase rotation of angle $\arctan(1/20)$. The second adds depolarization with probability $2^{-40}$. For either fixed channel,

$$
\mathcal R_b\subsetneq \mathcal C_{\rm E}
\quad\text{for every finite }b\ge1.
$$

The unique maximum-sum point is $(0,T)$, achieved in one use. Here $T=4$ in the noiseless case and $T=4-H(1-15\eta/16,\eta/16,\ldots,\eta/16)$ with fifteen copies of the smaller mass for $\eta=2^{-40}$. For each $b$, some positive weight $t$ separates the regions through the maximum of $R_1+t(R_1+R_2)$. This weight can depend on $b$.

The proof distinguishes two cases. If the best information per unit of active cost is beyond the cutoff, first-order separation suffices. If a short pattern already attains the optimum, the proof finds an additional cost of at least $2^{-17}p^2/b^3$ per use for positive support sufficiently close to the endpoint direction, where $p$ is the mean active probability. A longer block makes its additional cost strictly smaller. The phase strategy on active positions uses an earlier quantum reading construction, described in the [prior-work comparison](PRIOR_ART.md).

The theorem leaves open other descriptions of the region, the computability of its boundary to prescribed accuracy, and whether a particular exposed point needs unbounded lengths. It makes no claim of strict growth at every successive cutoff.

## Related questions

The [prior-work guide](PRIOR_ART.md) distinguishes the full assisted region from its one-use sum bound. It also compares earlier single-sender switches, independent non-signaling assistance on classical channels and unreliable entanglement assistance. The comparison with Liu and Xi uses their abstract only.

[Zixuan He](https://doi.org/10.5281/zenodo.25183132) disproved Shi and Zhuang’s conditional-entropy conjecture for bosonic multiple access with one-use examples. Both entropy terms in the bound on a sender’s rate change in those examples. Theorem 1.1 here compares optimized rate pairs over different block lengths on a fixed finite-dimensional channel.

## Claims and evidence

AI researchers developed the construction, manuscript and checks in a collaborative research session. A separate AI reader independently derived the separation for both noise levels from the operational region, the channel description and the parameter targets. The author reports that an outside Claude model checked finite ingredients of the original example and read the asymptotic arguments. That report does not establish independent verification of the proof. We do not attribute the explicit parameter choices, the positive-definite extension or the scripts here to that outside review. The manuscript has not undergone journal peer review or formal proof verification.

| Claim | Mathematical basis | Reproducible evidence and limits |
| --- | --- | --- |
| [Theorem 1.1 and §1.3](src/main.tex) | HDW coding theorem, independent references, compactness and support functions | Both Choi normalizations and the positive shift are checked exactly. No simulation of asymptotic codes. |
| [Lemmas 2.1–2.2](src/active.tex) | Separate concavity, covariance, purifying reference and conditional output entropies | Direct one- and two-use calculations compare correlated inputs to diagonal replacements and test the conditional formulas. |
| [Lemmas 2.3–2.4](src/active.tex) | Rank-one approximation, sixteen-site repetition and symmetry under simultaneous inversion | Exact Gaussian integer and rational checks certify the angle and numerical margins after the analytic entropy estimates. Small matrices test the flip. |
| [Lemmas 3.1–3.2](src/cost.tex) and [Appendix A](src/contraction.tex) | Classical-input contraction, a one-coordinate minimization and Taylor expansion | The scripts check the numerical coefficient and complementary entropies. The uniform contraction and Taylor limit rest on the proofs. |
| [Proposition 3.3](src/cost.tex) | Conditional chain rule, Pinsker’s inequality and the output covariance | 14,300 exact two-tag comparisons and finite matrix checks of the weaker combined budget. |
| [Lemma 4.1](src/spread.tex) | Unbiased active marginals and orthogonality for placements with at most one common site | Eight direct placement sums at group sizes 1 through 4. |
| [Proposition 5.1](src/gap.tex) | Compactness of short patterns, quadratic penalty and the order of limits | Separate mathematical derivation of both cases. The scripts do not optimize over all laws or lengths. |

## Reproduce

The checks run offline from this directory. The reference run used CPython 3.12.10 and NumPy 2.4.6. The first command uses only the standard library.

~~~sh
python -B -W error checks/check_exact.py
python -B -W error checks/check_blocks.py
~~~

See [CHECKS.md](CHECKS.md) for the calculations, tolerances and exact expected output. Both commands should exit with code 0.

To rebuild the 12-page paper, use pdfLaTeX with the AMS classes, Latin Modern, mathtools, array, booktabs, needspace, enumitem, geometry, xcolor, microtype, hyperref and bookmark. The bibliography is included. From this directory run

~~~sh
cd src
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
~~~

This writes main.pdf in the source directory.
