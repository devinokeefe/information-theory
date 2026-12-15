# The arithmetic of Shannon capacity and the powers that attain it

[Read the paper](arithmetic-of-shannon-capacity.pdf) · [LaTeX source](src/main.tex) · [Prior work by result](PRIOR_ART.md) · [Tests and expected output](CHECKS.md)

## Abstract

A finite graph can attain its Shannon capacity at exactly the lengths in any subset of the positive integers closed under addition, including the empty set. Each such set is realizable by a connected graph with integer capacity. For a nonempty set the possible algebraic degrees of the capacity are precisely the divisors of its greatest common divisor.

For real algebraic numbers $a>0$ and $b$, every sufficiently late term $na+b$ is the capacity of a finite connected graph. Both results use a complementary pair of graphs on 32 vertices. Earlier spectral results give a formula for capacity as a minimum over an interval. The paper gives a direct proof with finite codes, including an equality condition on every word of an optimal code.

## Main results

In a graph $G$, two distinct letters can be confused when they are adjacent. An independent set of the strong power $G^{\boxtimes n}$ is a zero-error code for $n$ uses. Write $\alpha$ for the independence number. The capacity and the set of lengths that attain it are

$$
\Theta(G)=\sup_{n\ge1}\alpha(G^{\boxtimes n})^{1/n},
\qquad
\mathcal L(G)=\{n\ge1:\alpha(G^{\boxtimes n})=\Theta(G)^n\}.
$$

**[Theorem 1.2](src/attainment.tex) prescribes the entire set of attaining lengths.** For example, a connected graph of integer capacity can attain exactly at $4,7,8,11,12,14,\ldots$, the positive sums of fours and sevens. A different connected graph has capacity five and maximum code size $4\cdot5^{n-1}$ at every positive length. The latter graph never attains. For a nonempty set $S$ closed under addition, a connected realization of each degree $d\mid\gcd S$ is possible.

**[Theorem 1.3](src/numbers.tex) realizes all sufficiently late terms of an algebraic progression.** Given $a,b$, the proof supplies an effective threshold and a fixed finite list of graphs. Varying their multiplicities in a disjoint union and adjoining one universal vertex gives each required graph. In particular, adding any sufficiently large integer to a given real algebraic number makes it a capacity. The proof gives no practical bound on graph order. Whether a finite graph can have transcendental capacity remains open here.

## Why finite equality matters

[Section 2](src/pair.tex) defines complementary graphs $X,Y$ with capacities six and four. The capacity of their strong product is 32. For expressions built from $X,Y,K_1$, replace the leaves by $x,32/x,1$ and the operations of strong product, disjoint union and complete join by multiplication, addition and maximum. [Theorem 3.1](src/formula.tex) gives capacity as the minimum of the resulting function on $[6,8]$. At an interior minimum, each word in an attaining code must use equally many $X$ and $Y$ factors.

Two examples have the same minimizing point $x_0=\sqrt[3]{320}$. Write $kY$ for $k$ disjoint copies of $Y$.

| Graph | Function to minimize | Capacity | Attaining lengths |
| --- | --- | --- | --- |
| [Complete join of $X^{\boxtimes 2}$ and $10Y$](src/attainment.tex) | $\max(x^2,320/x)$ | $x_0^2$ | Positive multiples of three |
| [Disjoint union of $X^{\boxtimes 2}$ and $20Y$](src/powers.tex) | $x^2+640/x$ | $3x_0^2$ | None |

The join allows one fixed choice of components in the positions of a code. In a disjoint union every sequence of components gives a separate summand. Any strict deficit in one summand prevents equality for the whole power.

## Relation to earlier results

[Lavi and Sason, §8, questions 1 and 3](https://www.aimspress.com/aimspress-data/math/2026/1/PDF/math-11-01-111.pdf#page=40) ask whether a capacity can be rational and nonintegral and whether finite attainment can first occur after length two. Their own Theorem 7.7 and theta bounds imply the first example in [Section 1](src/introduction.tex), where the union of the Petersen graph and its complement has capacity $13/2$. The join above answers the second question by a short application of spectral results and an explicit length-three code.

[The comparison by result](PRIOR_ART.md) explains the precedents for the pair, the interval formula, the weighted inequality and integer nonattainment. It distinguishes these from prescribing all lengths together with the possible degrees and realizing every sufficiently late term $na+b$. We found no matching statements of those two full conclusions in the sources reviewed. Priority remains subject to the limits of the search.

## How this work was produced

AI researchers developed the mathematics, manuscript and code in a collaborative research session. A separate AI reader reviewed the original proofs, including the finite-length equality condition, the number-field arguments and the asymptotic estimates. A further AI reader worked from the statements and graph specifications alone to derive the results independently. That pass checked the statements by a separate argument and did not review the manuscript's proofs. The reader also wrote [graph checks](checks/independent_graphs.py) and a [number-field check](checks/independent_arithmetic.py) without seeing the earlier code. The literature review covered the full text of all 19 papers and notes in the bibliography. No outside checks have been reported. The paper has not undergone journal peer review or formal proof verification.

## Claims and checks

The table summarizes the mathematical checks by AI readers and the scope of the reproducible scripts. The independent derivation column refers to the statement-only pass.

| Claim | Original proof review | Independent derivation | Reproducible finite checks |
| --- | --- | --- | --- |
| [Proposition 1.1](src/introduction.tex) | Star restriction and matched coordinates | Petersen value | Both Gram matrices, one-use counts, stars and binomial bound through length 80 |
| [Lemmas 2.1–2.2 and Corollary 2.3](src/pair.tex) | Costs, tensor products and diagonal | Complementary pair and mixed powers | One-use counts, symmetries, 32 six-cliques and matrix positivity |
| [Theorem 3.1 and Lemma 3.2](src/formula.tex) | Common scale, strict convexity and rounded proportions | Weighted bound and polynomial loss | Endpoint data only |
| [Theorem 1.2 and Example 4.1](src/attainment.tex) | Degree restriction, connected joins and exclusion of extra lengths | Additive sets and degrees | Three sets through 89 and seven through 60. The two implementations test 12 and 13 choices of generators and degree, respectively. |
| [Section 4.3](src/attainment.tex) | Clique upper bound and paths with four endpoint pairs | Exact code sizes | 61 cyclic sign functions at one use and path codes through length four |
| [Theorem 1.3 and Lemmas 5.1–5.2](src/numbers.tex) | Cone, two rational bases and integral coefficients | Eventual progression | Two quadratic fields, five signed targets and 14 progression terms |
| [Sections 5.1 and 5.5](src/numbers.tex) | Rational crossing, modular factors and normal closure | Explicit numerical capacities | Denominators through 200 and two pairs of modular factor tests |
| [Proposition 6.1](src/powers.tex) | Multinomial identity and lattice estimate | Finite counts and limiting regimes | Strict cubic inequality at multiples of three through 60 |

## Reproduce

From this directory run the checks with Python 3.10 or later and the standard library. The reference run used CPython 3.12.10.

~~~sh
python -B -W error checks/verify.py
python -B -W error checks/check_arithmetic.py
python -B -W error checks/independent_graphs.py
python -B -W error checks/independent_arithmetic.py
python -B -W error checks/poly.py
~~~

All should exit with code 0. [CHECKS.md](CHECKS.md) gives the reference output and scope. The scripts run offline. All assertions use exact arithmetic.

To rebuild the manuscript, use pdfLaTeX with the AMS classes, Latin Modern, mathtools, graphicx, geometry, microtype, enumitem, booktabs, needspace, xcolor, hyperref and bookmark. The source includes the bibliography and both vector figures. From this directory run

~~~sh
cd src
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
~~~

This writes the rebuilt paper to the source directory. [Figure regeneration](CHECKS.md#optional-figure-regeneration) is optional.
