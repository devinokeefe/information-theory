# Unbounded block lengths for the quantum capacity region of a degradable multiple-access channel

[Read the paper](degradable-multiple-access.pdf) · [LaTeX](src/main.tex) · [Prior work by result](PRIOR_ART.md) · [Tests and expected output](CHECKS.md)

## Abstract

We give two examples of degradable quantum multiple-access channels with classical complements. For one fixed channel with input dimensions $2$ and $6$, no finite truncation of the coherent-information formula gives the full quantum capacity region. This holds even when one averages all three bounds before imposing the rate constraints. A one-use input attains the maximum sum rate. Near that point the first sender can gain strictly more per unit of sum rate lost than any fixed cutoff allows. In a family with two qubit inputs, the first sender can beat the best rate at any prescribed cutoff by an arbitrarily large factor as the channel varies. At a specified angle, two uses already give a strict gain.

## What is being truncated

The two senders transmit quantum messages independently to one receiver. Each pair of length-$k$ input purifications gives two individual coherent-information bounds $f,g$ and a joint bound $s$. For each positive integer $b$, the region $\mathcal R_b$ averages the triples $(f,g,s)/k$ over arbitrary such inputs and lengths $1\le k\le b$ and then requires $Q_A,Q_C\ge0$ with $(Q_A,Q_C,Q_A+Q_C)$ below that average. The [regularized coding theorem of Yard, Devetak and Hayden](https://arxiv.org/abs/quant-ph/0501045v3) gives the full region $\mathcal Q$ in the limit. A cutoff restricts which inputs are used in the formula. A coding protocol may repeat each input many times.

The order of averaging matters. A triple with $s=0$ can have $f>0$. It can improve a mixture even though it permits only the zero rate pair on its own. Both results below allow this use of the triple.

For the sum bound, the receiver can simulate each environment output locally. Data processing then bounds $s$ by the sum of the one-use values on the input marginals. For an individual bound, the other sender's reference also appears on the receiver side. If that sender correlates or entangles inputs across uses, the induced channel to this enlarged receiver may fail to factor. [Section 2](src/coding.tex) explains why the one-use reduction does hold if either sender's input density factors. Our examples allow correlations across uses at both senders, even with diagonal input densities.

## Two finite examples at the angle $\arctan(1/8)$

| Channel | What the one-use bounds allow | What changes at cutoff two |
| --- | --- | --- |
| [Two qubits, Example 3.3](src/qubits.tex) | The first rate has maximum $h_2(1/65)/2\approx0.05734$. | A single two-use repetition input permits about $0.06989$ for the first sender. The pair $(1/15,1/4)$ satisfies all three bounds strictly. |
| [Fixed channel, Example 7.1](src/endpoint.tex) | The first rate per unit of sum rate lost is at most $0.10310$ to five decimals. | Equal weights on a one-use and a normalized two-use triple permit $(1/30,c/2-1/30)$ with ratio about $0.11681$. The two-use input alone has zero sum rate. |

Both comparisons have analytic proofs and a [reproducible finite check](checks/check_two_uses.py).

## Main results

**Theorem 1.1** constructs one fixed channel with $\mathcal R_b\subsetneq\mathcal Q$ for every finite $b$. Its maximum sum $c=(1+h_2(49/50))/2$ occurs only at $(0,c)$, which belongs to $\mathcal R_1$. For pairs below that sum, consider the ratio

$$
\frac{Q_A}{c-Q_A-Q_C}.
$$

Its supremum on the full region exceeds its supremum on every finite truncation. The paper gives the exact full supremum as $F_*/\lambda$, where the definition of $F_*$ ranges over inputs of all finite lengths. The comparison can use a different supporting direction for each $b$. Whether a single specified exposed point needs arbitrarily long blocks remains open here.

**Theorem 1.2** gives a family with qubit inputs, an eight-dimensional output and a six-dimensional environment. Both senders can achieve $1/(4n)$ qubits per use for all sufficiently large $n$. At each fixed $b$, the best first rate in $\mathcal R_b$ is at most $O_b((\log n)/n^2)$. The ratio diverges as the channel varies, while both displayed achievable rates tend to zero.

The proposed identity $\mathcal Q=\mathcal R_1$ for degradable multiple-access channels appears in two unrefereed AI research notes dated 12 December 2026, [Claude, Claim 7](https://github.com/gokhanmergen/agentic-information-theory/blob/b52908a7e512e27a4e73200fd1fd02f22810c670/attempts/quantum-mac-quantum-capacity-region/2026-12-12-claude-opus-5-5-one-sided-product-degradable.md?plain=1#L40-L73) and [Gemini, Claim 6](https://github.com/gokhanmergen/agentic-information-theory/blob/b52908a7e512e27a4e73200fd1fd02f22810c670/attempts/quantum-mac-quantum-capacity-region/2026-12-12-gemini.md?plain=1#L135). Our examples have $\mathcal R_1\subsetneq\mathcal Q$. The [prior-work comparison](PRIOR_ART.md) distinguishes earlier scheduling examples, assisted classical communication and long-block effects for single senders.

Concurrent single-sender results clarify two distinctions. [Bhalerao et al., Theorem 3](https://arxiv.org/abs/2612.22841v1) vary the noise of a qubit depolarizing channel to delay detection of positive quantum capacity beyond any prescribed cutoff. In Theorem 1.1, one use gives the maximum sum rate and the same channel works for every cutoff. [Xiao, Theorem 1](https://arxiv.org/abs/2612.19998v1) rules out uniform approximation for general single-sender quantum channels of varying dimensions. This [also rules out uniform approximation for unrestricted multiple-access regions](PRIOR_ART.md#computability-and-the-choice-of-channel-class). Computability to a prescribed accuracy for the fixed degradable channel in Theorem 1.1 remains open here.

## How this work was produced

AI researchers developed the arguments, manuscript and code in a collaborative research session. A separate reader reviewed both original proofs. A further reader, given only the mathematical statements and channel specifications, independently derived the two main results and both finite examples, including the time-sharing convention and boundary cases. The [qubit implementation](checks/check_qubits.py) was written from the statements by a reader who had seen neither the proofs nor the existing code. The [fixed-channel implementation](checks/check_fixed.py) and the two-use comparison were written alongside the manuscript. The literature review checked the cited texts and nearby results. The paper has not undergone journal peer review or formal proof verification.

A separate Claude review reported finite checks of channel validity, degradability with a semidefinite-program residual of $4\times10^{-10}$, one-use optima, the repetition formula and two-use gains. The report says the asymptotic arguments were read without independent verification. It does not identify which parameters were tested, so we do not attribute the specific $n=8$ numbers here or the fixed $2\times6$ channel to that review. The accompanying scripts reproduce our own checks. The Claude review is distinct from the 12 December catalogue note.

According to a summary of a separate Neon review of an **earlier version**, Neon ran all three scripts with `-B -W error` and examined Theorems 1.1 and 1.2 and the fixed angle $\arctan(1/8)$. All three checks ran cleanly and Neon reported no error in the material examined. The [current rerun](CHECKS.md) is separate.

## Claims and checks

The proofs use the unassisted quantum multiple-access coding theorem. The independent statement-only mathematical review covered every row. The numerical tests cover finite cases only. All Neon entries refer to the earlier version. Dashes indicate no separately reported outside-model check of that claim.

| Claim | Internal mathematical review | Reproducible checks | Outside model |
| --- | --- | --- | --- |
| [Theorem 1.1](src/endpoint.tex) · one fixed channel | Maximum sum, slope, order of limits, support separation and convexification | One-use upper and full lower slope bounds, fixed-angle witness, finite dilution cases | Neon examined the theorem |
| [Theorem 1.2](src/qubits.tex) · varying qubit family | Uniform short-block estimate and simultaneous long-block rate pair | Independent contraction and binomial calculations, strict gaps in 14 of 24 finite comparisons | Neon examined the theorem. Claude reported finite checks only |
| [Lemma 2.1](src/coding.tex) · operational region | Purifiers, nonnegative boundaries and time sharing checked against the coding theorems | Conditional entropy identities on small inputs, no simulation of asymptotic codes | — |
| [Lemmas 3.1–3.2](src/qubits.tex) · two qubits | Rank-one approximation and conditional reference spectra | 74,256 one-use pairs, 190 block bounds, 1,554 exact branches | Claude reported one-use and repetition checks |
| [Lemmas 4.1–4.2](src/channel.tex) · fixed channel | Separate concavity, symmetry reduction and conditional output laws | Exact normalization and 120 covariance identities, direct one- and two-use contractions | — |
| [Lemmas 5.1–5.2](src/bounds.tex) · short blocks and the eight-use witness | Pairwise divergence estimate and analytic entropy bounds | Pair inequalities on reduced inputs, integer sign check and binomial moment | — |
| [Lemma 6.1](src/dilution.tex) · randomized positions | Classical extension of the first reference marginal and conditional index laws | Correlated two-slot example expanded to lengths 2, 4, 6, 8 and 10 | — |
| [Examples 3.3 and 7.1](checks/check_two_uses.py) · angle $\arctan(1/8)$ | Elementary entropy bounds and rational comparisons | Direct calculations for both channels and the mixture | Neon examined the fixed angle |

## Reproduce

The reference run used CPython 3.12.10 and NumPy 2.4.6. From this directory run

~~~sh
python -B -W error checks/check_two_uses.py
python -B -W error checks/check_fixed.py
python -B -W error checks/check_qubits.py
~~~

All three scripts generate their own data and run offline. Each should exit with code 0. [CHECKS.md](CHECKS.md) describes the calculations, tolerances and expected output.

To rebuild the manuscript use pdfLaTeX with the AMS classes, Latin Modern, mathtools, geometry, microtype, enumitem, booktabs, needspace, xcolor, hyperref and bookmark. The bibliography is included. From this directory run

~~~sh
cd src
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
~~~

The result is the file main.pdf in the source directory.
