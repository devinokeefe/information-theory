# Distilling a secret key from a qubit and a ququart with positive partial transpose

[Read the paper](qubit-ppt-key.pdf) · [LaTeX source](src/main.tex) · [Run the checks](CHECKS.md) · [Prior work](PRIOR_ART.md)

## Abstract

A qubit and a four-level system can share a state with positive partial transpose (PPT) and strictly positive two-way distillable secret key. Eight is the smallest possible product of local dimensions. We prove positive key throughout two earlier families, including the full open parameter interval of the qubit–ququart matrix displayed by P. Horodecki in 1997. Both families have zero one-way key in either direction. The protocol arranges for an eavesdropper holding a purification to have exactly equal subnormalized states on the two correct bit outcomes. The resulting two-way key can also be obtained over an antidegradable PPT channel with two input levels and four output levels.

## Main results

* **Theorem 1.1.** In the cyclic pairs $|0,i\rangle,|1,i+1\bmod 4\rangle$, take diagonal lists $(6,36,24,4)$ and $(4,24,36,6)$ in computational order and corner values $(12,24,12,4)$. Divide by 140. The state and its partial transpose have rank five. Eleven rounds of parity comparisons followed by one-way extraction give more than $1/7{,}024{,}640$ bits per copy. Example 4.1 gives more than $1.37\times10^{-6}$ on a different state.
* **Theorems 1.2 and 1.3, Proposition 5.1.** For every $0<a<1$ and $|t|\leq a$ in [Augusiak et al., Eq. (6)](https://arxiv.org/pdf/0907.4979v3#page=5), and every $0<b<1$ in [P. Horodecki’s displayed qubit–ququart matrix](https://arxiv.org/pdf/quant-ph/9703004v2#page=11), $K_{\to}=K_{\leftarrow}=0<K_{\leftrightarrow}$. The paper supplies local effects for each parameter and separate symmetric extensions on the two sides. No uniform positive rate as the parameters approach separable states is claimed.
* **Corollary 5.2.** The normalized Choi matrix of the example in Theorem 1.1 defines a rational antidegradable channel with positive two-way private capacity, zero unassisted private capacity and zero two-way quantum capacity.

These results concern asymptotic key agreement with authenticated public communication. They minimize the **product** of the two local dimensions. The earlier [two-qutrit example](https://arxiv.org/abs/1305.0848v2) has a smaller maximum local dimension. The results leave open whether all entangled PPT states on $2\otimes4$ have positive key.

## Claims and checks

| Claim | Checks performed and scope |
|---|---|
| Theorem 1.1 | Internal derivation and statement-based reconstruction of the state, measurements and rate. Exact block, purification and extension checks in `rates.py` and `extensions.py`. The dimension argument uses PPT separability in smaller dimensions. |
| Theorem 1.2 | Two independent filter constructions. The manuscript uses the simpler one found during statement-only replication. Direct multiplication and 1,395 exact tables in `family.py` include negative controls. Complex phase independence follows analytically. |
| Theorem 1.3 | Independent reconstructions of the polynomial representation. Checks of the supplied certificate matrices by separate readers, including direct contractions in the original basis. `horodecki.py` verifies the two polynomial certificates after clearing denominators. |
| Lemma 2.1 and Example 4.1 | The public transcript and re-pairing yield were re-derived. `rates.py` verifies the finite arithmetic for both examples. Rates use the Devetak–Winter theorem and an asymptotic law-of-large-numbers argument. |
| Proposition 5.1 | Independent extension constructions. `branches.py` checks swaps and full marginal identities for both families by rational polynomial identities. |
| Corollary 5.2 | Internal channel and simulation proof checks, including normalization, adaptive PPT preservation and the private-message reduction. The asymptotic channel assertions use the state proof. |

## How this work was produced

An AI mathematics research session used numerical searches on cyclic blocks, exact rational constructions and analytic proofs. Separate AI readers reconstructed claims, tried to falsify them and compared proofs with the source matrices. Some checks began from statements alone. The checks of the two piecewise Horodecki certificates were given their matrix entries. The procedures and general arguments are distinguished in the table and [check guide](CHECKS.md). The cited papers and nearby results were reviewed for scope and overlap.

This is an AI-generated research manuscript. It has not been peer reviewed. No outside-model review is claimed. The programs check specified computations and do not formally verify the full proof.
