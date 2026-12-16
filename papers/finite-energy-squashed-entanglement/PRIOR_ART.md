# Prior art and scope

Comparison dated 15 December 2026. The references in the [paper](finite-energy-squashed-entanglement.pdf) were checked against the full texts, with the equation numbers below referring to the linked versions. The comparison distinguishes an upper bound obtained by choosing an extension from the matching bound over all extensions. It makes no general priority claim beyond the works located.

## Finite-energy values

**Theorem 1.1.** [De Palma, Theorem 1](https://arxiv.org/pdf/1905.08480v3#page=7), equations (21)–(24), gives a lower bound $\ln(2\kappa-1)$ and the upper bound $g((\kappa-1)(N+1)+N/2)-g(N/2)$ for the squeezed thermal state. The sentence following (22) conjectures that the upper bound is exact. The formula, balanced splitter and parametrization of the extensions are already present. Our converse covers every division of the purifying system, including memories of infinite entropy. It supplies the missing finite-energy direction.

**Theorem 1.2.** [De Palma, Corollary 1](https://arxiv.org/pdf/1905.08480v3#page=10), equations (40)–(44), states the upper bounds for the two-mode squeezed input and conjectures equality following (41). We obtain those two state values from Theorem 1.1 by identifying the three-mode vectors. They meet the earlier upper bounds for arbitrary energy-constrained inputs. Theorem 2 of the same paper already evaluates the unconstrained suprema. Its Appendix A question about a classical extension problem is distinct.

* [Takeoka, Guha and Wilde](https://arxiv.org/abs/1310.0129v3), (26) and (39)–(42), use balanced vacuum splitting for pure loss.
* [Goodenough, Elkouss and Wehner](https://arxiv.org/abs/1511.08710v2), Figure 3, (27) and (86), analyze a loss and amplification factorization. Their amplifier specialization yields the comparison at finite energy, after translating the entropy convention.
* [Davis, Shirokov and Wilde](https://arxiv.org/pdf/1801.08102v3#page=16), Theorem 5, prove thermal maximization for the fixed Gaussian squashing construction. Remark 3, (171)–(172), displays the resulting secret-key upper bounds in bits. Section 8 of our paper includes a direct relative entropy proof of the required upper estimates. We do not deduce equality with those operational capacities.

## Conditional entropy and equality

**Lemma 3.1 and Theorem 4.1.** [De Palma and Trevisan](https://arxiv.org/pdf/1706.00440v2#page=17), Theorem 6, establish linear and exponential conditional entropy power inequalities. [Falco and De Palma](https://arxiv.org/pdf/2410.14472v2#page=11), Example IV.9, recover the lower bound $\ln(2\kappa-1)$ in the squeezed thermal case. The present division into shares works simultaneously for both complementary memories and every observed energy. It predicts the two individual entropies from below by values attainable with one splitter. The proof uses an energy derivative, a resolvent for each memory and a reflected relation between the two Schmidt-weight functions.

**Theorem 5.1.** [He, Theorem 6](https://doi.org/10.5281/zenodo.23650027), gives a Gaussian reduction for the supporting lines of a predictive compression problem with a fixed Gaussian source and relevance channel. That is close to the one-output aspect of the problem. Here both memories are outputs of the same isometry. At equality for positive energies the full isometry on all coherent inputs must be the balanced division, up to local isometries and a fixed independent pure ancillary pair. An entropy formula for the optimal value alone would not give this conclusion.

[Shirokov's extended conditional mutual information](https://arxiv.org/abs/1506.06377v2), Theorem 2, and [infinite-dimensional squashed entanglement](https://arxiv.org/abs/1507.08964v5) give the framework for normal extensions. The pure-state dual identity on finite-entropy signals also appears in Davis, Shirokov and Wilde, Lemma 1. The finite-dimensional continuity input is [Winter, Lemma 2](https://arxiv.org/abs/1507.07775v6).

## Dimension of the conditioning system

**Theorems 6.1 and 7.1.** [Ahmed and Smith](https://arxiv.org/abs/2609.14031v2), Theorem 2, already show strict improvement beyond every fixed memory dimension for partially dephased Bell pairs. We make no priority claim for nonattainment at finite dimension as a general phenomenon. The family here is bosonic and has a known value, explicit optimal extensions and an exact exponential rate for the excess at fixed positive parameters.

The upper estimate uses the quotient and remainder of the photon number. [Czachor](https://arxiv.org/abs/2308.04202v4), (5)–(9), discusses this tensor decomposition. [Chen, Han and Jiang](https://arxiv.org/abs/quant-ph/0610257v1), (13)–(15) and (20)–(21), already give the dyadic conversion and thermal quotient law. The tail reset in He's Appendix J, (157)–(161), also suffices for the achievable exponential order once the value is known. Our matching lower exponent holds for all isometries with only one output dimension constrained. It follows from approximate reconstruction of more linearly independent vectors than fit in that output.

## Pure-loss broadcast cuts

**Corollary 8.1.** [Seshadreesan, Takeoka and Wilde](https://arxiv.org/abs/1503.08139v2), Section 7, give an earlier two-receiver comparison. [Takeoka, Seshadreesan and Wilde](https://arxiv.org/pdf/1706.06746v1#page=6), Figure 4 and (13)–(16), reduce a cut to an effective pure-loss channel in a relative-entropy converse. Davis, Shirokov and Wilde, Theorem 13, (252)–(256) and (258), use the finite-energy expression in a broadcast converse. The additional conclusion is its exact interpretation as the bipartite squashed entanglement maximum across each cut, with one squeezed input attaining all those maxima.
