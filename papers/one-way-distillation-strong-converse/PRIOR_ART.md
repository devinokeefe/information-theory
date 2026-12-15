# Related work on the one-way distillation converse

For a finite-dimensional bipartite state $\omega$, let $D_{\to}(\omega)$ be the ordinary one-way distillation rate in nats per copy. The source supplies $n$ independent copies. Alice may send arbitrary classical messages to Bob, with no backward messages or shared catalyst. The score is the overlap of the **unconditional** output with a maximally entangled target of Schmidt rank $M$. This is the squared fidelity.

The converse bounds this overlap by a quantity exponentially small in $n$ whenever $(\ln M)/n$ stays a fixed amount above $D_{\to}(\omega)$. It gives a lower bound on the decay exponent and leaves its exact value open. The proof needs two ingredients beyond the unrestricted channel converse. One changes the regularized optimization over instruments to an optimization with a prescribed mean input. The other controls the variation of a Rényi quantity when the input carries a Hermitian weight.

Page and equation numbers for earlier work refer to the linked versions. The paper’s [Theorem 1.2](src/main.tex) states the mean identity, [§3](src/ensemble.tex) gives the construction, and [Theorem 2.2](src/reduction.tex) states the channel bound used to prove [Theorem 1.1](src/main.tex).

## Earlier converses and their thresholds

The important comparison is the rate above which the **overlap** must decay. A converse at a rate that upper-bounds $D_{\to}$ can leave a range of rates above $D_{\to}$ untreated. Rates and exponents in bits convert to nats by multiplication by $\ln 2$. For the pure target, root fidelity is $\sqrt f$ and purified distance is $\sqrt{1-f}$.

### Degradable states

Felix Leditzky, Nilanjana Datta and Graeme Smith stated a pretty strong converse for one-way distillation of degradable states. The earliest version, [*Degradable states and one-way entanglement distillation*, v1, Theorem 16, pp. 18–19](https://arxiv.org/pdf/1701.03081v1#page=18), uses the error criterion in (4). The revised preprint *Useful states and entanglement distillation* retains the result in [v2, Appendix A](https://arxiv.org/pdf/1701.03081v2#page=32) and [v3, Appendix A, Theorem A.4, pp. 32–33](https://arxiv.org/pdf/1701.03081v3#page=32). In (A.2) the output averages over all classical outcomes. Equations (A.2)–(A.3) and the theorem give

$$
\log_2 K_n \le n I(A\rangle B)_\rho + O(\sqrt n)
$$

for fixed purified-distance error at most $1/\sqrt2$, as stated. Their fidelity is root fidelity, so the endpoint is $f=1/2$. The proof sets $\delta=\eta=(1/\sqrt2-\varepsilon)/4$ for error allowance $\varepsilon$. Proposition A.1 needs $\eta>0$, and Proposition A.3 needs $2\arcsin(\varepsilon+3\delta)<\pi/2$. The displayed penalties diverge at equality. We therefore compare in the range $f\ge f_0$ for fixed $f_0>1/2$. This implies $\limsup_n f_n\le1/2$ above the one-way rate. Theorem 1.1 here gives exponential decay to zero.

The [v4 appendix](https://arxiv.org/pdf/1701.03081v4#page=33) and the [IEEE accepted article, pp. 21–22](https://par.nsf.gov/servlets/purl/10057844#page=21) address maximal overlap for antidegradable states. Both omit the earlier converse. The rate identity $D_{\to}(\rho)=I(A\rangle B)_\rho$ for degradable states survives in [v4, Proposition 2.4, (2.8)](https://arxiv.org/pdf/1701.03081v4#page=7) and [the accepted article, Proposition II.4, (14)](https://par.nsf.gov/servlets/purl/10057844#page=5). Cite a versioned preprint for the fixed-error theorem.

### Rains and PPT thresholds

[Marco Tomamichel, Mark M. Wilde and Andreas Winter, *Strong converse rates for quantum communication*](https://arxiv.org/pdf/1406.2946v4#page=3), §I-B, discuss the state Rains bound as a strong converse rate for distillation. Their [Theorem 8 and Proposition 9](https://arxiv.org/pdf/1406.2946v4#page=8) give exponential decay above the regularized **channel** Rains information for parallel uses with local operations and classical communication before and after transmission.

[Ludovico Lami, *On PPT entanglement distillation*](https://arxiv.org/pdf/2610.12454v2#page=7), Theorems 2, 5 and 11, gives exponential bounds for PPT channels above squashed entanglement and sharper upper thresholds. In this class, conjugating the channel by partial transposition gives a completely positive map. The regularized rate formula of Theorem 1 is a separate result. For isotropic and Werner states, [Matthew Barber and Stefano Pirandola, *Strong converse and variational formula for PPT-assisted entanglement distillation*](https://doi.org/10.5281/zenodo.24682467), Theorems 1 and 5 and §9, prove exponential decay above the PPT distillation rate itself. Their proof of Theorem 2, (5.1)–(5.2), already uses a square-root shift for overlap at least one half at a fixed interior parameter.

[Zhiwen Lin, Ke Li and Kun Fang, *Finite-Blocklength and Exponential Analyses for Universal Entanglement and Coherence Distillation under Various Free Operations*](https://arxiv.org/pdf/2601.10190v3#page=18), Proposition 23, gives a positive lower bound on the decay exponent above regularized relative-entropy thresholds for maps preserving separable states or preserving states with positive partial transpose (PPT). Their family of possible sources can consist of a single known i.i.d. state. These classes include forward protocols. For PPT-state preservation [Theorem 10](https://arxiv.org/pdf/2601.10190v3#page=7) controls a test’s expectation on each normalized PPT input. The PPT channels above obey a stronger constraint on the operator norm of the partially transposed test [Lami, (30)–(33)](https://arxiv.org/pdf/2610.12454v2#page=11).

**A strict gap.** On two qutrits take $\omega=(I-W)/6$ with $W$ the swap. This antisymmetric Werner state has a symmetric extension on Bob’s side. The projector onto the normalized three-qutrit alternating vector is invariant under swapping the two Bob registers, and each Alice–Bob marginal is $\omega$. Hence $D_{\to}=0$ by the antidegradable-channel argument below. Its PPT rate and regularized Rains bound are both $\ln(5/3)$ in nats by [Lami, (158) and the discussion after (161)](https://arxiv.org/pdf/2610.12454v2#page=34). The normalized PPT states lie in the Rains comparison set on every block. The separable states lie in the PPT set. Both regularized relative-entropy thresholds are therefore at least $\ln(5/3)$. This example separates the thresholds even though an earlier channel converse already covers the one-way conclusion for this particular source.

## What fixes the distillation threshold

[Igor Devetak and Andreas Winter, *Distillation of secret key and entanglement from quantum states*](https://arxiv.org/abs/quant-ph/0306078v1), §III, pp. 6–9, Theorems 10 and 13, establish the hashing inequality and the regularized Alice-instrument formula for one-way distillable entanglement. Their definition measures unconditional performance. Giving Bob the refined classical index costs no resource here. Convexity of coherent information permits the refinement to one Kraus operator per branch.

For a channel $N$ and a purification of an input $\sigma$, refinement gives an ensemble with exact average $\sigma^{\otimes n}$. Conversely, for an ensemble $(p_j,\rho_j)$ with that average, the effects on Alice’s purifying register are the transposes of $\sigma_n^{-1/2}p_j\rho_j\sigma_n^{-1/2}$ in the canonical purification basis, where $\sigma_n=\sigma^{\otimes n}$. The inverse acts on the support, and the POVM can be completed on its orthogonal complement. Keeping a purification in each branch realizes the objective $\sum_j p_j I_c(\rho_j,N^{\otimes n})$. This is the finite Hughston–Jozsa–Wootters steering argument. For the statement with mixed ensemble members and the square-root instrument see [Hans Halvorson, *Remote preparation of arbitrary ensembles and quantum bit commitment*](https://arxiv.org/abs/quant-ph/0310001v2), (1) and (15), pp. 2 and 7.

[Rabsan Galib Ahmed, Graeme Smith and Peixue Wu, *Single-letter one-way distillable entanglement for non-degradable states*](https://arxiv.org/abs/2603.23417v1) give the regularized formula and the difference of the two flagged entropies in (9)–(13), p. 5. Proposition II.4 and Lemmas II.5–6, pp. 6–7, explain how dropping completeness of the instrument allows postselection. For the normalized Choi state, this relaxation gives the maximum coherent information of the channel. Positivity survives completing a filter by rank-one failure outcomes, but the success probability weights the achieved value. Their additivity results concern specific state classes.

[Anthony M. Polloreno, *Superadditivity of Entanglement Distillation with Limited Forward Classical Communication*](https://arxiv.org/abs/2611.40660v1), Discussion, p. 4, uses the same refinement and a Pauli orbit to achieve a one-copy optimum on a covariant example. He explicitly discusses the distinction between the input to a switch channel and the branch frequencies of its Choi state. His Theorem 1 addresses a different trade-off where communicating the index costs bits.

### Fixed ensemble averages

[Mark M. Wilde, *Entanglement-of-formation potentials for feedback-assisted classical communication and randomness distillation*](https://arxiv.org/pdf/2610.04831v1#page=42), Proposition 9.3, (9.34)–(9.39), uses the same steering correspondence. Write $\omega_\tau$ for the output of $N$ on the input half of a purification of $\tau$, $\pi=I/d_A$ and $g_N(\tau)=S(N(\tau))-E_F(R:B)_{\omega_\tau}$, where $E_F$ is entanglement of formation. His expression for the normalized Choi state is

$$
V_F^{\to}(\omega_\pi)=S(N(\pi))-
\inf_{\sum_xp_x\tau_x=\pi}\sum_xp_xg_N(\tau_x)\le U_F(N).
$$

Here $V_F^\to$ bounds the rate of one-way common randomness distillation, and $U_F$ is a channel potential for classical communication with feedback. Branch inputs can be mixed and Alice keeps a purification. Combining [Wilde (5.6)](https://arxiv.org/pdf/2610.04831v1#page=22) with [(9.11)](https://arxiv.org/pdf/2610.04831v1#page=38) gives the corresponding potential at a general prescribed average $\sigma$. In one-way entanglement distillation, Devetak–Winter and steering instead give the regularized supremum of **average coherent information** with $\sum_jp_j\rho_j=\sigma^{\otimes n}$, as in [Eq. (2.2)](src/reduction.tex).

### From a product average to one mean marginal

Theorem 1.2 identifies this regularized ensemble value with a supremum over individual block states. The identity is

$$
D_{\to}(\omega_\sigma)
=
\sup_{b\ge 1}\,
\sup_{\rho\,:\,(\rho_1+\cdots+\rho_b)/b=\sigma}
\frac{I_c(\rho,N^{\otimes b})}{b}.
$$

Only the **mean** of the one-site marginals is prescribed on the right. A uniformly correlated pair of classical bits already shows why permutation averaging alone is insufficient. It is invariant under the swap and each marginal is $I/2$, yet the pair has rank two and $I/4$ has rank four. In [§2.2](src/reduction.tex), concatenating blocks with a bounded number of filler sites preserves the exact mean even for irrational mixing weights. This proves concavity in $\sigma$ and the upper bound on $D_{\to}$. The reverse bound uses a sublinear number of extra sites, an equivariant projection, permutation averaging and a positive remainder of vanishing trace. The resulting concavity concerns $\sigma\mapsto D_{\to}(\omega_\sigma)$ with the channel fixed.

### Representation theory in the construction

[Pavel Etingof, *Representations of GLₙ, I*](https://ocw.mit.edu/courses/18-755-lie-groups-and-lie-algebras-ii-spring-2024/mit18_755_s24_lec01.pdf), MIT 18.755, Spring 2024, §§27.3–27.4, pp. 146–149, gives the highest-weight description, determinant twist and Schur–Weyl duality used here. The finite-dimensional representations used in the construction of the unitary group are contained in sums of mixed tensors. They extend to the general linear group by using the inverse transpose for the conjugate representation. Invariant subspaces agree because the complex span of the skew-Hermitian generators is the full matrix algebra.

An irreducible with highest weight $\lambda$ becomes polynomial after twisting by $\det^{-\lambda_d}$. Its shifted weights therefore have nonnegative components. If $\lambda_d\geq0$ and the central degree is $m$, the original representation occurs in the $m$th tensor power. Extra multiplicities can be stored in a trivial representation. Theorem 27.3(i) also gives the commutant of the permutations as the linear span of tensor powers of unitaries. Indeed this span is a finite-dimensional algebra containing the differentiated generators. These are the representation facts used to encode the retained components and compare the symmetrized state with the exact product.

## Two uses of permutation symmetry

[Zahra Baghali Khanian, Debbie Leung and Graeme Smith, *From Permutation Symmetry to Communication Bounds and Additivity*](https://arxiv.org/abs/2610.02176v1), Theorem 2, Corollary 3 and Theorem 4, pp. 5–8, restrict the entire block input to be permutation invariant. Their pure-source entanglement-generation converse uses the one-use coherent-information maximum as an upper threshold. Lemmas 14–16 bound a symmetric state by a polynomial multiple of a universal mixture of tensor powers.

[Hayashi–Tomamichel](https://arxiv.org/abs/1408.6894v5), Lemma 1 (2.4)–(2.7), also give a universal state bound with a polynomial factor.

Here the **average** over outcomes has permutation symmetry. A conditional input may break that symmetry and retain the coherent information of a correlated block. In the construction, the symmetrized subnormalized state must fit under one specified product with trace deficit tending to zero. A polynomial multiple of a universal mixture would not give this property.

## Historical channel–state comparison

[Charles H. Bennett, David P. DiVincenzo, John A. Smolin and William K. Wootters, *Mixed-state entanglement and quantum error correction*](https://arxiv.org/abs/quant-ph/9604024v2), §1.4 and Figure 3, describe the one-way protocol as Alice’s measurement followed by Bob’s conditional operation. Their equations (50)–(54) and §§5.3–5.4 compare one-way purification and communication. The Choi-state bound is the inequality in (53). The reverse construction in (52) uses the channel implemented by teleportation through the state. Their equality (54) applies when the channel and state constructions invert each other, including the Bell-diagonal example. Endnote [43] explicitly allows selecting a favorable measurement record when building a code. An analysis of the distillation protocol itself must retain all records and their probabilities.

## Maximizing over input states

The channel coding theorem allows arbitrary correlated inputs for growing blocks. For the origins of the formula see [Seth Lloyd, *Capacity of the noisy quantum channel*](https://arxiv.org/abs/quant-ph/9604015v2), Theorem 3 and note 21, and [Peter W. Shor’s 2002 MSRI lecture notes](https://legacy.slmath.org/workshops/203/schedules/1181/documents/3863/assets/34150), pp. 1–2 and 13–18. Devetak–Winter, Theorem 14 and proof, pp. 9–10, connect this block formula to hashing and forward classical assistance.

The standard channel argument permits an arbitrary purification of a joint input on each block of channel uses. [Igor Devetak, *The private classical capacity and quantum capacity of a quantum channel*](https://arxiv.org/abs/quant-ph/0304127v6), Theorem 5 (36) and Proposition 7 (53), identifies regularized coherent information with unassisted quantum capacity. In (1.5), optimizing over $\sigma$ removes the mean constraint because every block has a mean. Thus (1.6), $Q(N)=\sup_\sigma D_{\to}(\omega_\sigma)$, follows as a corollary of (1.5) and the coding theorem. Here a purified single-use input is repeated independently before collective one-way distillation. The normalized Choi state is just the maximally mixed choice.

[*From complete channel order to capacity and one-way distillation*](https://doi.org/10.5281/zenodo.23349192), Zenodo v1.0 (2026), Lemma 5.1 and Theorem 5.2, pp. 13–14, gives a quantitative comparison for the normalized Choi state. A positive $n$-use witness with input $\rho$ yields its coherent information per use multiplied by $1/(d^n\|\rho\|_\infty)$, where $d$ is the channel input dimension. This proves equivalence of positivity, with an upper bound by quantum capacity.

## From channel coding to a fixed source

[Ciara Morgan and Andreas Winter, *“Pretty strong” converse for the quantum capacity of degradable channels*](https://arxiv.org/pdf/1301.4927v3#page=5), Theorem 2 and Corollary 3, bound the log target rank for entanglement generation by $nQ+O(\sqrt{n\log n})$ at each fixed purified-distance allowance strictly below $1/\sqrt2$. This gives $\limsup_n f_n\le1/2$ at rates strictly above the capacity of a degradable channel. The analogous state result of Leditzky, Datta and Smith above uses an $O(\sqrt n)$ correction.

[Tulja Varun Kondra, Raphael Brinster, Hermann Kampermann, Dagmar Bruß and Nikolai Wyderka, *Sharp Quantum Capacity Thresholds: Exponential Strong Converses for Degradable and Antidegradable Channels*](https://arxiv.org/pdf/2608.01308v1#page=4), Theorems 1 and 4, give exponential decay above quantum capacity for these channel classes. The generalization following (9) permits an arbitrary joint state of reference and input. Compressing the target registers as in §1.1, each refined instrument outcome supplies just such an input and a decoder. Apply the uniform bound to every branch, then sum with its probability.

**Symmetric extensions.** Suppose $\omega$ extends to $RB_0B_1$ with equal $RB_i$ marginals. Purify this extension and perform the Schmidt construction of §1.2 with both Bob registers on the output side. On the occupied input support, the $(a,b)$ reference block of each $RB_i$ marginal is $\sqrt{\lambda_a\lambda_b}$ times the marginal channel’s image of the matrix unit $|a\rangle\langle b|$. The $\lambda_a$ are positive Schmidt probabilities, so the two marginal channels agree. One can reproduce the $B_0$ output from the complementary output by retaining $B_1$. The channel is antidegradable. Thus exponential decay at every positive one-way rate for this source follows from [Kondra et al., (6) and Theorem 1](https://arxiv.org/pdf/2608.01308v1#page=3) and the branch argument. This is a direct consequence of their channel theorem.

**A fixed-input gap.** In general this transfer only applies above $Q(N)$. For the identity channel and nonuniform full-rank $\sigma$, concavity of entropy bounds every admissible ensemble’s average coherent information by $nS(\sigma)$, with equality for a single member $\sigma^{\otimes n}$. Hence $D_{\to}(\omega_\sigma)=S(\sigma)<\ln d_A=Q(N)$. Support compression leaves the gap unchanged.

[Hao-Chung Cheng and Marco Tomamichel, *No information transmission through quantum channels above capacity*](https://arxiv.org/abs/2609.08998v1) prove exponential strong converses and exact regularized exponent formulas for unassisted channel entanglement generation and classical communication (Theorems 4–5, p. 7). Their quantum proof supplies the variation and the local repair used here.

- Lemmas 6–7, pp. 9–10, relate the optimizing density operators to the marginals of a tilted state and turn differentiation at a fixed input into an ordinary entropy difference.
- Lemmas 11–12, pp. 14–16, localize a violation of the Stinespring image to one site. Equations (87)–(91) give the two conditional matrix powers used here at real parameter values.
- Lemma 13, pp. 17–19, repairs the image by projection and replacement. Successive entropy changes involve only conditional entropies on the affected sites. Proposition 14, pp. 19–20, bounds the excess Rényi coherent information uniformly in blocklength. Equation (128) already covers products of different channels. Appendix A gives the test against a maximally entangled target.

The distinction appears in the paragraph after (124) and in Appendix C, pp. 23–24. For channel coding, a repaired input may differ from the original one, and an encoder may prepare a favorable branch deterministically. Distillation fixes the source. Alice’s instrument produces an ensemble with a prescribed average before the channel, so selecting a branch can change the task. Here a Hermitian operator weights the input *inside* the tilted variation. Controlling the resulting conjugation term allows the bound to retain an exponential moment of the original input. Averaging this moment over branches uses the exact product average. A noncommuting weight leads to a conjugated operator in the derivative, which requires a separate estimate.

### Private communication and tilted ensembles

[Hao-Chung Cheng, Christoph Hirche and Marco Tomamichel, *The exact strong converse exponent for private communication over quantum channels*](https://arxiv.org/pdf/2609.38144v1#page=6), Theorem 2.6 and Corollary 6.10, determine the exponent for secret-key transmission and generation under their fidelity criterion. Their [§§3.7–4.3](https://arxiv.org/pdf/2609.38144v1#page=15) reweight the classical labels of an ensemble and repair its output states one site at a time. Their local rejection probability is already quadratic in the tilt parameter. In (4.40) the local map preserves the current tilted label distribution and the untouched marginal. There is no prescribed original product input to recover.

The connection also holds at the level of the variational formula. For pure conditional outputs $[\psi_x]_{BE}$, let $Y$ purify their average. In [Definition 2.1 and Lemma 3.1](https://arxiv.org/pdf/2609.38144v1#page=4) put $s=(\alpha-1)/\alpha$. At fixed outer references $\tau_B,\sigma_E$ the inner value for letter $x$ is $\|v_x\|^2$ with $v_x=(\tau_B^{-s/2}\otimes\sigma_E^{s/2})\psi_x$. To see this, normalize a nonzero $v_x$ and call its marginals $a,b$. In the inner expectation of $\eta^s\otimes\nu^{-s}$, choosing $\eta=a$ gives infimum one over $\nu$ by (3.8). Choosing $\nu=b$ on its support gives $\operatorname{Tr}a^{1-s}\eta^s\le1$ by Hölder, using a faithful approximation if necessary. Summing the letter values and optimizing gives the unweighted quantity $\mathcal Z_s(Y)$ in [Eq. (4.1)](src/variation.tex). This is a specialization of their formulas.

For complementary outputs, ordinary private information on an ensemble of block inputs $(p_j,\rho_j)$ is $I_n(\sum_jp_j\rho_j)-\sum_jp_j I_n(\rho_j)$. This follows by subtracting the two Holevo quantities. The distillation objective is the second term with positive sign and a fixed average input. Theorem 2.2 here varies the input vector itself with an arbitrary Hermitian weight and retains the original input moment in the bound.

## Rényi optimization and the decoder

Put $\alpha=1/(1-s)$ with $0<s<1$. For a normalized pure state $\psi$ on $RBE$, the minimax value of the expectation of $\sigma_B^{-s}\otimes\tau_E^s$ is $\exp[-s\widetilde H_\alpha(R\mid B)]$ in natural units. The infimum is over strictly positive density operators on $B$ and the supremum is over density operators on $E$. This is (19) in the proof of Theorem 10 of [Martin Müller-Lennert, Frédéric Dupuis, Oleg Szehr, Serge Fehr and Marco Tomamichel, *On quantum Rényi entropies*](https://arxiv.org/abs/1306.3142v4), p. 23. Their Proposition 9 also gives the exponential average when conditioning on a classical flag. See independently [Salman Beigi, *Sandwiched Rényi Divergence Satisfies Data Processing Inequality*](https://arxiv.org/abs/1306.5920v6), Theorem 9, (20)–(22), pp. 10–11.

[Masahito Hayashi and Marco Tomamichel, *Correlation Detection and an Operational Interpretation of the Rényi Mutual Information*](https://arxiv.org/abs/1408.6894v5), Lemma 5 (3.11) and Proposition 11 (3.28), give the fixed point and differentiation rule used by Cheng–Tomamichel for $\alpha>1$. Their Appendix B (B.5)–(B.9) already includes powers of a comparison operator on the reference register. The variation here puts an exponential of an input operator **before** the Stinespring isometry. Both the input vector and the Rényi order vary. The proof bounds the extra derivative term uniformly in the number of uses after dividing by blocklength.

For the decoder, the trace inequality for the sandwiched test follows from the Araki–Lieb–Thirring inequality as stated in [Koenraad M. R. Audenaert, *On the Araki–Lieb–Thirring inequality*](https://arxiv.org/abs/math/0701129v2), Theorem 1 (1), with $r=1/s$ and $q=1$. This step also follows directly by scalar Jensen applied in an eigenbasis of the compressed positive operator.

## Continuity at one site

[Debbie Leung and Graeme Smith, *Continuity of quantum channel capacities*](https://arxiv.org/abs/0810.4931v2), Theorem 11 and Lemma 12, pp. 5–6, use successive channel replacements that preserve the other outputs. The same cancellation localizes an entropy change during repair. [Andreas Winter, *Tight uniform continuity bounds for quantum entropies*](https://arxiv.org/abs/1507.07775v6), Lemma 2, pp. 2–3, controls conditional entropy in trace distance independently of the conditioning dimension. With trivial conditioning this suffices for the sublinear entropy loss in the permutation construction.

[Matthew Simon Tan and Ernest Y.-Z. Tan, *Fully quantum fidelity-based entropic continuity bounds*](https://arxiv.org/abs/2610.25299v1) give the angular estimate for conditional entropy in a stronger form. For states on $AD$, Theorem 1 (2), p. 2, and Corollary 2 (69), p. 12, bound the change of $H(A\mid D)$ by $2\operatorname{arcosh}(d_A)$ times the angle $\arccos F$ with **root** fidelity $F$ and natural logarithms. The constant is independent of $D$. Their §3 and Appendix A differentiate along a great circle of purifications. Lemma 9 and Proposition 3 give the spectral and moment bounds underlying the variance estimate. See also Cheng–Tomamichel (74)–(78).

At fixed local dimension, a leakage probability of order $s^2$ in Cheng–Tomamichel’s projection and replacement already leads to an angle of order $s$. Applying Tan–Tan to the two conditional entropies gives an order-$s$ continuity loss per site. This accounts for the square-root blocklength scale at fixed success probability in the absence of an input constraint. To apply it to distillation one still needs a uniform leakage estimate with the input weight present and control of the weighted objective after repair.

## A second channel converse

[Salman Beigi and Marco Tomamichel, *Strong Converses for Quantum Channel Capacities from Blowing-Up Lemmata*](https://arxiv.org/abs/2609.11771v2) give an independent proof for quantum, classical and private communication. Theorem 1 and §5 allow mixed encoded states and arbitrary joint decoders. Theorem 4, (24)–(27), p. 8, pulls the same maximally entangled test through the decoder. A top eigenvector of the compressed test is then used to construct a new input in (40). The conversion to a higher-fidelity code controls the loss of code dimension. The new inputs can have a different average across outcomes. Theorems 2 and 3 concern other channel communication tasks.

## Fixed-error bounds at finite blocklength

[Kun Fang, Xin Wang, Marco Tomamichel and Runyao Duan, *Non-asymptotic Entanglement Distillation*](https://arxiv.org/abs/1706.06221v3), Definitions 1–2, use the same unconditional target overlap. Their Theorem 7, (38)–(40), p. 7, gives a second-order lower bound around coherent information and an upper bound around the Rains bound, also valid for one-way LOCC. Propositions 8–10 obtain matching expansions for pure states and maximally correlated states, including the specified mixture of two Bell states. For arbitrary mixed states, their two first-order quantities can differ. The one-way bound here places the $O(\sqrt n)$ upper correction at $nD_{\to}$ for each fixed positive target overlap. It does not identify a dispersion coefficient or provide a matching expansion.

[Matthew Can and Mark M. Wilde, *One-shot entanglement generation and distillation via Petz recovery and binary hypothesis testing*](https://arxiv.org/abs/2610.31501v1), (2.6)–(2.10), p. 10, use precisely the unconditional one-way criterion. Their equations (2.46)–(2.47) realize any mixed joint state as the output of a channel on a purified input. Their Theorem 3.1 gives a one-shot achievable bound, and §3.4 explicitly contrasts keeping the complete instrument in distillation with selecting a single input for channel coding. Theorem 6.2 (6.8), p. 35, gives an achievable Gaussian correction about the fixed state’s coherent information at positive variance. Proposition 6.4 treats zero variance. The achievable rate is evaluated on a chosen input and supplies no upper bound for other instruments.

## Changes to the resource model

[Piotr Masajada, Aby Philip and Alexander Streltsov, *Correlated Catalysis Removes the Strong Converse for Entanglement Distillation*](https://arxiv.org/abs/2611.03148v1), Definition 1 and Theorem 2 (12), use LOCC with an auxiliary shared state that must be returned with its marginal exactly preserved. For a distillable source they obtain limiting overlap $\min\{1,E_D/R\}$ at any positive rate $R$, even under positive bounds on the output–catalyst mutual information tending to zero. Here $E_D$ is their ordinary LOCC rate. The catalyst can grow with blocklength. The one-way converse here excludes that assistance.
