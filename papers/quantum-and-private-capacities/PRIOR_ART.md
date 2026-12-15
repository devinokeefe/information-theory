# Earlier results on approximation and blocklength for quantum and private capacity

This note compares the theorems with work available on 15 December 2026. Page numbers for external papers refer to the linked versions. The ordinary memoryless capacities $Q$ and $P$ are the suprema of the optimized coherent and private information per use, respectively denoted by $q_h$ and $p_h$ at length $h$. We use $C$ for classical capacity and $c_h$ for the analogous Holevo rate.

Among these sources we found no earlier restriction to a line segment in fixed dimensions as in Theorem 1.1, no earlier fixed-dimensional positive definite result as in Corollary 1.2, and no earlier undecidability result for finite attainment given the correct rational capacity as in Theorem 15.1. We found no earlier version of the product-measurement rigidity theorem (Theorem 1.3) in a more limited search. The one-qubit constant, uniform approximation hardness with growing dimensions and several forms of arbitrarily long delay all have precedents.

## Theorem 1.1 and Corollary 1.2 · What has to vary in the input

**Uniform approximation with variable dimensions already has undecidability results.** The main restriction here is to one line segment for each of $Q$ and $P$. On each segment the capacity has a rational value at zero and a right derivative of halting degree. A one-sided estimate allows a uniform approximation oracle on the dyadic sequence to compute that derivative. The theorem makes no claim about the degree of a particular capacity on that sequence. The two segments have the same derivative and use different channel constructions. The [paper](quantum-and-private-capacities.pdf) gives its proof independently of the recent channel approximation results. Comparisons with posted drafts describe their stated results without assuming those results as inputs. Both Hexagon entries by J. Wang below report primarily AI-generated text.

| Earlier result | Relation to the theorem |
| --- | --- |
| [Xiao, arXiv:2612.19998v1](https://arxiv.org/abs/2612.19998v1), Theorems 1 and 3, pp. 1, 4, §8.3, p. 22, Corollaries 9–10, pp. 28–29 | Even additive error one for $Q$ is impossible uniformly on positive definite rational complex Choi matrices. Xiao gives a separated test with an instance-dependent location and many-one completeness of the strict comparison when the threshold is part of the input. The dimensions vary. |
| [J. Wang, Hexagon 2612.02176v1](https://hexagonmath.org/pdf/2612.02176v1), Theorem 1 and Turing-degree corollary, pp. 2–3 | Fixed-error estimation already has degree $0'$ for $Q,P,C$ and regularized minimum output entropy on real rational matrices. Wang also rules out errors $o(\log d)$, and for the capacities errors $o(\sqrt{\log d})$ under $c_h-q_h\le\delta$ for every $h$, where $d$ is the larger dimension. These results allow growing dimensions. |
| [Bhattacharyya, Mehta and Zhao, arXiv:2601.22471v3](https://arxiv.org/abs/2601.22471v3), Theorems 3.12 and 4.1 and their corollaries, pp. 23–25 | QMA-hardness includes succinct descriptions of degradable channels. The undecidable task there is one-shot zero-error classical communication with restricted entanglement assistance. Their Conjecture 1.5 on p. 9 has a specific pair of fixed capacity thresholds. An approximation result with a variable center does not settle that promise. |
| [Douglas and Mghirbi, Zenodo 23890856, v1.0.1](https://doi.org/10.5281/zenodo.23890856), Theorem 2.1 and Corollary 2.2, pp. 3–4 | Computing $q_h$ at fixed $h$ and enumerating better lower estimates for $Q$ give the upper side of the degree comparison. Their discussion distinguishes strict and closed threshold questions under a specified valid-input convention. |

On fixed dimensions the accuracy in Corollary 1.2 is an input. The positive definite restriction uses a small depolarizing perturbation and an explicit continuity allowance. The resulting curve in §14 is quadratic. The fixed-error conclusion uses tensor powers and therefore enlarges the dimensions. In varying dimensions we claim only the combination of real dyadic entries, positive definiteness and coverage of $P$.

[Wolf, Cubitt and Pérez-García, arXiv:1111.5425v1](https://arxiv.org/abs/1111.5425v1), §1, p. 2, footnote 2, distinguish approximating a capacity from deciding whether it vanishes. Section 3.6, p. 6, asks about deciding zero quantum capacity and, in that case, whether another zero-capacity channel can activate it. Theorem 1.1 concerns numerical approximation.

An earlier obstruction uses long memory. D. Elkouss and D. Pérez-García, [Memory effects can make the transmission capability of a communication channel uncomputable](https://doi.org/10.1038/s41467-018-03428-0), [arXiv v3](https://arxiv.org/abs/1601.06101v3), Main Results 1–2 and (2), pp. 2–3, exclude a uniform algorithm with absolute error $1/5$ for information-stable finite-state channels with rational transition data. Theorem 1, p. 5, (8) and Supplementary Note 4 identify capacity with a probabilistic automaton value. Reset and freeze inputs let the channel exploit a favorable state distribution. In the present problem each channel use is memoryless. Correlations across uses arise from the block input.

[Douglas and Mghirbi, Zenodo 25167150, v1.0.0](https://doi.org/10.5281/zenodo.25167150), Theorems A–C, p. 3, construct a stationary quantum link with fixed local dimensions and unbounded classical memory. Its capacity can be a left-computably enumerable Martin-Löf random real $c$. For one such link, Theorem C and §7.3, p. 16, rule out every computable call budget $b(j)$ eventually for the joint targets of rate at least $c-2^{-j}$ and entanglement infidelity at most $2^{-j}$. Section 14 here concerns the optimized information per use on a sequence of memoryless channels and gives infinitely many failures of each computable cutoff.

## Theorems 1.3 and 13.1 · Recovering a finite action from a block

Several parts of the strategy have close precedents.

* [Xiao](https://arxiv.org/abs/2612.19998v1), §§5–9, varies sampling density and uses a fourth-order entropy comparison to extract common permutations from classical correlations. Proposition 4, pp. 4–5, and §9, pp. 22–28, realize a difference of output entropies of classical-input channels as coherent information to controlled error. The present Haar argument also varies density and compares second and fourth moments. Here the objects recovered are nearly maximally entangled qubit pairs after conditioning on a sparse sample.
* [Wang](https://hexagonmath.org/pdf/2612.02176v1), §§III–VII, pp. 7–24, also encodes permutations by Bell pairs across uses and extracts matchings from arbitrary inputs. The proof uses Pauli subspaces, marginal entropy estimates, raw and hashed observations, and tests for short relations and fixed points. Equations (19)–(21) approximate finite-action optima by a minimum output entropy with a scale growing with the channel dimensions. Proposition 2 converts entropy bounds to simultaneous bounds on three rates.
* The one-qubit constant $1-1/(2\ln 2)$ is the subentropy of $I/2$ in bits. [Jozsa, Robb and Wootters](https://doi.org/10.1103/PhysRevA.49.668) are cited here through [Datta et al., §1](https://arxiv.org/abs/1310.1312v1) and [Wootters, §§1–2](https://arxiv.org/abs/1808.05179v1). For the informational power of this measurement see [Dall’Arno, Buscemi and Ozawa, Theorem 1 and Eq. (3)](https://arxiv.org/abs/1402.0602v2), pp. 3–4. The rigidity assertion here concerns near equality in a product measurement together with nearly maximal entropy on **both** quantum marginals. It gives a matching missing a sublinear number of sites and a sublinear sum of local trace errors. It allows conditioning and makes no global fidelity claim.

Theorem 13.1 controls the secant of each optimized rate by the best score $v_h$ on **exactly** $h$ points, from below by $v_h$ and from above by $v_h+o(1)$ as $u$ tends to zero, uniformly in $h$. The proof gives no rate for this limit. The channel dimensions remain fixed as $u$ decreases. The private-channel proof controls an extra term from mixed ensemble letters by a coherence estimate and recovery. Neither earlier channel approximation theorem is an input to this estimate.

### Theorem A.1 and Corollary A.2 · One test

The computational inputs are [Bowen, Chapman, Lubotzky and Vidick](https://arxiv.org/abs/2408.00110v1), Theorems 7.3–7.4 and the proof of Corollary 7.5, pp. 39–40, and [Bowen, Chapman and Vidick](https://arxiv.org/abs/2501.00173v1), Theorem 2.31, p. 20, and Remark 5.8, p. 133. [Xiao](https://arxiv.org/abs/2612.19998v1), Proposition 2, pp. 3–4, and Appendix B, pp. 30–32, already reduces a machine to a Boolean challenge. [Wang, Hexagon 2612.02176v1](https://hexagonmath.org/pdf/2612.02176v1), §III, p. 7, refs. [26–27], derives undecidability from the same subgroup-test results. There a machine determines a test with a perfect finite action in the halting case and a gap in the other case. To keep the channel dimensions fixed here we need **one fixed test**. The same interpreter is used in the companion work on individual capacity values. The appendix here evaluates an enumeration inside finite actions, represents a weighted sum of all the values with a bounded penalty for failed checks and then reduces the score to a Boolean test on three generators. Each component is recoverable from the sum by monotone approximation.

The precise promise matters here. In Part II, a halting machine gives a perfect signed-permutation strategy with diagonal readable observables and commutation across each sampled edge. In the other case we use only the weak bound $1/2$ on the synchronous supremum, as in Remark 5.8. Excluding a value at least $1/2$ in every finite dimension alone gives this weak bound. The finite sampler in Definition 4.16 and Remarks 4.31–4.32 can be expanded by enumeration, with no efficiency demand. For repeated questions, orthogonality allows a single answer, merging duplicate parity coefficients modulo two.

Part I, Definition 7.1 and Theorems 7.3–7.4 then give a rational test, perfect in the halting case. With maximum answer length $\Lambda\ge1$, rejection probability $\epsilon$ for a finite action yields synchronous loss at most $B\Lambda^4 2^{6\Lambda}\epsilon$ for a universal integer $B$. Thus the gap used in [Appendix A](src/score.tex) before the Boolean reductions can be taken as $(2B\Lambda^4 2^{6\Lambda})^{-1}$. The [direct estimate below](#a-direct-estimate-for-the-subgroup-test) gives an alternative explicit bound.

## Section 14 · Delay along a prescribed sequence

* [Cubitt et al.](https://doi.org/10.1038/ncomms7739), main theorem, p. 4, and [Elkouss and Strelchuk, arXiv:1502.05326v1](https://arxiv.org/abs/1502.05326v1), Theorem 1, p. 2, obtain arbitrarily long finite delays. The latter give $p_k<q_{k+1}$ throughout prescribed initial ranges.
* **Mergen.** Gökhan Mergen, [Unbounded Regularization Horizons for Fixed-Dimensional Quantum Channels](https://raw.githubusercontent.com/gokhanmergen/agentic-information-theory/50cc9bcea0126b9596af9519211b3c5b0f1ecfb9/paper/qubit-capacity-unbounded-horizon/main.pdf), unverified draft dated 12 December 2026, [commit 50cc9bcea0126b9596af9519211b3c5b0f1ecfb9](https://github.com/gokhanmergen/agentic-information-theory/commit/50cc9bcea0126b9596af9519211b3c5b0f1ecfb9), [companion page](https://www.gokhanmergen.com/agentic-information-theory/papers/qubit-capacity-unbounded-horizon.html). Definition 1 and Proposition 1, pp. 6–7, distinguish a common exact length from a uniform approximation length. A horizon at each fixed positive error can exist even if no computable bound is available as the error decreases. Lemma 4, p. 20, gives the padding argument for $q_h$ also used in §14. Theorems 1–3 use independent Pauli noise, a logarithmic determinant expansion and a repetition code. Theorem 3, Eq. (29), p. 18, reports a qubit Pauli channel for each $k$ with a gap of at least $(7/500)2^{-35}/k$ between capacity and every optimized **per-use** rate through $k$. Theorem 4 transfers the bound by padding. Equation (30) gives a lower bound proportional to inverse tolerance, compatible with a computable cutoff. Section V.B, items 2–3, p. 23, asks whether a single channel can miss capacity at every finite length and whether a computable bound exists for qubits. Theorem 15.1 gives examples of nonattainment in larger dimensions and makes the decision problem undecidable even given the correct rational value. The affine-family obstruction rules out computable cutoffs in its dimensions without requiring any one member to have a noncomputable value.
* [Bhalerao et al., arXiv:2612.22841v1](https://arxiv.org/abs/2612.22841v1), Theorem 3 and Proposition 4, pp. 5–6, give qubit depolarizing examples with $q_j=0<Q$ for all $j\le N$, and separate low-noise examples with $P>\max_{j\le N}p_j$ even though $Q=q_1$. The parameter can depend on $N$. Their Theorems 1–2 and [Mao and Fang, arXiv:2612.20522v1](https://arxiv.org/abs/2612.20522v1), Theorems 1.1 and A.1, pp. 2, 12–16, also identify regimes of one-use quantum optimality.
* [Xiao](https://arxiv.org/abs/2612.19998v1), Corollary 10, p. 29, and [Wang](https://hexagonmath.org/pdf/2612.02176v1), blocklength corollary, p. 3, already defeat arbitrary computable cutoffs with an instance that can depend on the cutoff. Xiao gives a shortfall greater than one for $Q$ on positive definite complex rational data. Wang obtains an arbitrary constant shortfall for all three rates simultaneously.
* [Wang, Hexagon 2612.01876v1](https://hexagonmath.org/pdf/2612.01876v1), Corollary 5 and Theorem 6, pp. 10–11, allow a computable cutoff rule $\ell$ that can inspect the entire description. In Corollary 5 both $q_h$ and $p_h$ vanish through $\ell(N)$, with positivity later equivalent to halting. For any prescribed rational $r\ge0$ and rational $\varepsilon>0$, Theorem 6 has $q_h=p_h=r$ through the cutoff. The undecidable alternatives are $Q=P=r$ and $r<Q\le P\le r+\varepsilon$.

Here one computable sequence is specified for each capacity. For every total computable $f$, **infinitely many** $j$ have shortfall greater than $2^{-j}/j$ through length $f(j)$. This conclusion concerns shrinking errors. It follows from the direction of the secant bounds, their limit and the degree of the test value. The general distinction between convergence and effective convergence for normalized superadditive sequences is older, see [Boche, Böck and Deppe, arXiv:2010.09896v5](https://arxiv.org/abs/2010.09896v5), Theorems 21 and 27, pp. 16, 20.

## Theorem 15.1 · Exact attainment when the answer for the rate is supplied

[Wu and Yunkai Wang, arXiv:2510.04527v2](https://arxiv.org/abs/2510.04527v2), p. 3 and Remark V.7, p. 18, and [Bhattacharyya, Mehta and Zhao](https://arxiv.org/abs/2601.22471v3), Question 2, p. 3, distinguish an individual channel requiring unbounded length from a family requiring arbitrarily large lengths. [Iyer et al., arXiv:2612.21041v1](https://arxiv.org/abs/2612.21041v1), Theorem 6.1, p. 55, proves nonattainment in the auxiliary dimension for a symmetric-side-assisted capacity. Proposition 6.11, pp. 73–74, also gives a single unassisted channel with no finite optimizing length, using a countably infinite direct sum. Their §6.4 leaves finite-dimensional unassisted nonattainment open. [Baghali Khanian, Leung and Smith, arXiv:2610.02176v1](https://arxiv.org/abs/2610.02176v1), Corollary 3, p. 6, and discussion, p. 19, concern a restriction to permutation-invariant inputs.

Exact zero versus positivity is another distinct question. The [first Zenodo manuscript, v1.0](https://doi.org/10.5281/zenodo.23349086), Theorems 2.2–2.3, pp. 3–4, concerns complete information orders and a reference-assisted divergence defect. Its [companion, v1.0](https://doi.org/10.5281/zenodo.23349192), Theorems 1.1–1.2, pp. 2–3, transfers order hardness to positivity of ordinary $Q$ and $P$. Both manuscripts credit AI systems and list Harjas Sandhu as contact. [Wang, Hexagon 2612.01876v1](https://hexagonmath.org/pdf/2612.01876v1), Theorem 1, p. 1, Corollary 5 and Theorem 6, pp. 10–11, also obtains exact positivity and undecidable strict improvement over a prescribed rational plateau through a computable cutoff. The eventual improvement can be arbitrarily small.

Theorem 15.1 supplies the exact rational capacity in **both** cases. In [Wang, Theorem 6](https://hexagonmath.org/pdf/2612.01876v1) the supplied rate is an initial plateau, so the capacity can exceed it. The deciding event is equality at some finite length. The reduction uses a finite-dimensional real dyadic channel, with dimensions allowed to depend on the machine. It builds tests of supremum one whose perfect finite actions correspond to halting. The finite-block estimate transfers equality to the channel. This part uses neither an approximation oracle nor the universal interpreter.

### A different regularization in channel discrimination

[Xu and Fang, arXiv:2611.02425v2](https://arxiv.org/abs/2611.02425v2), Theorem 3.1, pp. 5–6, consider the regularized channel relative entropy of a pair of channels. When finite, it is attained at some finite length exactly when it is attained at length one. Remark 5.5, pp. 20–21, gives pairs whose first improvement comes after any prescribed cutoff. Theorem 6.4, pp. 23–24, gives nonattainment at every finite length for almost every pair in input and output dimensions at least two. With a positive definite second Choi matrix, Theorems 7.4 and 7.7, pp. 28, 33–34, give an effective sufficient blocklength and, for rational data in fixed dimensions, a polynomial-time approximation in the input size and inverse tolerance. Our objectives concern communication over a single channel.

## Capacity problems and blocklength

These catalogues supply problem statements and context. The status labels are editorial snapshots, so they cannot establish priority or validate a proof. All four entries were accessed on 15 December 2026.

**U4.** Open Quantum Problems, [Computability of memoryless quantum capacity](https://openquantumproblems.com/p/U4), question, *Definition*, *Progress* and *What remains open*. The input is an explicit rational or algebraic Choi matrix with a positive rational tolerance. The target is an algorithm for ordinary unassisted quantum capacity with unrestricted running time. The entry separates this from hardness for succinct circuits, restricted zero-error tasks and channels with memory. The affine-family result addresses U4 directly. Uniform approximation already fails on dyadic data in a fixed pair of dimensions. The private-capacity conclusions concern a companion question.

**Zoo.** Quantum Information and Quantum Computation Open Problem Zoo, [Computability of ordinary quantum capacity](https://qiqc-op.com/problem/op_54aa8f0f61ecc5b1/), record op_54aa8f0f61ecc5b1, revision of 30 November 2026, equations (1)–(3) and *Comment*. The entry specifies a uniform algorithm with error at most $2^{-k}$ and allows exact algebraic Kraus matrices or an algebraic circuit description. An algebraic Choi matrix admits an effective algebraic Kraus decomposition by taking its positive square root and reshaping the columns. Thus the explicit-matrix version applies to the affine family. No exact synthesis result for an arbitrary prescribed gate set is needed. The failure of a universal blocklength in (3) by itself leaves unrestricted approximation undecided.

**AIT.** Agentic Information Theory, [Bounded-Letter Regularization and Computability of Quantum Capacity](https://www.gokhanmergen.com/agentic-information-theory/problems/quantum-capacity-single-letter.html), entry marked 12 December 2026, *Statement*, *Lean 4 formalization* and *Attempts*. The formal statement asks for a single exact blocklength at each dimension pair. The prose also asks about approximation. The 2 December attempt explains why compactness gives a uniform approximate length at fixed tolerance, and why an effective choice is tied to computability. The 11 December attempt (claims 2–3) and 12 December review (claim 4) report an inverse-error lower bound on the uniform length for qubit Pauli channels, using a repetition code and a short-block entropy estimate. The entry marks those attempts unverified and identifies hypotheses still used in the formal argument. An inverse-error lower bound alone allows a computable length. The affine-family result uses much larger fixed dimensions and, for both ordinary quantum and private capacity, gives a sequence indexed by $j$ on which every computable cutoff in $j$ infinitely often misses the accuracy $2^{-j}/j$. It does not establish the corresponding computability claim for qubit channels.

**C1.** Open Quantum Problems, [Structural formulas for quantum channel capacities](https://open-quantum-problems.vercel.app/p/C1), *Definition* and *What remains open*, especially *Scope*. The question seeks formulas or sufficient conditions for additivity on specified families. It distinguishes quantum capacity from minimum output entropy and classical capacity, and directs the general computability question to U4. The affine-family obstruction excludes an effective formula uniformly applicable to that family. It leaves tractable subclasses and the classification of additivity criteria separate.

### Cubitt, Elkouss, Matthews, Ozols, Pérez-García and Strelchuk (2015)

[Unbounded number of channel uses may be required to detect quantum capacity](https://doi.org/10.1038/ncomms7739), *Nature Communications* **6**, 6739. See the theorem on p. 4 and [Supplementary Note 1](https://static-content.springer.com/esm/art%3A10.1038%2Fncomms7739/MediaObjects/41467_2015_BFncomms7739_MOESM82_ESM.pdf), Lemmas 3–4, pp. 5–7. The [preprint](https://arxiv.org/abs/1408.5115v1) appeared as *Unbounded number of channel uses are required to see quantum capacity*.

For each prescribed $n$, the authors construct a channel with zero optimized coherent information at $n$ uses and strictly positive coherent information at some greater length. Padding by a pure input shows that every shorter optimum also vanishes. The proof uses an erasure probability strictly below one, as required by Lemma 4. The dimensions grow with the construction. This result alone leaves open whether a cutoff can be computed from a channel description. Lemma 1 of the supplement also gives the familiar reduction to a definite switch setting when the measured setting reaches the receiver.

## Channel coding formulas

### Shor (2002)

[Quantum error correction](https://legacy.slmath.org/workshops/203/schedules/1181), MSRI workshop *Quantum Information and Cryptography*, 4 November 2002. Reference [34] in Devetak’s [arXiv v6](https://arxiv.org/abs/quant-ph/0304127v6) cites the talk as *The quantum channel capacity and coherent information*. See the [handwritten notes](https://legacy.slmath.org/workshops/203/schedules/1181/documents/3863/assets/34150), PDF pp. 1–2, 5–9 and 13–18.

Shor states the regularized coherent-information formula and sketches achievability by random subspace coding, recovery and a typical-subspace reduction. The notes flag outstanding estimates, including control of orthogonal random vectors on PDF p. 13. They document the history of the quantum coding theorem. Devetak supplies the proof used for the capacity formulas.

### Lloyd (1997)

[Capacity of the noisy quantum channel](https://doi.org/10.1103/PhysRevA.55.1613), *Physical Review A* **55**, 1613–1622. See the [preprint](https://arxiv.org/abs/quant-ph/9604015v2), pp. 8–9, Theorem 3, note 21 and Appendix 3, pp. 17–18.

Lloyd identifies the output entropy minus entropy exchange as a coding rate and proposes random coding in a typical subspace. The converse in the outline is restricted to typical codewords. The final paragraph allows grouping symbols to improve the rate. This is an early source for the coherent-information approach. The unrestricted formula in §1.1 uses the regularized theorem below.

### Devetak (2005)

[The private classical capacity and quantum capacity of a quantum channel](https://doi.org/10.1109/TIT.2004.839515), *IEEE Transactions on Information Theory* **51**, 44–55. See [arXiv v6](https://arxiv.org/abs/quant-ph/0304127v6), §3 (30)–(31), p. 9, Theorem 5 (36), p. 11, and Proposition 7 (53), pp. 14–15.

Equation (1.2) uses the two regularized channel formulas. For quantum transmission the block objective is maximum coherent information. For private messages it is the maximum of $I(X:B)-I(X:E)$ over ensembles of block inputs, with Eve holding the full complementary output. The difference equals the coherent information of the average input minus the average coherent information of the letters. Mixed letters are allowed and matter for the latter optimization. The proof achieves private communication without a public channel and controls Eve’s quantum mutual information, including for collective measurements. The formulas give lower bounds from finite blocks and leave their convergence rate unspecified.

## Continuity under perturbations

### Leung and Smith (2009)

[Continuity of quantum channel capacities](https://doi.org/10.1007/s00220-009-0833-1), *Communications in Mathematical Physics* **292**, 201–215. See [arXiv v2](https://arxiv.org/abs/0810.4931v2), Theorem 11, Lemma 12 and Corollaries 13–15, pp. 5–7.

Replacing one channel use at a time leaves the reduced state on all other outputs and the reference unchanged. Thus each entropy change is a conditional entropy change on a single output. This yields continuity uniform in the blocklength after normalization, even for entangled inputs. Section 14 uses this argument to mix in a small amount of a full-rank replacer channel. The source uses the full diamond norm. The manuscript uses half that norm and Winter’s sharper inequality. The output dimension enters the modulus, so it must be tracked as dimensions vary.

### Winter (2016)

[Tight uniform continuity bounds for quantum entropies: conditional entropy, relative entropy distance and energy constraints](https://doi.org/10.1007/s00220-016-2609-8), *Communications in Mathematical Physics* **347**, 291–313. See [arXiv v6](https://arxiv.org/abs/1507.07775v6), Lemma 2, pp. 2–3, and the observation after Remark 3.

With trace distance $t=\lVert\rho-\sigma\rVert_1/2$ and $d=\dim A$, the change in $S(A\mid R)$ is bounded by $u(t)=2t\log d+(1+t)h_2(t/(1+t))$. The conditioning dimension is absent. For a channel perturbation of half diamond norm at most $t$, telescoping gives $2u(t)$ for the normalized coherent information optimum and $4u(t)$ for private information. These bounds pass to the respective capacities.

## Concentration in the affine-family construction

**McDiarmid.** Colin McDiarmid, [Concentration](https://www.math.cmu.edu/~ctsourak/T797003/Readings/concentration/mcdiamird-conc-survey.pdf), version dated 30 May 1998, Theorem 3.1 (pp. 10–11), Lemma 2.6 (pp. 7–8), the argument on p. 17 and proof of Theorem 3.14 (pp. 26–27). The survey presents McDiarmid’s earlier method of bounded differences for independent variables. Section 10 includes the short proof it needs. After fixing the draws and routing, each coordinate affects only a bounded number of terms because each matching is one-to-one. The centered exponential moment under the uniform product law is consequently at most $\exp(O(nu^2))$. The relative entropy inequality then bounds the change in expectation under a law of divergence $d$ bits by $O(\sqrt{nd})$. Independence is needed only for the reference law. Section 4.4, Lemma 4.13, gives a second route through an expected Hamming distance bound with divergence measured in nats.

## Measurement and recovery in the affine-family proof

**Subentropy.** The attribution to Richard Jozsa, Daniel Robb and William K. Wootters, [Lower bound for accessible information in quantum mechanics](https://doi.org/10.1103/PhysRevA.49.668), *Physical Review A* **49** (1994), 668–677, is indirect. The original abstract and metadata were available, and the two accounts below were read in full.

* [Datta, Dorlas, Jozsa and Benatti, Properties of subentropy](https://arxiv.org/abs/1310.1312v1), pp. 1–3 and the remark after Theorem 1, p. 5, describe the sharp lower bound on accessible information at fixed ensemble mean. The display before Eq. (5) gives the maximum subentropy, attained at $I/d$. For $d=2$ the value in nats is $\ln 2-1/2$.
* [Wootters, A Classical Interpretation of the Scrooge Distribution](https://arxiv.org/abs/1808.05179v1), §§1–2, pp. 1–6, Eqs. (2)–(3) and (20), reviews the bound and its attainment for pure-state ensembles. Accessible information optimizes the measurement for a given ensemble. Informational power optimizes the ensemble for a given measurement.

**DBO.** Michele Dall’Arno, Francesco Buscemi and Masanao Ozawa, [Tight Bounds on Accessible Information and Informational Power](https://arxiv.org/abs/1402.0602v2), v2, 21 May 2014, §II, Definition 2, Theorem 1, Eq. (3) and the discussion following the proof (pp. 3–4). The lower bound on informational power of rank-one measurements is attained by the continuous Haar measurement. At dimension two it is $c_H=1-1/(2\ln 2)$ bits. For a pure input the same value follows directly from rotational symmetry. For a unit Bloch vector $r$ and a point $x$ drawn under the uniform reference measure on the sphere, the density value $1+r\cdot x$ is uniform on $[0,2]$, giving divergence $\frac12\int_0^2 t\log_2 t\,dt=c_H$. The product-measurement theorem further analyzes near equality for correlated states on two arrays of qubits. This rigidity conclusion goes beyond the informational power of a single measurement.

**Berta.** Mario Berta, Matthias Christandl, Roger Colbeck, Joseph M. Renes and Renato Renner, [The Uncertainty Principle in the Presence of Quantum Memory](https://arxiv.org/abs/0909.0950v4), v4, 1 March 2011, Eq. (2) (p. 2) and Supplementary Information, Theorem 1 (p. 6). For two mutually unbiased qubit bases the largest squared overlap is $1/2$, so the sum of their outcome entropies conditioned on the same quantum memory $K$ is at least $1+S(Q\mid K)$. Averaging a common rotation and bounding each unconditioned binary entropy by one gives $I(K:X_0)\le (1-S(Q\mid K))/2$ for the Haar outcome. The basis choice is independent of $K$, and the rank-one outcome projector determines the conditional memory state. The application to random subsets uses the chain rule and separate entropy deficit estimates.

**FR.** Omar Fawzi and Renato Renner, [Quantum conditional mutual information and approximate Markov chains](https://arxiv.org/abs/1410.0664v3), v3, 21 January 2015, Theorem 5.1, Eq. (102) (p. 15), Eqs. (3) and (6) (p. 2). For each fixed probe bit and each sign of positive probability, take $A=D_0 Z$, $B=G$ and $C=O$ in the normalized state conditioned on that sign. The theorem gives a recovery channel $G\to GO$ achieving root fidelity at least $2^{-I_s/2}$, where $I_s=I(D_0 Z:O\mid G)$ in that state. Since the setting register $D_0$ belongs to the untouched system, one map works for the mixture with all settings recorded. Averaging the trace errors over signs bounds each subnormalized setting and sign block, since the number of equally likely settings is fixed. This is enough to extract the Fourier coefficient of the probe phase. No claim of proximity to an exact Markov chain is needed.

**FvdG.** Christopher A. Fuchs and Jeroen van de Graaf, [Cryptographic Distinguishability Measures for Quantum Mechanical States](https://arxiv.org/abs/quant-ph/9712042v2), v2, 3 April 1998, Proposition 1, Eq. (17), Eqs. (24)–(26) and Theorem 1, Eq. (46) (pp. 11, 13–14, 17). For normalized states and root fidelity $F$ their bound is $1-F\le \frac12\lVert\rho-\sigma\rVert_1\le\sqrt{1-F^2}$. The two inequalities serve different purposes. In the binary test, purifications of overlap $F$ bound the equiprobable ensemble’s Holevo information by $h_2((1+F)/2)$. Information approaching one bit forces $F\to0$, giving projective discrimination error at most $F/2$. For probe recovery, the other inequality bounds the full trace norm error by $2\sqrt{1-2^{-I_s}}\le2\sqrt{(\ln2)I_s}$. Cauchy–Schwarz controls its average without a lower bound on the sign probabilities.

## A direct estimate for the subgroup test

This argument supports the use of [Bowen, Chapman, Lubotzky and Vidick, Theorem 7.3](https://arxiv.org/pdf/2408.00110v1#page=39) in Appendix A. It gives a direct estimate in the notation of Part I, using its Definition 7.1 and Claim 6.21. The estimate avoids relying on specific constants from the intermediate repair argument. For example, the vertex marginal on p.42 is half the incident edge mass, a factor to keep when reading the significance calculation on p.44. Some triangle inequalities on pp.48–49 also need slack to account for earlier changes. These numerical issues do not change the assertion of Theorem 7.3.

Use a tailored game with maximum answer length $\Lambda\ge1$. Remove questions of zero incident probability. If necessary add an ignored bit to one remaining question to make $\Lambda$ positive. Replace any loop by its unary predicate paired with a fresh zero-length dummy question. The readable string at both appearances of the original question is the same and matching variable coefficients combine modulo two, with the constant included once. There is no change of value in the synchronous model since projections for distinct answers to one question are orthogonal. The perfect signed strategy extends to the dummy question by the identity. The resulting edges have distinct endpoints. The following proof also permits ordered edges and a distribution having several tests with the same pair of endpoints.

Let $\sigma$ be a finite permutation action with rejection probability $\epsilon$ in the associated test. Double it by disjoint union to ensure even cardinality without changing the rejection probability. Write $\epsilon_x$ for rejection probability conditional on an edge incident to $x$. Then

$$
\mathbb E_{xy}[\epsilon_x+\epsilon_y]=2\epsilon.
$$

### A repair at each question

For $D_x=S_x\cup\{J\}$, write a letter also for its permutation. Mark a point $p$ at $x$ if it fails any of the following conditions.

* $Jp\ne p$ and $A^2p=p$ for every $A\in D_x$.
* $ABp=BAp$ for every distinct pair in $D_x$.
* $Xp=p$ or $Xp=Jp$ for every readable $X\in S_x$.

The fraction marked is at most $(\Lambda+2)^2\epsilon_x$. Indeed, apart from commutation, violation of a condition implies failure of a check at every incident edge. For readability use $J^2p=p$ or count the failure of this earlier condition. For each commutator, its fraction of moved points equals the fraction of disagreements between the two products by bijectivity and invariance of Hamming distance. There are at most $\binom{\Lambda+1}{2}$ pairs. The stated bound thus follows by a union bound without any convention on commutator orientation.

Order $D_x$. Let $G_x$ consist of points whose images under **all** increasing squarefree products of these letters, including the empty product, are unmarked. Its complement has fraction at most

$$
2^{\Lambda+1}(\Lambda+2)^2\epsilon_x.
$$

For $p\in G_x$, the set of these images is invariant under every generator in $D_x$. To see this, prepend a letter to an increasing word and move it rightward to its ordered position, cancelling equal adjacent letters as needed. Every suffix at which a commutation or cancellation is performed is an increasing squarefree word in the original letters. Its value at $p$ is unmarked, which licenses the relation. This proves closure and hence invariance by finiteness. Every point in this set of images lies in $G_x$, since its own images remain in the same unmarked set. Thus $G_x$ itself is invariant.

Keep $J$ on the union of the $G_x$. This union consists of disjoint two-cycles of $J$, so the complement can be paired arbitrarily. For $X\in S_x$, keep $X$ on $G_x$ and use the identity off $G_x$. All these maps are permutations. They satisfy Checks 1–3 exactly and give a Z-aligned permutation strategy.

### Cost of the repair

Fix an edge $xy$ and a point $p\in G_x\cap G_y$ passing the original test. The readable choices are unchanged. In Check 4 every required word has the form $J^jXY$, with $X$ and $Y$ words from $S_x$ and $S_y$ respectively. If it fixed $p$ originally then

$$
Yp=(J^j X)^{-1}p.
$$

The left side is unchanged by invariance of $G_y$, the right side by invariance of $G_x$. Thus the check still passes. Averaging shows that rejection probability after repair is bounded by

$$
\epsilon' \le (1+2^{\Lambda+2}(\Lambda+2)^2)\epsilon .
$$

[Proposition 8.4, equation (8.3)](https://arxiv.org/pdf/2408.00110v1#page=44) now yields a finite-dimensional synchronous strategy with loss at most $2^{2\Lambda+1}\epsilon'$. This suffices for the uniform bound in Theorem 7.3 and provides an explicit computable gap from the expanded game length alone.

### A direct comparison of losses

A slightly stronger estimate follows from [Claim 6.21](https://arxiv.org/pdf/2408.00110v1#page=35). Suppose the repaired action has $2n$ points. Use the $n$-dimensional space of functions odd under $J$. The commuting local involutions for question $x$ have an orthonormal basis of joint eigenvectors on this space, chosen separately on each orbit $O_x$. Take analogous bases for $y$. The normalized trace rule for the synchronous strategy gives weight $|\langle v,u\rangle|^2/n$ to an eigenvector pair.

Fix orbits $O_x,O_y$ with nonempty intersection $I$. For vectors $v,u$ on the two respective orbits, summing $|\langle v,u\rangle|^2$ gives the trace of the product of the two orbit projections on the odd space. This product projects onto the odd space supported on $I$. Since $I$ is a union of $J$-pairs, the trace is $|I|/2$. Thus the law of the orbit pair is exactly the law induced by sampling a uniform root.

Readable outcomes are constant on $I$ by commutation at each vertex. If every root in $I$ passes, then each Check 4 equation says the product $J^jX$ on $O_x$ and the product $Y$ on $O_y$ agree throughout $I$. Both products are involutions. Their common map preserves $I$. An eigenvector pair violating this equation has opposite eigenvalues for the two products, so its inner product on $I$ vanishes by invariance. The full inner product equals this restriction because the supports lie in the two respective orbits. Such pairs therefore have zero weight. If some root in $I$ fails, the fraction failing in $I$ is at least $1/|I|\ge 2^{-\Lambda-1}$ since a local orbit has size at most $2^{\Lambda+1}$. Bounding the conditional loss there by one gives a total quantum loss at most $2^{\Lambda+1}\epsilon'$.

Thus if the game value is at most $1/2$, every finite action rejects with probability at least

$$
\frac{1}{2^{\Lambda+2}\bigl(1+2^{\Lambda+2}(\Lambda+2)^2\bigr)}.
$$

### Completeness

Conversely suppose the game has a perfect Z-aligned permutation strategy commuting along edges. A signed permutation acts on the two signed copies of each coordinate by sending a signed basis vector to its image. This realizes the original representation on the odd subspace for the sign flip $J$ and preserves commutation. Checks 1–3 hold everywhere. For each positive-probability edge take an orbit of the joint action of both endpoints and $J$. All generators commute on this edge, so all readable choices are constant throughout the orbit. On the odd subspace supported there, every member of a common eigenbasis has a joint outcome of positive probability. Each Check 4 word therefore acts as the identity on this subspace by perfect acceptance and the parity rule. A permutation acting trivially on all $e_p-e_{Jp}$ fixes each $p$ in the orbit, since the coefficient $+1$ identifies $p$. Thus every required word fixes every root, which proves perfect acceptance of the subgroup test.
