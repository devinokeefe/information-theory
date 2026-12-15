# Related results and scope

This note compares the claims in the manuscript with public work available on 15 December 2026. The page and equation numbers below refer to the linked versions. They matter because the two Burri preprints were reorganized in April 2026.

## The additivity threshold

The quantity considered here minimizes the sandwiched Rényi divergence from a fixed bipartite state to a product of **two freely chosen states**. This is Eq. (21) of [Li and Yao](https://arxiv.org/pdf/2209.00554v5) and Eq. (2.21) of [Burri](https://arxiv.org/pdf/2406.01699v3). Holding the first factor at the marginal gives a different problem, even for pure states, as Burri illustrates in Remark 9.

* Li and Yao conjectured additivity on arbitrary products for $1/2 \leq \alpha < 1$ in the second paragraph after Eq. (54), p. 13. Their decoupling theorem uses the regularized quantity.
* Burri proved additivity on $[2/3,\infty]$ in Theorem 3(d) of the [published article](https://doi.org/10.1109/TIT.2026.3677886), IEEE Transactions on Information Theory 72 (2026), 4115–4139, p. 4122. The display in the journal is unnumbered. It is Eq. (3.31) on p. 14 of [arXiv v3](https://arxiv.org/pdf/2406.01699v3#page=14). Other equation numbers below refer to v3. The dual order $\alpha/(2\alpha-1)$ stays at most two on the part of this range below one. That bound enters the exchange of optimizations in Eq. (E.21) and the multiplicativity argument in Lemma 5(b). The ordered optimization in Eq. (3.32) has a wider domain than the exchange in Eq. (3.33). Burri's Theorem 2(d) covers $[1/2,2]$ for **Petz** divergence.
* [Rubboli, Regula, Berta, Lami and Tomamichel](https://arxiv.org/pdf/2611.08254v1#page=46), §IV.D.2, Eq. (229) and the next paragraph, ask whether additivity extends to the full data-processing range. Their Eq. (51) concerns independent pairs and Eq. (53) concerns repeated copies.
* [He](https://doi.org/10.5281/zenodo.25058379), Theorem 1, gives failures for the doubly minimized **Petz** quantity at small positive orders, including a full-rank two-qutrit example at $1/20$. Petz and sandwiched divergences lead to different tests here.
* The manuscript supplies the converse on the remaining orders. At each $1/2 \leq \alpha < 2/3$ it exhibits a state whose tensor square has strictly smaller information than twice its one-copy value. The order-half example uses a separate construction. The interior construction can depend on the order. Rational perturbation preserves strictness and permits full rank. The positive half of the sharp threshold is Burri's theorem.

Two related additivity results apply with a prescribed first reference. [Hayashi and Tomamichel](https://arxiv.org/pdf/1408.6894v5), Lemma 7 and Proposition 8, prove additivity and a finite-block pinching bound for the state quantity under this restriction. [Li and Xu](https://arxiv.org/pdf/2603.16722v1), Theorem 4, maximize over channel inputs and tie the first comparison factor to the input marginal in Eq. (11). At order one half the fidelity is symmetric in its two arguments, yet freeing a marginal still changes the optimization.

In [Burri's companion paper](https://arxiv.org/pdf/2406.03213v3), correlation detection has a direct exponent governed by Petz orders below one and a strong converse exponent governed by sandwiched orders above one. Theorems 1 and 3 concern alternatives with symmetry constraints. The present counterexamples concern the sandwiched quantity below one, with arbitrary reference states on each side of the bipartition.

## Classical and classical–quantum pairs

The classical two-reference problem already has an additivity theorem. [Tomamichel and Hayashi](https://arxiv.org/pdf/1511.04874v3) define it in Eq. (58). Their Appendix A-C, Eqs. (165)–(168), gives the repeated-copy argument for orders above $1/2$. [Lapidoth and Pfister](https://arxiv.org/pdf/1607.02330v4) prove additivity for arbitrary independent pairs at every nonnegative order in Lemma 12. At order $1/2$ their Lemma 6 gives the largest singular value of the entrywise square root of the probability table.

The manuscript gives a direct proof for two classical–quantum states whose **classical registers are on the same side**. Their conditional states can fail to commute. After dephasing the classical side and optimizing its comparison law, one must still optimize over a joint quantum reference across copies. The argument of taking products of stationary optimizers has precedents in the classical proof above and in [Cheng and Gao](https://arxiv.org/pdf/2304.12055v2), Proposition 23(3), for the fully quantum problem at finite orders above one.

At order one half the remaining objective is an average of **squared** fidelities, as in [Kueng and Ferrie](https://arxiv.org/pdf/1503.00677v2), Eqs. (2)–(3). The additivity statement at this endpoint also follows from a general theorem of [Kochanowski](https://arxiv.org/pdf/2610.04023v1). For a classical–quantum ensemble $(p_i,\rho_i)$, take the completely positive map

$$
\Phi(X)=\bigoplus_i p_i\sqrt{\rho_i}\,X\sqrt{\rho_i}.
$$

By Corollary 2.6 its output $(1,1/2)$ quasi-norm on a state $X$ is the objective above. Lemma 4.2 and Remark 4.3 give multiplicativity of the induced $1\to(1,1/2)$ norm. For $1/2<\alpha<1$ the same reduction has input index $\alpha/(1-\alpha)>1$, beyond the stated input index of Lemma 4.2.

[Vuong, Corollary 1.2, pp. 3–4](https://doi.org/10.5281/zenodo.25179211), proves additivity of entanglement of purification for $1\le p\le\infty$ for a binary classical–quantum factor paired with any bipartite state. At infinity the identity below gives the corresponding statement for $I_{1/2}$. Proposition 8.1 overlaps at that endpoint when at least one classical alphabet is binary. It allows arbitrary alphabet sizes on the same side and extends to the interior interval for $I_\alpha$. In Theorem 9.1 each copy is entangled. Projecting locally onto a register pair with label $-$ leaves the Bell state $\Phi_-$ with positive probability, which is impossible for a separable state. Both copies therefore fall outside Vuong’s hypothesis.

## Coherent copies of a classical basis

A maximally correlated state is supported on the span of the vectors $|x,x\rangle$. Its off-diagonal coefficients can be nonzero. Burri's Theorem 3(q)–(s) covers independent complements, pure states and states diagonal in a product basis. These include special cases of this family. Theorem 3(j) gives an asymptotic formula using permutation-invariant comparison states on the additive side of the threshold.

For the mixed family the manuscript obtains a one-copy optimization for the **regularized** value over $[1/2,2/3]$. In the interior it also identifies when the excess over the extensive term is bounded and when it grows as $\alpha\log n/[2(1-\alpha)]+O(1)$. A separate orthogonal-basis criterion characterizes equality at a finite block length. The trine example illustrates why bounded excess alone does not imply equality.

Multiplicativity of the auxiliary maximum $T$ also follows from [Rubboli and Tomamichel, Theorem 6](https://arxiv.org/pdf/2211.12804v3#page=13). For $\gamma<1$, set $H=K^\dagger K$, $Z=\operatorname{Tr}H^{\gamma/(1-\gamma)}$ and $\eta=H^{\gamma/(1-\gamma)}/Z$. Their Eq. (1), in natural units, gives

$$
\log T=(1-\gamma)\log Z-\gamma\min_{\delta\ \text{diagonal state}}D_{1-\gamma,\gamma}(\eta\Vert\delta).
$$

Both terms on the right are additive. The manuscript's interpolation and sampling arguments identify this auxiliary optimization with the regularized product problem after rescaling. Theorem 9 and Propositions 10 and 16 of Rubboli and Tomamichel concern comparison against **all separable states**. Mixtures of products are allowed there. In particular the two-copy violation for antisymmetric states in their Eqs. (106)–(107) does not imply a violation for product comparisons.

For a mixture of two Bell states, [Bromley, Cianciaruso, Lo Franco and Adesso](https://arxiv.org/pdf/1404.1409v3) report the one-copy order-half value in Bures-distance notation. Their Eqs. (1), (2), (36) and (55) give best product squared fidelity $1/2$. The general Bell-diagonal ansatz in Eq. (38) has numerical support. Their subadditivity inequality on p. 11 compares three distances on the same state. The manuscript proves the endpoint directly. At every interior order one fixed nonuniform binary mixture has strict excess at **every finite block length**, with the logarithmic correction above. This conclusion compares each block with its regularized limit. The two-copy counterexamples to additivity are a separate statement.

[Misra, Biswas, Pati, Sen(De) and Sen](https://arxiv.org/pdf/1406.5065v2) considered the **same Bell mixture** in §IV E(ii). Their Rényi total correlation, Eqs. (7) and (24), has the same product optimization in bits. For $\alpha<1$, taking the infimum over full-rank tests gives the value here regardless of the convention for singular comparisons on p. 2. They reported the tracial formula for $\alpha\ge 2/3$ from numerical evidence, Eq. (46), and plotted the corresponding one-copy discord at several orders including $3/5$ in Fig. 4. They subtract a measurement-based classical term to obtain that plot. Section 1.1 gives a rational two-copy certificate at $3/5$ for the two-qubit weights $9/10,1/10$. Appendix A determines the one-copy optimum for every positive bias throughout $1/2<\alpha<2/3$, including when the tracial answer fails. For the different weights $3/4,1/4$, Theorem 1.2 gives the asymptotic result and strict finite-length excess over the limiting rate. It leaves the first improving block length open.

## Decoupling

[Li and Yao, Theorem 8](https://arxiv.org/pdf/2209.00554v5), Eqs. (50)–(54), pp. 12–13, identifies the strong converse exponent for both standard and catalytic decoupling. The cost is log discarded dimension. The performance is squared fidelity maximized over both factors of the target product state. Section VII distinguishes the variant with a fixed reference. Lemma 28 proves convergence of the finite-block variational expressions.

The manuscript evaluates that existing exponent on the nonuniform binary Bell family in a range of rates for which the optimizing order lies strictly between $1/2$ and $2/3$. Even the best truncation using blocks through $n$ overestimates the exponent, with excess $(\log n)/(2n)+O(1/n)$ in natural units. This is the error in truncating the **variational formula**. It does not quantify the performance loss of a particular finite protocol. The calculation rules out removing regularization by simply substituting the original one-copy information. The broader question in Li and Yao's §VII of a general single-letter formula remains distinct.

## Entanglement generation and transmission

For a given pure input, [König, Renner and Schaffner](https://arxiv.org/pdf/0807.1338v2), Lemma 4 and Theorems 2–3, identify optimal recovery fidelity with decoupling fidelity for a **fixed maximally mixed reference**. See also [Cheng](https://arxiv.org/pdf/2610.40358v2), Theorem 2.1, Eq. (7). Optimizing the input at target dimension equal to the channel input dimension turns that fixed reference into a free state against the complementary channel's Choi state. The manuscript uses this observation for generation. For transmission it cycles the trace of the composed maps to absorb the encoder into the decoder at full dimension, then uses the multiplicative semidefinite program.

The transmission calculation follows also from [Bergh and Parentin](https://arxiv.org/pdf/2604.27040v2), Proposition IV.4. Apply Eq. (198) to a channel $\mathcal N$ of input dimension $a$ followed by a decoder to dimension $M$. This gives $P_{\rm trans}=(a/M)^2\max_{\mathcal D}F_D(\mathcal D\circ\mathcal N)$ in their recovery notation. When $M\ge a$, every recovery channel factors through the logical space, so the maximum is $F_D(\mathcal N)$. Lemma B.1(6) proves multiplicativity of $F_D$. [Li and Jiang](https://arxiv.org/pdf/2609.00778v1), Eq. (24) and §S3.A, also exploit dependence on the reverse composition of encoder and decoder.

The same semidefinite program $\mu=a^2F_D(\mathcal N)$ appears as the entanglement-assisted communication value of [Chitambar, George, Doolittle and Junge](https://arxiv.org/pdf/2109.11144v1), Eq. (89). See also [Santos, Xu, Piilo and Gühne](https://arxiv.org/pdf/2402.04213v3), Eq. (4) and Proposition 8, for additivity of $\log_2\mu$.

The two fidelities are comparable. In squared-fidelity notation and at the same target dimension, $P_{\rm gen}^2\le P_{\rm trans}\le P_{\rm gen}$ by [Cheng, Eq. (60)](https://arxiv.org/pdf/2610.40358v2#page=13) and inclusion of the codes. [Can and Wilde](https://arxiv.org/pdf/2610.31501v1), Lemma 4.4 and Eq. (D.2), preserve a prescribed error with a reduction in target dimension. These relations allow distinct exponents.

[Cheng and Tomamichel](https://arxiv.org/pdf/2609.08998v1), Proposition 18 and Appendix D, already separate the exponents for a replacer channel. At dimension $M$ its fidelities are $1/M$ and $1/M^2$. The manuscript's channel has **equal one-use fidelities** at $M=18$, a strict separation at two uses with $M=18^2$, and different decay exponents at the sequence $M=18^n$.

Equivalently, at full input dimension $a$, the ordinary channel coherent information of infinite order in [Kochanowski, §4.3](https://arxiv.org/pdf/2610.04023v1#page=60) is $\log(aP_{\rm gen})$ by the operational meaning of conditional min-entropy. The additivity statement in his Theorem 4.3 permits conditioning on an extra system $E$. The generation experiment here gives no such system to the decoder.

## Rényi entanglement of purification

[Terhal, Horodecki, Leung and DiVincenzo](https://arxiv.org/pdf/quant-ph/0202044v3) introduced the order-one quantity, gave the reference-channel formulation in Eq. (7) and bounded the ancillary dimensions in Lemma 1. [Baghali Khanian](https://arxiv.org/pdf/2206.09415v2), Definition 5, Lemma 6 and Corollary 7, extends the dimension argument to finite positive Rényi orders. This compactness allows one to preserve a strict inequality over a neighborhood of an order.

### The common endpoint at infinity and one half

Write $g(\rho)$ for the maximum **squared** fidelity with a single product of arbitrary local density operators. [Bromley et al., Eq. (36)](https://arxiv.org/pdf/1404.1409v3#page=9) already optimize this quantity through Bures distance. The purification formula below also follows from [Jain, Wei, Yao and Zhang, Lemma 15 and Proposition 16](https://arxiv.org/pdf/1405.6015v3#page=14). With no shared seed the output is a product, and their approximate Schmidt-rank test at rank one keeps the largest Schmidt probability. They use root fidelity, so one squares their overlap threshold. The contribution here is strict supermultiplicativity of $g$ on a tensor square. In the work reviewed we found no earlier such example. Allowing separable mixtures or restricting to pure product vectors changes the feasible set. For a purification of $\rho$, the largest Schmidt probability across $AA':BB'$ is the maximum squared overlap with a pure product on those two enlarged systems. Tracing out the ancillas gives the upper bound by $g(\rho)$, as in [Baghali Khanian and Negari, Eq. (C.1)](https://arxiv.org/pdf/2610.03630v1). Conversely, take a product purification of an optimizing product state. [Uhlmann's theorem](https://www.physik.uni-leipzig.de/~uhlmann/PDF/Uh76a.pdf) gives a purification of $\rho$ with squared overlap $g(\rho)$, allowing sufficiently large finite ancillas. Hence in common logarithmic units

$$
E_{P,\infty}(\rho)=-\log g(\rho)=I^*_{1/2}(A:B)_\rho.
$$

Thus $g(\rho^{\otimes 2})>g(\rho)^2$ is equivalent to strict two-copy subadditivity in both formulations. Each endpoint witness refutes the order-half case of [Li and Yao's conjecture](https://arxiv.org/pdf/2209.00554v5#page=13). The equivalence holds state by state. It leaves intact the multiplicative result at order one half for maximally correlated states, including the two-Bell-state example above.

A related identity for the **Petz** divergence appears in [Burri, Theorem 3](https://arxiv.org/pdf/2502.18433v1). It gives the min-reflected entropy, evaluated on a canonical purification. Burri's Theorem 13 still fixes the joint ancillary state to be the complex conjugate of the given state. The freedom to vary that marginal is essential here.

### Conditional result for all orders

The simultaneous conclusion uses the two 2026 inputs below for $0<p<1$ and $p=1$. The high-order construction and the order-half counterexample stand independently of both.

| Order | What was established | Role in the simultaneous statement |
| --- | --- | --- |
| $0$ | [Lee, Wei and de Wolf](https://arxiv.org/pdf/1407.4308v1), Theorem 11 and Example 15, give a tensor-square reduction of positive semidefinite rank using phases. | Diagonal scaling and normalization give a rational classical table. A rank-deficient square root with phases produces a purification of reduced Schmidt rank. |
| $0<p<1$ | [Negari and Baghali Khanian](https://arxiv.org/pdf/2608.28897v1), Theorem 2 and Appendix C, obtain a strict two-copy inequality for each order with a classical two-bit example. | Their sufficiently small parameter can be chosen rational at each fixed positive order. The state may depend on the order. |
| $1$ | [Chen and Winter](https://arxiv.org/pdf/1206.1307v1), Theorem 3 and Corollary 4, gave an ensemble upper bound on the regularization and numerical evidence. [Baghali Khanian and Negari](https://arxiv.org/pdf/2610.03630v1), Propositions III.1 and IV.3, prove a strict regularization gap for a Werner state of singlet weight $1/64$. | Strictness at a dyadic step follows since equality at all doublings would force the regularized value to equal the one-copy value. This gives a two-copy witness after grouping copies. |

Baghali Khanian and Negari explicitly leave open whether the Werner state itself needs only two copies for a violation. Section 10 supplies the doubling step for a grouped state. For that fixed block continuity gives strictness on some neighborhood of order one. This consequence does not provide the simultaneous range $[p_0,\infty]$ of Theorem 9.1.

[Xie, Theorem 1](https://doi.org/10.5281/zenodo.23935499), reports an order-one gap for a rational classical table with three outcomes per party at all lengths $n\ge10^{12}$. Applying the doubling argument through $2^{40}$ would give strictness on two copies of some block of length $2^k$ with $k\le39$. Section 8 of the deposit describes its certificate package as pending. We read the paper but could not replay those certificates from that deposit. The simultaneous statement does not use Xie’s result.

For clarity, the $1/64$ argument is independent of the proposed proof in [Krohn-Grimberghe](https://arxiv.org/pdf/2609.29539v1). Proposition D.1 of Baghali Khanian and Negari gives a counterexample to the latter proof's Lemma 2. The disputed argument is excluded.

The 14 December 2026 [Open Problem Zoo entry](https://qiqc-op.com/problem/op_ac5fa4581b04f4c2/) explicitly records both the dyadic argument and the direct-sum rule for two equally likely branches at order one, Eq. (6). The dyadic argument leaves open whether two copies of the original Werner state suffice.

### Above one

[Faraji and Baghali Khanian](https://arxiv.org/pdf/2605.15439v1), Eqs. (8) and (11)–(12), recast purification as optimization of an output Schatten norm with a **fixed maximally mixed input marginal**. Their Theorem 32, Proposition 33 and Corollary 34 prove multiplicativity at order two for a class of maps including depolarizing and transpose-depolarizing channels and their complements. The Werner-state problem involves the adjoint of a complementary channel, as their §V explains. [Faraji](https://arxiv.org/pdf/2611.00144v1), Theorem 10 and Corollary 11, proves order-two additivity for products of normalized symmetric Werner states. Negari and Baghali Khanian's Theorem 3 also gives positive results at high orders with a classical two-bit factor and another classical factor.

The manuscript constructs, for each $p_0>1$, one rational finite-dimensional state with strict two-copy subadditivity **simultaneously** for $p_0\le p\le\infty$. The endpoint follows from strict improvement of product fidelity. The finite orders require an additional bound on the contribution of the remaining Schmidt weights.

To include every order with one state, the manuscript combines the high-order result with a finite cover by neighborhoods of lower-order witnesses. Shared classical flags give an exact direct-sum rule. It is important that the weights also preserve strictness at infinity, where a maximum replaces the finite power sum. This combines the separate inputs above into a common finite-dimensional example.

### Comparison with minimum output entropy

[Leung, Lovitz, Nechita and Wu](https://arxiv.org/pdf/2607.15210v2), Theorem I.1, obtain channel counterexamples for each positive finite order. [Zhen, Zhu, Chen and Wang](https://arxiv.org/pdf/2609.18747v1), Theorem 2.1, give one channel and one maximally entangled input witnessing a tensor-square gap simultaneously on $[0,\infty]$. These results minimize output entropy over all channel inputs. In the channel formulation of purification above, the joint marginal on two input copies must be the product of the prescribed marginals. The Bell input has maximally mixed individual marginals and a pure joint state. The Bell test from [Werner and Holevo](https://arxiv.org/pdf/quant-ph/0203003v1#page=2) and the tests of [Hayden and Winter](https://arxiv.org/pdf/0807.4753v1#page=9) also use the unrestricted domain.

The distinction can change the answer for the very same map. [Fukuda and Nechita, Theorem 10.5](https://ambp.centre-mersenne.org/item/10.5802/ambp.345.pdf#page=66), give PPT channels whose ordinary maximal output norm violates multiplicativity with the conjugate channel. For any PPT channel every feasible output of the constrained test is PPT. The reduction inequality and [Hiroshima, Theorem 1](https://arxiv.org/pdf/quant-ph/0303057v3#page=2), bound its Schatten norm by that of its channel-output marginal. A pure uncorrelated register attains that bound. This constrained optimum multiplies. Section 9 gives the deduction, including the conversion from a pair to one channel squared by an input flag. This rules out a direct same-map inference from ordinary failures. It leaves open other reductions with further arguments.
