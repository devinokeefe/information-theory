# Prior art for *Unbounded block lengths for the entanglement-assisted classical capacity region of a multiple-access channel*

**Review of 15 December 2026**

Two senders transmit independent classical messages to one receiver. Each sender shares unlimited prior entanglement with the receiver, independently of the other sender. Each can correlate the inputs to its own block of channel uses. The question concerns the region of rate pairs obtainable with vanishing decoding error.

## The question and Theorem 1.1

Min-Hsiu Hsieh, Igor Devetak and Andreas Winter, [*Entanglement-Assisted Capacity of Quantum Multiple-Access Channels*](https://arxiv.org/abs/quant-ph/0511228v2) (HDW, v2, 2010), §VI, p. 10, write

> We do not know if the regularization in our main theorem is actually necessary.

Their §III.C, equation (41), p. 6, gives the model and the error criterion for every pair of messages. Theorem 6, equations (42)–(44), pp. 6–7, takes the closure of the union over all block lengths of regions formed from independent purifications. The additional one-use bound in equation (45) concerns **the sum rate**. In §IV, p. 9, equations (59)–(60), they give a collective phase-flip channel with a one-use description of its whole region.

The *Agentic Information Theory* catalogue entry on the quantum capacity region of a multiple-access channel, updated 12 December 2026, describes HDW as giving a single-letter assisted region in [Background](https://www.gokhanmergen.com/agentic-information-theory/problems/quantum-mac-quantum-capacity-region.html#background) and [What is known](https://www.gokhanmergen.com/agentic-information-theory/problems/quantum-mac-quantum-capacity-region.html#what-is-known). That description overlooks the union in HDW equation (44). The catalogue’s main question concerns unassisted transmission of quantum information. Here the messages are classical and each sender shares entanglement with the receiver.

Theorem 1.1 answers the quoted question for the HDW formula. For each of two specified channels of dimensions $(2,6)\to4$, every finite cutoff misses rates in the full region. The channels have Choi entries in $\mathbb Q(i)$. One includes fixed depolarizing noise of strength $2^{-40}$ and has a positive definite Choi matrix. For either choice, the same channel works for **every** cutoff.

| Feature | What the theorem establishes |
| --- | --- |
| Convexification | At each length $k$, divide both individual bounds and the sum bound by $k$. Even arbitrary real-weight averages of these triples over all inputs and all $k\le b$ give too small a region. For the HDW information bounds, the averaging yields the convex hull of the corresponding polygons. |
| Sum capacity | The unique maximum-sum point $(0,T)$ belongs to the one-use region. |
| Other directions | For every finite $b$ there is a $t>0$ for which the full region has a larger maximum of $R_1+t(R_1+R_2)$. The choice of $t$ can depend on $b$. |

The cutoff limits the block size in the information formula. A code can repeat a block many times. The proof leaves open other descriptions of the region, computability to a given accuracy, whether a particular exposed point requires unbounded lengths, and strict growth between successive cutoffs.

## Earlier questions and partial results

- Łukasz Czekaj and Paweł Horodecki, [*Nonadditivity effects in classical capacities of quantum multiple-access channels*](https://arxiv.org/abs/0807.3977v1), v1, 2008, pp. 2–3, Figure 4 and Conclusions. Their **unassisted** example has an individual gain across two uses with an additive cumulative rate. They explicitly raise the assisted additivity question and explain that simply extending their method fails. With receiver assistance, the one-use benchmark already allows the receiver to hold a purification of each sender's input.
- Haowei Shi, Min-Hsiu Hsieh, Saikat Guha, Zheshen Zhang and Quntao Zhuang, [*Entanglement-assisted capacity regions and protocol designs for quantum multiple-access channels*](https://arxiv.org/abs/2101.12173v2), v2, 2021. Theorem 1 on p. 3, together with equations (1)–(4) on pp. 2–3, gives the regularized formula for an arbitrary number of senders. Appendix D, p. 18, equations (D26)–(D27), treats averaging the right sides of the rate inequalities. Section III, p. 8, asks whether superadditivity can occur in this region. Theorem 1.1 gives a two-sender example with a gap even after that averaging.
- Haowei Shi and Quntao Zhuang, [*Computable limits of optical multiple-access communications*](https://arxiv.org/abs/2110.01681v1), v1, 2021. Theorem 1, p. 5, proves sum-rate additivity for general channels. Lemma 3, equation (F4), p. 16, and its proof in Appendix H, equation (H5), p. 17, bound a subset rate when the remaining senders' inputs factor across uses. A diagonal mixture of product words can still violate this factorization. Appendix C, p. 13, identifies the obstacle to a simple subadditivity proof for correlated inputs. That observation alone supplies no gap over optimized short blocks. The separate concavity used in Lemma 2.1 of the manuscript already appears in Appendix J, Lemma 8, equation (J9), pp. 19–20.

## The bosonic conditional-entropy conjecture

In [Conjecture 1, §VI, p. 10](https://arxiv.org/pdf/2110.01681v1#page=10) and [Appendix E, equation (E3), p. 15](https://arxiv.org/pdf/2110.01681v1#page=15), Shi and Zhuang propose that independent two-mode squeezed vacua minimize a conditional entropy at given signal energies. For a sender subset $J$ with references $R_J$, the bound on its total rate involves the difference

$$
I(R_J;B\mid R_{J^c})=S(R_J)-S(R_J\mid B R_{J^c}).
$$

Zixuan He, [*Independent reference entropies obstruct the proposed Gaussian conditional-entropy minimum*](https://doi.org/10.5281/zenodo.25183132), version 1.0, 14 December 2026, disproves the proposed minimum in one use. Theorem 1 and equations (1)–(3), pp. 1–2, bound the conditional entropy between $S(R_J)-2S(B)$ and $S(R_J)$. Keeping the energy fixed still allows each sender to reduce the entropy of its reference while remaining entangled with it. Theorem 2, pp. 2–3, gives a two-sender example for every nonempty subset. Theorem 3, pp. 3–4, gives a four-sender example with thermal noise for each three-sender subset.

As He explains on p. 4, both terms in the difference decrease. The comparison alone establishes neither an increase in a subset rate nor superadditivity. Shi and Zhuang’s sum-rate theorem is unaffected. Theorem 1.1 here separates regions for finite-dimensional channels by optimizing a weighted sum of the first rate and the total rate.

## Ingredients of the construction

Cosmo Lupo and Stefano Pirandola, [*Super-Additivity and Entanglement Assistance in Quantum Reading*](https://arxiv.org/abs/1603.01433v1), v1, 2016, §2, p. 3, equations (4)–(5), and §§3–4, pp. 4–5, equations (12)–(18), give the precise noiseless phase example used in §2. In quantum reading, a word selects a sequence of channels acting on a probe. Here the first sender's measured word selects the unitaries. The second sender supplies the probe and the receiver holds its reference. With all sites active, the first sender's information $F$ is the Holevo information of this ensemble. The relative unitary has eigenphase separation $4\theta$. The one-use maximum, even allowing a reference, is $h_2(\sin^2\theta)$. Equal probabilities on the two constant words and a superposition of the two constant probe strings give $h_2(\sin^2(k\theta))/k$ per use. Copying the two probe strings into the reference preserves their inner products after phase modulation.

Thus a gain over **one use** in the first rate of a controlled channel follows directly from quantum reading. The calculation does not compare arbitrary optimized blocks of lengths up to $b$ or account for a second independent message. The separately studied noisy model in §5, pp. 6–7, concerns single-use probes.

Víctor Pascual Abraldes, [*On Quantum Reading Capacities*](https://diposit.ub.edu/items/3d58e2a9-7a81-4854-b25c-af36997b0089/full), University of Barcelona master's thesis, August 2026, Corollary 31, equation (34), p. 15, and §6.3, Figure 5, pp. 18–19, compares numerical optimizations through eight uses of the same binary unitary memory cell. Section 8, p. 20, suggests that some finite block might attain the non-adaptive reading capacity at each fixed positive angle. This concerns a single rate for the active branch. Theorem 1.1 leaves that possibility open. The distinct assisted protocol in Definition 22, p. 10, permits the encoder to steer the reader's probe.

Siddharth Karumanchi, Stefano Mancini, Andreas Winter and Dong Yang, [*Classical capacities of quantum channels with environment assistance*](https://arxiv.org/abs/1602.02036v2), v2, 2016, p. 12, equation (62), give the same controlled unitary with a discarded control register. Theorem 14, p. 16, equation (74), allows a helper to share entanglement with the receiver. Equations (80)–(83), p. 17, give the single-use value above with $u=\pi/2-2\theta$ in the parametrization on p. 27. The helper has no message of its own.

Michael A. Nielsen et al., [*Quantum dynamics as a physical resource*](https://arxiv.org/abs/quant-ph/0208077v3), v3, 2003, p. 4, equation (3.1), and §V.A.2, Theorems 7–8, pp. 12–14, equations (5.10)–(5.17), study a gate locally equivalent to $e^{i\theta Z\otimes Z}$. The maximum entanglement generated in one use on product inputs across the parties is $h_2(\sin^2\theta)$. Two parallel copies can generate $h_2(\sin^2(2\theta))$ with local Bell pairs. Lin Chen and Li Yu, [*Entangling and assisted entangling power of bipartite unitary operations*](https://arxiv.org/abs/1604.05788v4), v4, 2016, Lemma 8(ii),(iv), pp. 6–7, Appendix A and p. 13, discuss nonnegative input amplitudes for diagonal gates and the two-copy gain.

The manuscript uses this effect on sixteen sites in §2. The sixteen-site gain leaves open whether a finite pattern attains the optimal ratio of first-user information to activation cost. Sections 3–5 cover both possibilities. If a finite pattern attains the ratio, correlations between pairs of active sites at a fixed cutoff impose an extra quadratic loss in sum rate. Distributing a pattern over many possible positions reduces this loss in longer blocks. If no finite pattern attains the ratio, the first-order comparison already suffices at every cutoff.

Christoph Hirche and Marco Tomamichel, [*Quantum Rényi and f-divergences from integral representations*](https://arxiv.org/abs/2306.12343v3), v3, 2024, §4, Lemma 4.1 and equation (4.10), pp. 22–23, give a general relative entropy contraction bound in terms of trace distance contraction. Applied to measuring in the input basis and preparing the purifications from Appendix A of the manuscript, this result uses the pairwise overlaps $1-\eta$ to give the upper bound $\sqrt{2\eta-\eta^2}$. Partial trace preserves this upper bound. This already suffices at the stated noise level. The appendix gives a direct estimate of order $\eta\log(1/\eta)$ for the specific channel on diagonal inputs.

## Measured switches and single-sender tradeoffs

Elton Yechao Zhu, Quntao Zhuang and Peter W. Shor, [*Superadditivity of the Classical Capacity with Limited Entanglement Assistance*](https://arxiv.org/abs/1704.06955v2), v2, 2017, study a single-sender channel with additive unassisted classical capacity. Theorem 1, p. 2, states that at some finite entanglement budget its regularized rate exceeds the one-use bound. Figure 3 and equation (1), p. 3, give a measured switch with the label discarded. Lemma 4 allocates the entanglement budget between branches. Their conclusion on p. 4 leaves the first block length of the gain unspecified. Note [19], p. 5, refers to the regularized HDW formula without giving a multiple-access separation.

Elton Yechao Zhu, Quntao Zhuang, Min-Hsiu Hsieh and Peter W. Shor, [*Superadditivity in trade-off capacities of quantum channels*](https://arxiv.org/abs/1708.04314v2), v2, 2017, study a single sender trading classical communication, quantum communication and entanglement. Equations (4)–(8), p. 2, compare the regularized region with the one-use region. Definition 7 and Lemma 8, p. 4, give the switch and conditions for a convex-hull formula. Section V.A, pp. 7–8, revisits the limited-assistance example.

In §1.2 of the present paper the second sender controls the choice of payload or active input. The first sender independently chooses the sign of the active phase. Each sender has unlimited assistance. The comparison in Theorem 1.1 includes every shorter block and arbitrary time sharing among their rate polygons.

## Other assistance models

Omar Fawzi and Paul Fermé, [*Multiple-Access Channel Coding with Non-Signaling Correlations*](https://arxiv.org/abs/2206.10968v3), v3, 2023, study classical channels. Their §2.2, Figure 3, equation (7) and Definition 2.8, pp. 8–10, describe two independent sender–receiver non-signaling boxes. Each uses the same classical channel output to decode its own message. Theorem 6.4 and Corollary 6.5, pp. 45–47, show that this assistance leaves the asymptotic region unchanged. They discuss HDW separately on p. 3. In Theorem 1.1 the receiver can measure the quantum output and both references jointly.

**Abstract only.** Xiaomin Liu and Zhengjun Xi, [*Classical Communication Over Quantum Multiple-Access Channel With Unreliable Entanglement Assistance*](https://doi.org/10.1109/TIT.2026.3680133), IEEE Transactions on Information Theory 72 (2026), 4073–4084. The [IEEE abstract](https://inspirehep.net/literature/3163769) reports a regularized tradeoff between rates guaranteed without assistance and extra rates when assistance is available, with a single-letter formula for entanglement-breaking channels. The full article was unavailable for review. No argument here uses its results.

In Theorem 1.1 assistance is available throughout. Both channels preserve entanglement on the payload subspace. Send half of a maximally entangled pair of dimension four through that branch. Projection onto the original pair succeeds with probability $1-15\eta/16$. For a separable state the probability is at most $1/4$, by Cauchy–Schwarz for product vectors and convexity. Thus neither channel is entanglement breaking.

## Coding theorems and other kinds of superadditivity

- Shen Chen Xu and Mark M. Wilde, [*Sequential, successive, and simultaneous decoders for entanglement-assisted classical communication*](https://arxiv.org/abs/1107.1347v3), v3, 2011, Theorem 4, pp. 10–11, equations (4.1)–(4.4), obtain the fixed-input pentagon by simultaneous decoding. Section 4.1, p. 16, equations (4.59)–(4.60), converts average to maximal error using independent random shifts shared with the receiver.
- Haoyu Qi, Qingle Wang and Mark M. Wilde, [*Applications of position-based coding to classical communication over quantum channels*](https://arxiv.org/abs/1704.01361v4), v4, 2018, §4, pp. 15–24, equations (4.1)–(4.3), Theorems 12, 13 and 15, derive inner bounds. Position-based coding identifies messages through indices of shared resources. The positions in §4 of the manuscript index active channel uses inside a single block input.
- Anurag Anshu, Rahul Jain and Naqueeb Ahmad Warsi, [*On the near-optimality of one-shot classical communication over quantum channels*](https://arxiv.org/abs/1804.09644v1), v1, 2018. Section 3.4, pp. 10–14, Theorems 7–10, gives one-shot bounds. The authors distinguish their results from a single-letter characterization of asymptotic capacity on pp. 2–3 and 18.
- Mark M. Wilde, [*Quantum simultaneous decoding via pretty-good measurements of tilted states*](https://arxiv.org/abs/2610.15955v1), v1, 2026. Section 7.3, Corollary 7.2, p. 60, equation (7.13), explicitly distinguishes simultaneous achievability under uniform average error for fixed shared inputs from optimality over arbitrary block lengths.
- Hao-Chung Cheng and Mario Berta, [*Superadditivity for Entanglement-Assisted Communication*](https://arxiv.org/abs/2607.15151v1), v1, 2026, pp. 2–5, equations (3)–(5) and Theorems 3–4, obtain two-use gains for single-sender Petz–Rényi information of order below one, relevant to reliability below capacity. Their ordinary single-sender capacity remains additive.

The search covered arXiv, the wider web and works indexed by OpenAlex as citing the three main coding and additivity papers. Page numbers refer to the linked versions. The review covered the cited papers in full except for the explicitly marked Liu–Xi abstract. The catalogue comparison concerns the two linked sections. We found no earlier demonstration of the separation in Theorem 1.1 among the papers reviewed in full.

