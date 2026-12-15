# Two-way assisted capacities of quantum channels from identical independent probes

[Paper](two-way-channel-capacities.pdf) · [LaTeX source](src/main.tex) · [Checks and build commands](CHECKS.md) · [Prior work and scope](PRIOR_ART.md)

## Abstract

A sender who can exchange public messages with a receiver can choose each use of a quantum channel in response to previous outputs. For any finite-dimensional memoryless channel, we show that identical independent pure probes followed by joint distillation suffice for the two-way quantum and private capacities. The converse preserves the mean input of each adaptive protocol. For quantum capacity it connects the [parallel formula of Devetak and Winter, Theorem 14](https://arxiv.org/pdf/quant-ph/0306078v1#page=9) to the adaptive definition and shows that identical product inputs suffice. The proof uses a source-dependent port protocol that recycles unselected pairs. It only needs accurate individual output marginals. The same comparison gives a sharp bound using the normalized Choi state and a parallel-input formula for simultaneous tasks on quantum networks. Using [Schmitt and Sutter’s state results](https://arxiv.org/pdf/2610.35722v1), we obtain continuity of two-way quantum capacity in fixed dimensions. Using [Gao’s privacy-test bound](https://doi.org/10.5281/zenodo.24663540), we obtain a linear estimate near every zero of two-way private capacity.

## Main results

Let $\mathcal N$ have input dimension $a$, output dimension $b$, and let $d=\min(a,b)$. For an input state $\tau$, Alice retains a purification reference and transmits the other half to Bob. Call the resulting state $\omega_\tau$. Write $D$ and $K$ for two-way distillable entanglement and distillable key, with security against a purification and all public messages. All rates use bits.

- **Theorem 1.1.** With free two-way public communication the channel capacities are
  $$Q_{\leftrightarrow}(\mathcal N)=\sup_\tau D(\omega_\tau),\qquad P_{\leftrightarrow}(\mathcal N)=\sup_\tau K(\omega_\tau).$$
  An exact constraint on the mean input restricts this supremum to the same set. For each fixed protocol of $n$ calls with mean input $\bar\tau$, independent copies of $\omega_{\bar\tau}^{\otimes n}$ yield asymptotically one output group per copy by local operations and classical communication. Each group approaches the prescribed final state. The groups may be correlated.
- **Theorem 5.1.** For either task the state rate of the normalized Choi state is at most the channel rate, and the latter is at most $a$ times the former. For $a\ge 2$ this factor is the supremum already at output dimension three. It is never attained with positive denominator.
- **Corollary 6.1.** Conditional on Schmitt and Sutter’s Theorem 1.2, two-way quantum capacity is continuous everywhere in fixed finite dimensions, including at positive-capacity channels with singular Choi matrix. This completes the two-way quantum case of [IQOQI Problem 11](https://oqp.iqoqi.oeaw.ac.at/continuity-of-the-quantum-channel-capacity) and the first part of [Das, Bäuml and Horodecki’s Open Problem S7](https://arxiv.org/pdf/2612.02372v1#page=39). Using also Schmitt and Sutter’s Lemmas 2.1 and A.4, private capacity is continuous at positive two-way quantum capacity.
- **Theorem 6.2.** Conditional on Gao’s Appendix B, Theorem 5 for all zero-key states, private capacity is continuous at every private zero and is bounded relative to that zero by $2\delta\log_2(\mathrm e d)$, where $\delta$ is half the diamond distance. The question at positive private capacity with zero two-way quantum capacity remains open here.
- **Theorem 7.1 and Corollary 7.2.** For a finite network with publicly selected single-sender links, use identical independent probes on each link and distill all outputs jointly. This gives the full adaptive region for fixed requests for Bell pairs and independent keys, with trusted helpers. Expected call budgets give the same region under the stated termination conditions.

The state rates may still require long joint protocols. The comparison controls separate marginals and does not supply a simultaneous channel simulation in diamond norm. The network result assumes public link choice, trusted nodes and a fixed output size for each request.

## Scope of the checks

The central reduction was reconstructed from its statement. A second route used symmetry on many input copies. An independent implementation tested the port identities and deliberately incorrect variants. Gao’s general bound was not independently confirmed. Its exact statement was subsequently located in the archived manuscript, as documented in [Prior work and scope](PRIOR_ART.md). Checking the source of an external result does not certify its proof. There has been no formal proof verification or journal peer review.

## Claims and evidence

| Claim | Analytical checks | Executable evidence and external inputs |
| --- | --- | --- |
| Theorem 1.1, adaptive comparison and two capacity identities | Independent reconstruction from the target statement, separate proof route, full manuscript read including public transcripts | Finite steering and port tests. Uses the two Devetak–Winter achievability bounds. |
| Lemma 2.1, recycled ports | Independent derivation and check of the drift, support restriction and joint-reference argument | Exact rational identities and floating-point branch simulations in [ports.py](checks/ports.py). The bound is purely asymptotic. The sufficient constant in equation (2.1) grows exponentially in the cube of the sum of reciprocal nonzero eigenvalues at fixed overhead. |
| Lemma 3.1, marginal rates | Rate argument checked against sources and rederived, including secrecy across groups | Uses hashing and one-way secret-key reconciliation. No numerical rate certification. |
| Theorem 5.1, sharp Choi comparison | Separate filter and sharpness derivation, followed by a read of the complete proof | [applications.py](checks/applications.py) tests the erasure formulas. The relative-entropy key bound is due to Horodecki and collaborators. |
| Corollary 6.1, global quantum continuity and private continuity at positive quantum rate | Conversion and rate accounting checked against the stated state bounds | Conditional on Schmitt and Sutter, Theorem 1.2 and Lemmas 2.1 and A.4. |
| Theorem 6.2, comparison with private zeros | Independent analytical derivation of the two comparisons and source check | Conditional on Gao, Appendix B, Theorem 5, p. 9. Noncommuting matrix tests in [applications.py](checks/applications.py). |
| Theorem 7.1 and Corollary 7.2, networks | Separate network proof and full-paper review of stage conditioning, key security, sorting and expected counts | Uses Lemmas 2.1 and 3.1 and the fixed-target rate argument. No numerical certification of a region. |

See [Prior work and scope](PRIOR_ART.md) for the precise differences from earlier channel formulas, recycling protocols and continuity bounds. Theorem 1.1, the sharp comparison in Theorem 5.1 and the network results do not use the two external conditions in Section 6.


