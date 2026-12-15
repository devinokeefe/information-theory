# Two-way assisted capacities of quantum channels from identical independent probes

[Paper](two-way-channel-capacities.pdf) · [LaTeX source](src/main.tex) · [Checks and build commands](CHECKS.md) · [Prior work and scope](PRIOR_ART.md)

## Abstract

A sender who can exchange public messages with a receiver can choose each use of a quantum channel in response to previous outputs. For any finite-dimensional memoryless channel, we show that identical independent pure probes followed by joint distillation suffice for the two-way quantum and private capacities. The converse preserves the average input of a given adaptive protocol. The proof uses a source-dependent port protocol that recycles unselected pairs. It only needs accurate individual output marginals. Applications include a sharp comparison to the normalized Choi state, continuity estimates and a parallel-input formula for simultaneous tasks on quantum networks.

## Main results

Let $\mathcal N$ have input dimension $a$, output dimension $b$, and let $d=\min(a,b)$. For an input state $\tau$, Alice retains a purification reference and transmits the other half to Bob. Call the resulting state $\omega_\tau$. Write $D$ and $K$ for two-way distillable entanglement and distillable key, with security against a purification and all public messages. All rates use bits.

- **Theorem 1.1.** With free two-way public communication the channel capacities are
  $$Q_{\leftrightarrow}(\mathcal N)=\sup_\tau D(\omega_\tau),\qquad P_{\leftrightarrow}(\mathcal N)=\sup_\tau K(\omega_\tau).$$
  An exact constraint on the mean input restricts this supremum to the same set. For each fixed protocol of $n$ calls with mean input $\bar\tau$, independent copies of $\omega_{\bar\tau}^{\otimes n}$ yield asymptotically one output group per copy by local operations and classical communication. Each group approaches the prescribed final state. The groups may be correlated.
- **Theorem 5.1.** For either task the state rate of the normalized Choi state is at most the channel rate, and the latter is at most $a$ times the former. For $a\ge 2$ this factor is the supremum already at output dimension three. It is never attained with positive denominator.
- **Corollary 6.1 and Theorem 6.2.** The two-way quantum capacity is continuous everywhere in fixed finite dimensions. The private capacity is continuous at positive two-way quantum capacity and at every private zero. At a zero it is bounded nearby by $2\delta\log_2(\mathrm e d)$, where $\delta$ is half the diamond distance. The question at positive private capacity with zero two-way quantum capacity remains open here.
- **Theorem 7.1 and Corollary 7.2.** For a finite network with publicly selected single-sender links, use identical independent probes on each link and distill all outputs jointly. This gives the full adaptive region for fixed requests for Bell pairs and independent keys, with trusted helpers. Expected call budgets give the same region under the stated termination conditions.

The state rates may still require long joint protocols. The comparison controls separate marginals and does not supply a simultaneous channel simulation in diamond norm. The network result assumes public link choice, trusted nodes and a fixed output size for each request.

## How the work was done

The mathematical arguments, writing and code were developed in an AI research session. Separate AI reviewers worked from statements on the central reduction and checked the assembled manuscript. One reconstruction used the port calculation in this paper. A different argument for the channel rates used symmetry on many input copies. A separate implementation tested the finite port identities and deliberately incorrect variants. The literature review checked the cited versions and compared theorem statements. These are internal checks. There has been no outside-model review reported for this manuscript, formal proof verification or journal peer review.

## Claims and evidence

| Claim | Analytical checks | Executable evidence and external inputs |
| --- | --- | --- |
| Theorem 1.1, adaptive comparison and two capacity identities | Independent reconstruction from the target statement, separate proof route, full manuscript read including public transcripts | Finite steering and port tests. Uses the two Devetak–Winter achievability bounds. |
| Lemma 2.1, recycled ports | Independent derivation and check of the drift, support restriction and joint-reference argument | Exact rational identities and floating-point branch simulations in [ports.py](checks/ports.py). The asymptotic estimate rests on the proof. |
| Lemma 3.1, marginal rates | Rate argument checked against sources and rederived, including secrecy across groups | Uses hashing and one-way secret-key reconciliation. No numerical rate certification. |
| Theorem 5.1, sharp Choi comparison | Separate filter and sharpness derivation, followed by a read of the complete proof | [applications.py](checks/applications.py) tests the erasure formulas. The relative-entropy key bound is due to Horodecki and collaborators. |
| Corollary 6.1, continuity at positive quantum rate | Conversion and rate accounting checked against the stated state bounds | Uses Schmitt and Sutter, Theorem 1.2 and Lemmas 2.1 and A.4. |
| Theorem 6.2, comparison with private zeros | Independent analytical derivation of the two comparisons and source check | Uses Gao, Appendix B, Theorem 5. Noncommuting matrix tests in [applications.py](checks/applications.py). |
| Theorem 7.1 and Corollary 7.2, networks | Separate network proof and full-paper review of stage conditioning, key security, sorting and expected counts | Uses Lemmas 2.1 and 3.1 and the fixed-target rate argument. No numerical certification of a region. |

See [Prior work and scope](PRIOR_ART.md) for the precise differences from earlier channel formulas, recycling protocols and continuity bounds. The cited mathematical results are inputs in the usual sense. Reading their statements and proofs does not independently certify the external papers.
