# Finite-energy squashed entanglement of the pure-loss channel and the quantum-limited amplifier

[Paper](finite-energy-squashed-entanglement.pdf) · [LaTeX source](src/main.tex) · [Checks](CHECKS.md) · [Related results](PRIOR_ART.md)

## Abstract

A balanced beam splitter on a purifying optical mode yields familiar upper bounds on squashed entanglement. We prove their optimality against arbitrary quantum extensions for the squeezed thermal family and for two-mode squeezed inputs to the pure-loss and quantum-limited amplifier channels. These inputs attain the channel maxima at every finite energy. The proof gives a sharp pair of conditional entropy bounds for any isometric division of a coherent signal. We classify the isometries attaining the balanced bound and determine the exponential rate at which a finite-dimensional conditioning system can approach the optimum.

## Theorems

We use nats and $g(x)=(x+1)\ln(x+1)-x\ln x$, with $0\ln0=0$.

**State and channel values.** Theorem 1.1 gives $g(m+N/2)-g(N/2)$ for both output modes of a quantum-limited amplifier of gain $\kappa$ with thermal input of mean $N$, where $m=(\kappa-1)(N+1)$. Theorem 1.2 gives the maximum output squashed entanglement with a reference under mean input photon budget $E$.

| Channel | Maximum |
| --- | --- |
| Pure loss of transmissivity $\eta$ | $g((1+\eta)E/2)-g((1-\eta)E/2)$ |
| Quantum-limited amplifier of gain $\kappa$ | $g(E+(\kappa-1)(E+1)/2)-g((\kappa-1)(E+1)/2)$ |

The values for the squeezed input settle the finite-energy conjectures following equations (22) and (41) in [De Palma's paper](https://arxiv.org/abs/1905.08480v3). The formulas and extensions appear in earlier work. The step here is their optimality for these states at finite energy. Corollary 8.1 gives the corresponding bipartite cut values for a pure-loss broadcast channel. The statements concern squashed entanglement. They leave the operational capacity problems separate.

**A common division of energy.** For a standard complex Gaussian $z$, prepare coherent states of amplitudes $\sqrt m\,z$ and $\sqrt N\,z$. Send the second through any isometry to memories $L,R$. Theorem 4.1 assigns nonnegative shares $n_L+n_R=N$ that depend on the isometry and $N$ alone. For each memory $i$, the conditional entropy of the first mode is at least $g(m+n_i)-g(n_i)$ simultaneously for every $m\ge0$. Every division is attainable. At $m,N>0$ equality in the balanced sum forces a balanced splitter, up to local isometries and an independent pure ancillary pair, which may itself be entangled.

**Conditioning dimension.** Let $\Delta_d$ be the excess of the infimum of conditional mutual information under $\dim L\le d$ over its unrestricted infimum for the state of Theorem 1.1. For fixed $m,N>0$ and $\lambda=N/(N+2)$, Theorem 7.1 gives

$$
 d^{-64}\lambda^d\le\Delta_d\le C_{m,N}d\lambda^d
$$

for all sufficiently large $d$. The exponent is exact. The bounds do not identify the optimal polynomial factor. The dimension here is the Hilbert-space dimension of one memory. One oscillator already has infinite dimension.

## Production and verification

The proofs and check programs were developed in an AI research session. Separate workers reconstructed results from statements, searched for counterexamples, checked the infinite-dimensional arguments and reviewed the assembled proof. The paper has not undergone journal peer review or formal verification. No outside-model verification is claimed. Finite tests do not optimize over arbitrary memories or certify limiting arguments.

| Claim | Internal review | Executable coverage |
| --- | --- | --- |
| Theorem 1.1 | Independent reconstruction of the coherent-state reduction and the bound against every extension | Coefficient identities, splitters and finite witnesses |
| Theorem 1.2 | Separate check of both channel substitutions and the fixed-split upper bound | Amplifier and loss amplitudes, including a sign control |
| Lemma 3.1 and Theorem 4.1 | Checked weighted Schmidt entries, null spaces, the logarithm, entropy regularization and removal of the memory cutoff | Reciprocal parameters, derivative comparisons, compressed tests and negative controls |
| Theorem 5.1 and Lemma 5.2 | Checked equality conditions and the reconstruction of the two local isometries | Complex local embeddings and a deliberately unbalanced splitter |
| Theorem 6.1 | Checked both dimension estimates, including arbitrary purifying systems | Coherent modulo compression at two photon cutoffs and a dephasing control |
| Theorem 7.1 and Lemmas 7.2–7.3 | Separate adversarial review of interpolation, frequency radii, Gram estimates and the asymptotic contradiction | Exact rational tests of the Fourier identities and normalized Gram coefficients |
| Corollary 8.1 | Verified the cut rotation, energy scaling, endpoint and simultaneous maximizing input | Uses the pure-loss calculation. The general network reduction is analytic. |

[CHECKS.md](CHECKS.md) gives the three commands, expected output, dependencies and scope of each test.
