# Simultaneous Gaussian domination with quantum side information

[Paper](gaussian-domination.pdf) · [LaTeX source](src/main.tex) · [Reproduction instructions](CHECKS.md) · [Prior art](PRIOR_ART.md)

## Abstract

A signal can be sent through many different optical channels. We find a single Gaussian signal and memory that match the input conditional entropy and make every output conditional entropy no larger, up to an arbitrarily small error. This works for several groups that are independent given a shared quantum memory, with individual covariance constraints. The replacement is a product of Gaussian pairs. Its memory uses at most $(1+\ln(1/\varepsilon))^2$ modes per input mode for error $0<\varepsilon\le1$ nats per input mode. Two fixed channels already require this order. A compact optimization over matrix measures gives the exact lower boundary, including classical and hybrid outputs. Applications determine the squashed entanglement of Gaussian states and channels as Gaussian infima and reduce the sharp conditional entropy bound for passive and active mixing to a scalar variational problem.

## Main results

* **Theorems 1.1, 1.2 and 9.1.** Each signal can be given any prescribed physical covariance dominating its original covariance. The replacement matches all individual input conditional entropies exactly. The same product works for all finite-output Gaussian experiments, with no common bound on the output dimension, gain or noise. Section 8 states the nondegeneracy condition for classical coordinates. The signal groups have finite second moments. The original memory can have infinite entropy. There is no energy bound on the new memory.
* **Corollaries 10.1 and 10.2.** Ordinary von Neumann squashed entanglement of a finite-mode Gaussian state is the infimum over finite-mode Gaussian extensions. An exact zero conditional mutual information extension by a normal state on a separable Hilbert space exists precisely for a countable convex mixture of product states. This criterion applies to arbitrary states.
* **Theorem 11.1 and Example 11.4.** For Gaussian channels the two orders of optimization over signals and Gaussian squashing channels have the same value. It is finite exactly at positive definite noise covariance. Thermal inputs approach that value at a gap of order at most $(\ln n)/n$ at $n$ photons per mode, or $1/n$ for injective receiver gain in the finite case. One squasher per accuracy achieves a common upper bound for all signals. The comparison is with the channel supremum. The optimum for an individual input can be smaller. Example 11.4 has zero value and no attaining normal extension for a positive thermal input.
* **Theorem 12.1 and Corollary 12.2.** The per-mode optimum for signed scalar mixing is independent of the number of modes per port. At fixed finite budgets the exponential entropy power bound is exact precisely for passive mixing with all input conditional entropies per mode equal.
* **Theorem 13.1.** Use pure loss of transmissivity $1/3$ and quantum-limited amplification of gain $2$ in separate experiments. Minimize the sum of their output conditional entropies minus the input conditional entropy, per signal mode. For joint Gaussian states with $r$ signals, at most $m$ memory modes and at most $rN$ signal photons on average, the excess over the unrestricted infimum is comparable up to absolute factors to

$$
e^{-\pi(2N+1)}+F e^{-F},\qquad F=\pi\sqrt{6(1+m/r)}.
$$

The unrestricted infimum is $\ln(4/3)+2(\pi-\ln 2)/5$. Both orders persist at zero input conditional entropy and a product thermal signal with a common mean within budget. With unrestricted quantum memory and general states, only the energy term remains. The lower bound on the number of modes concerns jointly Gaussian replacements.

## Production and checks

This work was developed in an AI research session. Separate workers reconstructed mathematical statements, challenged the proofs and wrote numerical tests. These are internal checks. The paper has not undergone journal peer review or formal verification. No outside-model review of this manuscript is claimed. The statements use the cited mathematical results with the hypotheses given in the paper. No numerical search is a premise of the proofs.

| Claim | Internal mathematical checks | Executable checks and limits |
| --- | --- | --- |
| Theorems 1.1 and 1.2 | Statement-based reconstructions and full argument review, including the order of limits, common memory and arbitrary channel families | Atomic profiles, midpoint, heat and last-output examples. Separation and limiting arguments are analytic. |
| Lemmas 2.1, 3.1, 4.1, 4.2 and 5.1 | Checked realizations, Fisher forms, displacement derivatives, heating and conditioning on earlier outputs | Matrix identities, Weyl tests and thermal examples and a sign control. No simulation of general infinite memories. |
| Proposition 6.1, Lemmas 7.1 and 7.2, Section 8 | Checked the copying argument, geometric means, entropy restoration and the classical partition limit | Gaussian midpoint and hybrid tests. The simultaneous choice and semicontinuity use the proofs. |
| Theorem 9.1 and Lemmas 9.2 and 9.3 | Independent review of the rational projection, symmetry, zero-atom perturbation and exact entropy correction | Noncommuting compression and rank tests, plus exact rational checks of numerical constants. |
| Corollaries 10.1 and 10.2 | Reconstructed the state reduction and countability argument. Checked the arbitrary-entropy recovery input. | Structural implications proved analytically. |
| Theorem 11.1, Lemma 11.2 and Example 11.4 | Separate review of minimax equality, both rates, the rank criterion and nonattainment | Tap and covariance tests with an incorrect-gain control. Uniform bounds and nonattainment use the proofs. |
| Theorem 12.1 and Corollary 12.2 | Reconstructed scalarization, signed reflection and strictness at fixed budgets | Atomic transforms tested. Optimization and equality classification are analytic. |
| Theorem 13.1 and Lemma 13.2 | Two statement-only reconstructions and a source check, including rounding the mode budget and counting complex roots | Eight gap examples, circle-pole reconstructions and an incorrect-projection control. Uniform orders follow from the proof. |

See [CHECKS.md](CHECKS.md) for the exact commands, expected output and scopes of all eight scripts.
