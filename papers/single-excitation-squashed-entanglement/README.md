# Squashed entanglement of single excitations and the amplitude-damping channel

[Paper](single-excitation-squashed-entanglement.pdf) · [Source](src/main.tex) · [Build and checks](CHECKS.md) · [Prior art](PRIOR_ART.md)

## Abstract

A single excitation is shared between two sites. It survives with probability p, and conditional on survival its amplitude is split in the proportions √λ and √(1−λ). Its type can be arbitrarily mixed. The squashed entanglement depends only on p and λ. We compute the infimum over quantum extensions, characterize the optimizers, and determine the least conditioning dimension. An integrated eigenvalue count bounds the four entropies in the conditional mutual information. Applied to a qubit amplitude-damping channel, the result shows that the known balanced squashing upper bound is exact.

## Results in nats

- Put g(v) = (1+v)ln(1+v) + (1−v)ln(1−v), with 0 ln 0 = 0. For vacuum weight 1−p and excitation vectors √λ |i0⟩ + √(1−λ) |0i⟩ with weights p wᵢ, twice the squashed entanglement is g(p) − g((1−2λ)p). Nonzero coherence with the vacuum strictly increases this value in the interior.
- With 0<p,λ<1 and d positive weights, the smallest conditioning dimension attaining the infimum is ⌈2√d⌉. Boundary cases need only one dimension. This is a family-specific result.
- For damping γ the channel value is the maximum over 0≤q≤1 of h((1−γ/2)q) − h(γq/2) with h binary entropy. An excitation cap restricts q to the permitted interval. The balanced construction and this scalar maximization were known. The new step is the lower bound against arbitrary quantum extensions.

## Claims and verification

| Result | Internal proof work | Executable checks and scope |
| --- | --- | --- |
| Theorem 1.1 | Two separate statement-only reconstructions recovered the formula. The matrix pencil, negative spectral traces, singular supports and integrated bound were compared with the manuscript argument. | `equality.py` computes four cut spectra. `conditional.py` tests noncommuting matrices and deliberately perturbed bounds. |
| Theorem 1.2 and Proposition 4.1 | Separate reconstruction of the equality constraints, both memory ranks and all attainable rank pairs. | `equality.py` checks 7,899 rank triples and 10,000 minimum dimensions. |
| Proposition 4.2 | The support estimate was checked independently. The weighted correction was derived by retaining its eigenvalue dependence. | `conditional.py` tests coherent states, zero blocks and the weighted series bound. |
| Theorem 1.3 | The channel reduction and constrained diagonal optimization were re-derived. The final comparison with operational upper bounds separately uses Pirandola’s [Proposition 10](https://arxiv.org/abs/2611.29650v2). | `damping.py` compares balanced and unbalanced extensions and complex inputs at fixed population. These checks do not bound all extensions. |

## How it was produced

The paper and scripts were developed in an AI research session. Independent passes used separate workers from the same model family, with statements supplied before the proof on the main claims. The proofs have not been formally verified or peer reviewed. No outside-model review of this manuscript has been reported.
