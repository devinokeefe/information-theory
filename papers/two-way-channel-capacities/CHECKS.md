# Reproducing the calculations

Run the commands from the folder containing this file. Use Python 3.11 or later and NumPy. The reported runs used Python 3.12 and NumPy 2.4.6. No data downloads, solver or network access are used by the scripts. A zero exit status and the complete output below are expected. The counts are deterministic. Floating-point checks use tolerances.

## Port transport and steering

```sh
python -B -W error checks/ports.py
```

```text
Exact rational tests: 2 laws, 4 port identities
Instrument and drift: 9 settings, 38 purified inputs
Reference transfer: 27 product inputs with perfect or correlated ports
Recycling: 2 runs of 3 rounds, all outputs and references retained
Support reset: 1 singular law. Steering: 3 ensembles, 10 branches
Negative controls: 9 detected (gap > 1e-06)
PASS (absolute tolerance 2e-10 for floating-point checks)
```

The two-port rational checks use weights proportional to (1, 4) and (9, 16). They check the contraction, the instrument sum and the two individual pullbacks in the drift identity by clearing the common inverse. The numerical checks cover one-dimensional, tracial and nontracial qubit and nontracial qutrit laws. Some inputs have deliberately correlated ports.

In each three-round run the script retains the previous output and reference systems. It compares applying a channel to all receivers' systems before selection with deferring the channel until after routing. The survivors develop correlations. The measured change of the potential is compared with the prediction from the state before each step. Separate cases cover singular support and complex steering with full and deficient support.

Negative controls test a wrong choice of bra, omission of normalization and failure, invalid commutation and drift simplifications, failure bookkeeping, two invalid independence assumptions involving inputs and references, discarding correlations of survivors with previous destinations, and a missing transpose in the steering identity.

## Choi comparison and the private-zero estimate

```sh
python -B -W error checks/applications.py
```

```text
Generalized erasure: 44 Choi comparisons, 1419 diagonal inputs
Relative entropy: 120 noncommuting pairs, both comparison states
PASS
```

For eleven survival parameters from 2⁻¹ to 2⁻¹⁴⁰, 88-digit decimal arithmetic and bisection compare the scalar rate equation with the optimizing diagonal input and 129 sampled diagonal inputs per parameter. The Choi comparison is evaluated at input dimensions 2, 3, 7 and 64. At the smallest survival probability the ratio exceeds 0.93 times the input dimension. The asserted limiting ratio follows from the proof.

For five pairs of local dimensions the second calculation constructs full-rank separable comparison states and general nearby states, computes the positive part of the difference, and Schmidt-dephases its eigenvectors. It checks the operator inequalities and both relative-entropy comparisons with absolute tolerance 2 × 10⁻¹¹. These examples test the matrix estimates. They do not measure secret key or optimize a protocol.

## Build the paper

Use pdfLaTeX with Latin Modern, AMS, mathtools, needspace, geometry, xcolor, microtype, hyperref and bookmark. The bibliography is included.

```sh
cd src
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error main.tex
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error main.tex
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error main.tex
```

The result is `src/main.pdf`. The last pass should have no unresolved references or citations. Different TeX releases can change PDF bytes and pagination.

## Limits of the evidence

No script tests a limiting rate. In particular the uniform-in-reference proof, the composition of marginal protocols, security against a purifying adversary, continuity, the network rate region and the quoted external results require mathematical arguments. Finite checks can detect implementation and algebra errors in the tested setting. The arguments and code were developed in an AI research session without formal verification or journal peer review.
