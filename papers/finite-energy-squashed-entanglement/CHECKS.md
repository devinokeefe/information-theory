# Rebuilding and checking the paper

From the paper directory, build with pdfLaTeX using a current TeX installation with the AMS classes, Latin Modern, microtype, hyperref and bookmark.

```sh
cd src
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error main.tex
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error main.tex
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error main.tex
cd ..
```

The result is `src/main.pdf`. There should be no unresolved references in the final pass. The PDF in the paper directory has the descriptive file name. The checks below need Python 3.10 or newer and NumPy. They were run with Python 3.12 and NumPy 2.4.6. They do not need network access, an optimizer or data files. Use the ordinary interpreter with assertions enabled. Each command has an expected output block below it.

## Coherent sources and modular integrals

- Complex changes of Schmidt basis test both local matrix actions in dimensions 2, 3, 5 and 8, including zero Schmidt probabilities. The script checks both individual memory costs, the kernel at reciprocal parameters, the tangent coefficients and the sign of their sum.
- Finite Fock inputs with an auxiliary system undergo attenuation. Their entropy derivatives with respect to mean photon number are computed three ways using a five-point finite difference, a spectral logarithm and quadrature of the resolvent. The quadrature uses 24 Gauss–Legendre nodes on each of 40 panels in the log parameter from −60 to 60.
- A splitter sends fractions \(u\) and \(1-u\) of the source energy to the two memories. The script integrates the thermal entropy derivative and checks the balanced value, including vacuum. The sampled unbalanced splitters have strict slack at positive source energy.
- A separate calculation uses complex isometries on four finite rectangles and evaluates Gaussian moments by factorials. Both local witnesses vanish outside their selected memory space and the first eight Fock levels on the observed mode. Higher source levels can be mapped to product vectors outside both memory spaces. The test retains an extra observed level for the annihilation operator. It checks Gaussian integration by parts, square completion and the paired bound for these witnesses.
- Projecting the amplifier signal or the loss reference onto a coherent bra gives two remaining coherent amplitudes. The script checks individual Fock coefficients, including the complex phase and density factor. The five negative controls introduce a wrong transpose, a reversed Schmidt ratio, the wrong integration measure, a reversed logarithm and a conjugated heterodyne amplitude. Each change must produce a detectable discrepancy.

The calculations use double precision and a fixed random seed. Equality comparisons use absolute and relative tolerances of \(10^{-10}\), relaxed to \(2\times10^{-8}\) for finite differences and square completion. The witness calculation omits entries with quadratic coefficient at most \(10^{-13}\). These examples check finite calculations. They do not bound quadrature errors rigorously, optimize over all extensions or prove the limiting arguments.

```sh
python -B -W error checks/analysis.py
```

Expected output

```text
Schmidt weights and reciprocal tangents passed for 960 pairs
Entropy derivatives and modular integrals passed for 45 states
Balanced and unbalanced splitter checks passed for 20 examples
Finite coherent-source witnesses passed for 300 pairs
Amplifier and loss projections passed for 11520 coefficients
All five negative controls detected an error
```

## Rigidity and coherent compression

The first check sends 16 number states through a splitter, adjoins a fixed entangled ancillary pair and changes both local bases by complex isometries. It tests the triple product and its derivative, recovers both frames from the vacuum Schmidt decomposition, and checks their Gram matrices and the reconstructed image. Choosing distinct outer arguments detects the change in exponent when the split changes from 50:50 to 23:77.

The second check builds the amplitudes of the purified state for \(m=0.22\) and \(N=0.38\), truncating the photon count on \(B\) below 24 and 34 and normalizing each vector. It preserves the quotient and residue coherently. The relation \(b=e+\ell+r+dj\) partitions each Schmidt matrix into blocks. Their singular values give the entropies used to check the quotient law, the conditional mutual information chain rule and the bound by twice the quotient entropy. The six compression gaps agree across cutoffs within \(10^{-8}\) nats.

At the larger cutoff and \(d=6\), the coherent gap is about \(0.0000802\) nats and the bound is \(0.000398\). Copying the residue to an environment dephases it and gives a gap of about \(0.228\) nats. These are finite calculations for a specific extension. The proofs give the equality characterization and the optimal asymptotic rate.

```sh
python -B -W error checks/memory.py
```

Expected output

```text
Schmidt reconstruction passed and the unbalanced split was detected
Coherent residues passed for d = 1 through 6 at both Fock cutoffs
Dephasing at d = 6 exceeded the coherent upper bound
```

## Sharp exponential rate

The first check forms the two angular products in the sharp rate proof with finite Laurent polynomials, six photon components and a degree-eight exponential. It compares direct multiplication with the two separate frequency shifts for every pair of indices \(0\le j\le n\le12\), \(n\ge1\). The second check evaluates the squared coefficient in the normalized Gram recurrence for \(1\le j\le n\le40\) at each of three energies. Both checks use exact rational arithmetic. The full spectral and asymptotic estimates are proved in the text.

```sh
python -B -W error checks/rate.py
```

Expected output

```text
Fourier coefficients checked: 180
Squared Gram factors checked: 2460
```
