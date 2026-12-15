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

## Equality and conditioning dimension

Run the commands from the package root with Python 3 and NumPy. These finite checks supplement the proofs. The scripts use singular values of small coefficient matrices and never form a density matrix on all four systems.

```sh
python -B -W error checks/equality.py
```

The integer checks construct disjoint partial matchings for every admissible rank triple with both support ranks at most 13. They check the minimum conditioning dimension for each excitation count from 1 through 10,000. For small examples the script constructs the four-party vector, recovers the two-party marginal and computes the four Schmidt spectra directly. It checks the entropy identity and both memory ranks for interior parameters, then checks endpoints and zero weights separately.

The negative controls violate the three rank constraints one at a time and remove the split-dependent term from the entropy identity. Three further extensions leave the two-party marginal unchanged. They respectively unbalance the two vacuum pieces, put the vacuum in both kernels and place it in both supports while keeping it orthogonal to the excitation.

Expected output

```text
7899 sparse rank triples and 10000 integer minimum dimensions
74 attaining purifications with four cut spectra and both memory ranks
7 boundary and zero-weight cases
Negative controls rejected three missing rank conditions and an omitted split term
Three nonoptimal extensions retained the state and missed equality by more than 1e-4
PASS (integer checks and absolute tolerance 3e-11)
```

## Graph estimates and vacuum coherence

```sh
python -B -W error checks/conditional.py
```

With fixed seed 43617, the script tests 100 pairs of independently chosen positive matrices and 192 pairs of related coherent and incoherent purifications. It verifies noncommutation on both sides in all 484 cases. At nine thresholds per case, including two in \((2,2/p)\), it evaluates the negative traces by diagonalization and the graph projections by QR decomposition. The two estimates are compared with the entrywise formula, including both kernels.

The entropy tests use the actual first row of the reduced state to compute the weighted vacuum term. They check the inverse hyperbolic tangent coefficient against 128 terms of its series with a geometric tail bound. Three pure states with \(p\) approaching 1 test the ratio of the excess conditional mutual information to the correction. Separate negative controls raise the graph contribution by 5% and exchange two unequal weights in the coherence formula.

Expected output

```text
100 rectangular or square graph tests with independent input spectra
192 coherent and 192 incoherent states with moment comparisons
Three pure states approached the weighted bound with a final ratio below 1.08
Negative controls rejected a 5% graph increase and interchanged coherence weights
PASS (absolute tolerance 3e-10 and negative-control gaps above 1e-4)
```

## Amplitude damping

```sh
python -B -W error checks/damping.py
```

```text
369 balanced identities and 1845 other environment splits
1107 complex input comparisons with population held fixed
Damping 1/2 reached ln(4/3) at population 4/9 and excluded population 1/2
```

The input grid includes both endpoints, populations j/40 and nine damping parameters. The script computes all four entropies of the balanced and five unbalanced extensions by cutting the pure state on different sets of registers. It also tests three choices of off-diagonal amplitude per population, including complex amplitudes, against the diagonal conditional-entropy bound. The tolerance on entropy comparisons is 2×10⁻¹² nats. With damping 1/2, population 4/9 attains ln(4/3), and population 1/2 gives a smaller value.

None of the scripts optimizes over all conditioning dimensions or certifies an asymptotic capacity.
