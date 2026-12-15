# Reproducing the finite checks

Run the following commands from the directory containing [README.md](README.md). Use Python 3.10 or later with assertions enabled. The first two commands use only the standard library. The remaining five require NumPy, and [haar_rigidity.py](checks/haar_rigidity.py) additionally uses SciPy. All seven commands should exit with code 0 and empty standard error. Each entry point rejects optimized mode. The inputs are constants, enumerated lists or data generated from fixed seeds.

The reference run used CPython 3.12.10, NumPy 2.4.6 and SciPy 1.18.1. These particular NumPy and SciPy releases require Python 3.12 or later. On older interpreters use compatible package releases. A second run with NumPy 2.5.5 gave the same output except for two printed residuals in the final test. For the key off-diagonal distance it gave 3.33e-16, and for the right Pauli modulus it gave 6.13e-16. The numerical programs request one thread from common BLAS backends. Printed errors, residuals and near-zero slacks can vary with numerical libraries and hardware. Compare them with the stated tolerances. The combinatorial counts and exact rational comparisons are independent of floating-point rounding.

~~~sh
python -B -W error checks/interpreter.py
python -B -W error checks/fixed_test.py
python -B -W error checks/checks.py
python -B -W error checks/decoder.py
python -B -W error checks/haar_rigidity.py
python -B -W error checks/matching.py
python -B -W error checks/private_converse.py
~~~

## Decimal counter program

[interpreter.py](checks/interpreter.py) calls the transition table in [observable.py](checks/observable.py). For each integer in the ranges 1–99 and 970–989, plus 9719 and 9801, start at each of five points. Use the three fixed permutations in the script and their inverses. Start with deliberately stale bits and register, enumeration counter one less than the target and other work counters zero. Each tick checks the two clocks and nonnegative counters. On completion verify the restored counters, transition back to the start state and agreement with an independent direct evaluation of the decimal digits from least to most significant.

The times include the tick returning from a previous completed integer. Check that each duration is independent of the starting point on this action. The comparison tests the control program used in [Appendix A](src/score.tex). It does not check every possible history or prove robustness to malformed histories. The reference output is [interpreter.txt](checks/interpreter.txt).

Expected standard output

~~~text
First nine completion times: 10 24 41 61 84 110 139 171 206
Decimal-command comparisons: 605
~~~

## Boolean query generator

[fixed_test.py](checks/fixed_test.py) uses [observable.py](checks/observable.py) to access the local predicate. Each query is a tuple of signed, one-based permutation indices in walking order. A negative entry means to follow the inverse. A reply of 1 means that the walk moved the starting point. A reply of 0 means that it returned. The bit packing for the first 38 color bits is little-endian. The program reads the query paths even when an implication using the answer is disabled.

Calling fixed_test() creates a generator. Call next once, then send one movement bit per walk. The Boolean result is returned as StopIteration.value. The check counts the queries symbolically. There are 352 transported color bits and 84 nonempty tests for a fixed point in addition to the 38 original bits. Cycle marking tests 474 data words plus two more at each of 1025 positions. The resulting 487,900 walks contain 500,675,600 steps. Testing eligibility with 103 names at the origin and after every step gives

$$
487900+103(1+500675600)=51570074803.
$$

The generator preserves duplicates. The check reads only a prefix of this final list, compares local scores for simple color assignments and runs small three-position cycle examples through the full compression procedure with eligible and ineligible slices and both directions of walking. The reference output is [fixed_test.txt](checks/fixed_test.txt).

Expected standard output

~~~text
Universal source: 63 names + 38 colours + 2 cycle names -> 3
Cycle queries, outer steps, final movement queries: 487900 500675600 51570074803
Small end-to-end compression and cycle witnesses passed.
~~~

## Channel calculations

[checks.py](checks/checks.py) reruns the preceding Boolean generator checks and calls [balanced.py](checks/balanced.py). The main NumPy generator uses seed 567014. The program requests one thread for common BLAS backends. Unless indicated otherwise it uses a maximum absolute tolerance of $10^{-10}$ for matrix and scalar comparisons. Entropies use base two, drop eigenvalues at most $10^{-14}$ and require all eigenvalues above $-10^{-10}$ in the main script. All random checks are finite consistency tests.

- **Physical and logical measurements.** At $N=5$, the ten cliques on 25 letters test the physical resolution and the conditional Schmidt weights. For the logical measurement, integer multiplicities and distinct pairwise Walsh differences check 65,536 patterns with 4,096 signs apiece without materializing 268,435,456 matrices. Enumerate all 1,024 cochains for each of 60 target supports. Repeat pattern completion at $N=17$. The row rank comparison uses NumPy’s numerical matrix rank.
- **Steering and readout.** Check quaternion basis identities and 30 random real linear combinations with unit-length coefficient vectors. Test both transpose choices, all 16 sign patterns, all six unordered pairs and both orientations after random unitary rotations. The comparisons include conditional entropy, tracial marginals for real readout and recovery of the imaginary skew blocks by the six-outcome measurement.
- **Recovering labels.** Enumerate all unordered pairs of distinct four-bit symbols, append three declaration bits to the graph description and test 50 switched and relabeled star graphs on 257 vertices. Try every pivot for undoing the switch and recover the encoded bits from degrees and edge count.
- **Haar quantities.** Use 140-point Gauss–Legendre quadrature at 41 Bloch radii, with absolute tolerance $10^{-8}$ for the entropy bounds and endpoint. Integrate over five latitudes and twelve azimuths for each of 100 random real three by three matrices scaled to operator norm one. Compare the second and fourth moments and allow $10^{-11}$ slack in the polynomial lower bound.
- **Coherent masks.** A model with four public values and four hidden values prepares three-qubit vectors. For twelve mixed coherent inputs check the isometry, both routing entropies, dephasing of the public register and masking inequalities. Premature dephasing of the hidden register is detected by a matrix norm difference exceeding $10^{-4}$.
- **Private probes.** Seed 123083 produces twelve mixed five-qubit inputs. Test both controlled bits, the identity and three Pauli matrices, all four phases, both Hadamard signs and the real change of basis of the conjugation flag. The tolerance is $3\times10^{-11}$. A nonzero contribution to the first Fourier coefficient is checked separately by a norm threshold of $10^{-5}$.
- **Shifted records.** Seed 813510 gives 50 states at each alphabet size 2, 4 and 8 with quantum side information of dimension three. Compare two entropy inequalities per state with $10^{-10}$ slack. Here the permitted eigenvalues exceed $-10^{-11}$ and the entropy cutoff remains $10^{-14}$.
- **Reset rules.** For periods 1 through 100 use rational arithmetic at each successive nonreset step. For $d$ the larger denominator of the two fractions, check positions $0,1,2,d-1,\lfloor d/2\rfloor,2d+7$. Check the digit and carry bounds, period and difference identity. The large auxiliary cycles are sampled.

The reference output is [finite.txt](checks/finite.txt).

Expected standard output

~~~text
Universal source: 63 names + 38 colours + 2 cycle names -> 3
Cycle queries, outer steps, final movement queries: 487900 500675600 51570074803
Small end-to-end compression and cycle witnesses passed.
Physical resolution and weighted Schmidt coefficients passed.
Exact balance at N=5: 65,536 patterns x 4,096 signs = 268,435,456 labels.
All 60 target supports x 1024 cochains and N=17 completion passed.
Two Hadamard outcomes, first Fourier coefficients and real flags passed.
150 shifted-record inequalities with quantum side information passed.
Finite-attainment reset rules for periods 1 through 100 passed.
Quaternion steering, all six pairs, two routings, signed Y tomography passed.
120 unordered symbol pairs and 257-vertex switched star tests passed.
Haar cap 0.278652479556, polarizations and fourth moment passed.
12 coherent mask models: isometry, both routed entropies,
Fourier dephasing and conditional mask inequality passed.
All finite checks passed.
~~~

## Thinning and local decoding

[decoder.py](checks/decoder.py) uses seed 76451388 to check formulas from [§5](src/thinning.tex), [§6](src/local.tex) and [§7](src/entropy.tex). It enumerates the contexts of a random cut twice, once under the active experiment and once under the default experiment. It compares the resulting weights after rescaling by the branch probabilities. These comparisons and the 40 subset and prefix calculations use rational arithmetic, including the case of no available slot.

The numerical part tests 128 correlated classical-quantum inputs with three-dimensional side information and alphabet sizes 2 through 5. It also tests eight two-use inputs with 16 choices of retention rates. The script checks multiplication in a 16-element group, both orientations of the decoder and sign inversion with 128 Walsh sign patterns. For the inversion identity alone it uses three small cliques at $N=3$. The channel construction requires $N\ge5$. The numerical tolerance is $2\times10^{-11}$. Entropy calculations omit eigenvalues at most $10^{-14}$ and check that the least eigenvalue is at least $-2\times10^{-11}$.

Expected standard output in the reference environment

~~~text
Cut h=2, g=2, beta=1/7 matched all 32 context probabilities exactly.
Cut h=4, g=1, beta=3/19 matched all 500 context probabilities exactly.
Cut h=3, g=2, beta=1/100003 matched all 384 context probabilities exactly.
Shifted records verified for 128 classical-quantum instances.
Thinning verified for 8 two-use inputs and 16 retention choices each.
16-element group, 6 intertwining tests, 12 signed columns and both orientations verified.
Sign inversion verified on 183 pairs with three-dimensional side information.
Subset and prediction weights match in 40 exact cases including no available slot.
~~~

## Haar rigidity

[haar_rigidity.py](checks/haar_rigidity.py) uses seed 251215 for [Proposition 8.1](src/haar.tex). With exact rational arithmetic it compares the first and second derivatives of Bernoulli set averages with sums over omitted sites. It also checks disjoint marking, the probability that both targets remain unmeasured and the integrated weight of each random-order prefix size. The primary set contains one to six sites and the second set one to four.

The program compares the one-qubit divergence formula with SciPy quadrature at eight radii and checks entropy bounds on a denser grid. A spherical rule with 22 latitudes and 38 azimuths tests reconstruction with a quantum reference and the erasure inequalities. A separate rule with 40 latitudes and 48 azimuths tests 174 two-qubit states, including product states, a Bell state and nearly pure marginals. It checks conditional Bloch vectors against direct partial traces, moments, purity and the bound on distance to a Bell state. It also selects rows and columns after forming random Gram matrices. The bounds in the code allow absolute errors between $10^{-12}$ and $10^{-10}$ according to the comparison. Section 8 gives the argument that sparse observations suffice to match nearly all physical sites in the limit.

Expected standard output in the reference environment

~~~text
Exact sampling derivatives, marking, pair omission and random-order weights passed.
Entropy bounds on 1559 radii and independent quadrature, max error 6.65e-15
Inverse on a four-dimensional reference, max error 5.59e-15
Erasure and conditional erasure comparison on 28 states, min slack 2.22e-16
Moment, purity and Bell tests on 174 states, max quadrature residual 1.39e-15
Conditional Bloch formula versus direct partial trace, max coordinate error 5.01e-13
Adaptive row and column bounds on 40 pairs of real Gram factors passed
~~~

## Matching and transport

[matching.py](checks/matching.py) uses seed 434552042 and an absolute tolerance of $2\times10^{-11}$ for numerical comparisons in [§9](src/recovery.tex), [§10](src/diagnosis.tex) and [§11](src/gluing.tex). Forty choices of local frames cover both orientations. For each, the program tests all six letter pairs, four sign choices and two routed halves. It compares two frames at seven perturbation sizes. It checks sampling twice from the posterior for 60 joint laws and enumerates every ordering of up to five sites to compare two prefix averages.

For $N=5$ the program compares marginalization and dummy substitution for 16 states, ten edges and 36 dummy values, including a state with zero probability on some edges. It compares triangle consistency with the existence of vertex signs on every one of the $2^{10}$ edge assignments. The final calculation uses two permutations of 13 points and every word of length zero through five in the generators and their inverses. These are finite transport and multiplicity tests. The passage from conditional matchings to an action on an unbounded set of uses is analytical.

Expected standard output in the reference environment

~~~text
Verified 1920 signed kernels across both routed halves.
Checked 280 phase estimates for pairs of frames.
Checked posterior sampling and uniform replacement for 60 joint laws.
Prefix averages verified for all permutations through N=5.
Checked 5760 combinations of states, edges and dummy values.
Found 16 integrable central cochains among all 1024 assignments.
Checked transport and probe multiplicity for 1365 words including the empty word.
~~~

## Private converse

[private_converse.py](checks/private_converse.py) uses seed 172910 for [§12](src/private.tex). It compares the observed and forced prefix laws by rational arithmetic at blocklengths one through three, with selected branch probabilities $1/16$ and probe retention probability $2/5$. The count of 3,555 refers to distinct weighted contexts across the three lengths.

Six input states on six qubits test the probe and paid branches, including a coherent key with a zero-probability sign. The script checks both control bits, four Pauli choices, both signs and four phases. It compares the Fourier coefficients, polar factors under partial trace, cancellation under the Pauli average and entropy inequalities after dephasing. It also tests removal of key reports on three sites and unused labels on two sites. Those tests include deterministic parity constraints. The numerical tolerance is $10^{-9}$, and entropy calculations omit eigenvalues at most $10^{-13}$. For equalities the residual is the largest absolute entrywise difference. For inequalities it is the largest positive violation, recorded as zero when all comparisons hold without slack. The prefix identities use exact equality. These examples do not establish the general recovery or converse estimates.

Expected standard output in the reference environment

~~~text
common opposite control block              384 checks, max residual 0
dephased paid lower bound                    6 checks, max residual 0
dropping all key reports                     4 checks, max residual 0
dropping all unused labels                   3 checks, max residual 0
exact prefix identities                   3555 checks, max residual 0
key off-diagonal distance                    6 checks, max residual 4.44e-16
key positivity bound                         6 checks, max residual 3.33e-16
ordinary strong subadditivity                6 checks, max residual 0
paid after dephasing                        12 checks, max residual 1.39e-17
paid comparison                              6 checks, max residual 0
paid distance contraction                    6 checks, max residual 0
polar factor before partial trace           96 checks, max residual 0
polar modulus                               96 checks, max residual 0
probe Fourier coefficient                   96 checks, max residual 2.86e-17
probe sign blocks                          384 checks, max residual 2.19e-17
right Pauli modulus                         96 checks, max residual 6.14e-16
summed key deficits                          4 checks, max residual 0
trace after all test types                  48 checks, max residual 8.88e-16
traceless Pauli cancellation                72 checks, max residual 1.43e-17
two key shifts                              96 checks, max residual 0
weighted label deficits                      3 checks, max residual 0
~~~

## Figures and paper

The four vector PDFs are included in the source directory. To regenerate them, install ReportLab (reference version 5.1.3) and run the following optional command from this directory. This replaces the four figure files. It uses only standard PDF fonts and drawing primitives.

~~~sh
python -B -W error src/figures.py
~~~

Expected standard output in the reference environment

~~~text
Max left gap 0.01862027341211614
~~~

The value is a diagnostic on the plotting grid. The analytic lower bound is established in [§8](src/haar.tex). To compile from this directory, use the TeX packages listed in the [README](README.md) and run

~~~sh
cd src
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
~~~

The build should produce main.pdf with resolved citations and cross-references. TeX versions can change pagination. None of the commands evaluates a regularized capacity, supplies a halting oracle or verifies the asymptotic proof.
