# Reproducing the finite checks

Run each command from the folder containing this file. Use Python 3.10 or later. The reported runs used Python 3.12.10. The five scripts use only the standard library, with integer or rational arithmetic and no numerical tolerances. They need no input files, downloads or solver. Each command should exit with status zero, produce the complete output shown and write nothing to standard error. A failed check raises an exception.

The scripts collect finite examples from the construction and its independent checks, with additional tests of the binary projection formulas. Each negative control exercises an alternative that fails on a tested example.

## Question laws and seed fibres

```sh
python -B -W error checks/questions.py
```

```text
Question laws: 4 graphs with contents, 541696 seeds, 137964 supported pairs
Erased component: 106 supported pairs, all residuals normalized
Negative control: no independent row or column in any full law
Conditional maps: 64 maps, 4080 seeds, 1047 fibres
Translations: 86064 compositions, 626544 elementary steps
Negative control: some intermediate flips change the question
```

The first calculation enumerates both type words and the shared two-bit content seed. It uses a loop, a directed graph with two loops and a three-type path with loops and two different choices of content maps. Counts are summed over these four instances. For each instance it checks activation of both copies, support inclusion and the nonnegative residual after subtracting the independently erased component with weight `2^(-4N)`, where N includes the added type. No row or column of the full law leaves the opposite marginal unchanged. This tests the distributional distinction in the anchoring appendix on small graphs.

For the three-level maps the script enumerates all seeds of lengths one through eight for eight specified cases at each length. It computes kernel bases by binary elimination and counts all translation subsets by a recurrence. The orbit is the whole fibre with uniform multiplicities. During a translation, each elementary flip preserves the selected vector. The question itself can change before the translation ends.

## Cells, digit transport and spectral slices

```sh
python -B -W error checks/cells.py
```

```text
Reflected traversal: 180 boxes, 315609 sites, both directions
Marker coefficients: 961 ordered dyadic pairs
Origin and strip rows: 8 cutoffs, 1936 strip basis vectors
Negative control: the strip map need not commute with the reverse shift
Spectral slices: 120 matrix cases, 242 nonempty intervals
Negative control: reversing the leakage direction can change its integral
```

The local successor and predecessor rules are compared with a recursively reflected traversal, with one to five physical coordinates per address, grades zero through five and one to six pages. The script checks the initial digit positions and both boundaries. It tests the start, equality and applicable end coefficients on the dyadic values 1 through 2⁻³⁰.

For cutoffs zero through seven the two strip maps are stored by their actions on basis vectors. The checks cover initial supports, disjoint ranges, the terminal ranks omitted by the two rows, the marker and digit identities, and commutation with the forward shift. Replacing this shift by the reverse shift fails at a boundary.

The slice calculation uses complex matrices of dimensions one through ten, with six choices per dimension and the corresponding adjoints. It sums over intervals between squared weight eigenvalues, including examples with zero and repeated eigenvalues. It checks the mass, weighted residual and leakage formulas for a contraction `X` and residual `X*X - X`, where `X*` denotes the adjoint. The two leakage directions can give different integrals.

## Prefix bounds and the two matchings

```sh
python -B -W error checks/readout.py
```

```text
Digit table: 199 target representations, 43712 words, 104640 entries
Negative control: a weak upper cut would admit 757 first excesses
Matchings: 392 digit words, 840 grades, 161856 vertices
Negative control: a wrong matching parity breaks lifted conjugation
```

The digit calculation uses bases 8, 16 and 64. It enumerates all words of lengths three, two and one respectively on the listed rational examples, including zero, one and positive terminating endpoints. It checks the choice of true digits, the centered table, the quadratic bound and the telescoping sum. The first-excess count includes extensions of the same prefix. It records where replacing the strict cut by a weak inequality would change admission.

The matching test uses every base-8 word of length one or two, every base-16 word of length two and the three-digit base-8 words over 0, 1, 4 and 7. It represents the two angle projections by diagonal numerators, opposite off-diagonal signs and a common squared numerator. This avoids rounding square roots. It checks the scalar readout, threshold carries, admissible bit patterns and conjugation of the lifted child projections, including wrap edges. Using the other parent matching breaks conjugation. These small bases test local identities independently of the growth condition in the infinite recursion.

## Binary measurement and score identities

```sh
python -B -W error checks/bell.py
```

```text
Binary triples: 48 resolutions, 64 product tests
Negative control: 24 reversed products fail
Readout blocks: 6 projections with coordinate supports
Weighted comparisons: 144 projection pairs, 5184 two-question tests
Negative control: a paired affine test can be negative
```

The block tests use the eight signed permutation matrices of size two by two. They form the original and rotated triples on each pair of axes, check the binary yes projections and ordered overlaps, and test the product projection for all ordered unitary pairs. Reversing the word can destroy idempotence. Six two-dimensional projections also give readout and coordinate support tests.

For four diagonal weight patterns, including two singular cases, the script clears denominators in the projection comparison, disagreement and commutator bounds. It uses two binary questions per side to test polarization for the difference of two yes projections and the support bound for a yes and a no outcome. Some paired affine terms are negative.

## Symmetric rule and exact adjustment

```sh
python -B -W error checks/normalization.py
```

```text
Signed rule: 860 assigned ordered pairs, 36 qubit strategies
Identical tracial copies: 6 exact scores
Negative controls: shifted and independent scores can differ, as can the two orders
Sections: 10206 intervals, 326592 five-bit suffix tests
Targets at interval endpoints: 62 lower, 62 upper
Affine adjustment: 4740 rational cases, 369 zero tails
Index mixing: 364 symmetric tables, 133588 entries
```

A synthetic list of ten signed occurrences on five groups, including two dummies, uses 43 copies per group under the rule `s = 1 + 2C₀ + 2A` with `C₀ = 11` and `A = 10`. The script checks disjoint assignments, transposition, same-group agreement, the discrepancy bound and the strict disagreement penalty by evaluating real qubit strategies exactly. It includes reversed occurrences, repetitions, marginals, constants and complements. In the identical-copy cases the players use a maximally entangled state. General choices distinguish the two orientations and can give different scores under shifted and independent sampling.

The section tests compare the clipped threshold with the defining strict inequality and the separate zero rule on five-bit suffixes. The affine tests use rational targets in the open unit interval and sample reciprocal slopes of polynomial degrees zero through three. They check the adjustment, diagonal capacity and parity. A separate enumeration builds all mixing tables in the script for common denominators through twelve. The synthetic scores and slopes test the normalization arithmetic without assuming they arise from the full verifier.

## Build the paper

Use pdfLaTeX with Latin Modern, AMS, mathtools, needspace, geometry, xcolor, microtype, hyperref and bookmark. The bibliography is included.

```sh
cd src
pdflatex -no-shell-escape -file-line-error -interaction=nonstopmode -halt-on-error main.tex
pdflatex -no-shell-escape -file-line-error -interaction=nonstopmode -halt-on-error main.tex
pdflatex -no-shell-escape -file-line-error -interaction=nonstopmode -halt-on-error main.tex
```

The result is `src/main.pdf`. The last pass should have no unresolved references or citations. TeX releases can differ in pagination and PDF bytes.

## Limits of the checks

These programs check finite algebra and counting identities. They do not implement the compression theorems, certify the external inputs, generate the full graded system, optimize over all finite-dimensional strategies or establish the limiting and uniform bounds. Those conclusions rely on the mathematical arguments in the paper and its cited results. The calculations and arguments were developed with AI assistance and have not undergone formal verification or journal peer review.
