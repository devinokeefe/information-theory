# Reproducing the finite checks

Run each command from the directory containing this file with Python 3.11 or later, assertions enabled and NumPy installed. The recorded runs used CPython 3.12.10 and NumPy 2.4.6. The scripts run offline and create no files. Each should exit with status zero, write nothing to standard error and print the lines shown below.

## Terminal cases, conditional linear maps and section endpoints

```sh
python -B -W error checks/reduction.py
```

```text
12 consistent terminal cases spanning membership and nonmembership in both rows
1024 seven-level paths and both full averaging matrices checked at 3 fiber sizes
11904 binary section comparisons and 720 upper-cut digit tests
Negative controls detected an incomplete search equivalence and a missing zero clause
Some individual bit flips leave their fiber before the full translation returns
PASS (integer and rational arithmetic)
```

The first check is a conditional truth table. It takes the implications from the first terminal verdict as hypotheses. Acceptance takes priority in a tie. Two searches can first halt at level 0, 1, 2 or never. The table enumerates membership, the existence of perfect finite or general tracial witnesses and the two upper bounds of $1/2$. It imposes the model inclusions and incompatibilities, then tests the conclusions for the co-c.e. and decidable cases. In particular the co-c.e. case uses an equivalence between the accept search halting and failure of the general tracial witness condition. Retaining only the forward implication permits a false conclusion. This is a finite check of the logical dependencies. It does not run a universal machine or check any formal source declaration.

Two explicit seven-level maps use nine binary seed coordinates in opposite orders. Earlier parity outputs determine later register sets and ranks. The script reconstructs each sequence of realized maps from the final question. It enumerates the kernels of the small blocks, builds a padded list of translation generators, checks each elementary involution and verifies commutation of the full translations. For each side it multiplies the two-point averaging operators on all 512 seeds, retaining integer numerators, and compares every entry with averaging on the exact fiber. A single elementary flip can change the question even when the full translation preserves it.

The section checks use targets $0,1/8,1/3,7/16,3/4,1$. They cover section lengths one through five and all five-bit suffixes. The zero suffix is admitted even when the section starts above the target. The digit checks take five successive steps in bases 8 and 16, including the constant tail at one and terminating expansions. Every increased digit gives a strictly excessive prefix. For each scalar residual $s$ the script checks that positivity requires an increased digit and that $s+s^2/b\le0$ on the nonpositive range for base $b$.

## Pauli repair, spectral cuts, dilations and abstention

```sh
python -B -W error checks/transfer.py
```

```text
4 Pauli repairs including a change from rank 3 to rank 4
8 spectral cut calculations and 9 common-weight dilations checked
48 question pairs with aborts, including joint abstention of probability one
Omitting an intermediate cut or the density scale changed the result
PASS (absolute tolerance 4e-11)
```

The matrix examples use a fixed random seed. For the signed one-pair Pauli group, the script constructs the column of adjoints, its range projection and the regular-action average. It checks the intertwining and threshold bounds, the negative central sign and the matrix units on the invariant corner. In dimension two the three perturbations have multiplicative defect below $1/8$. An extra one-dimensional summand gives an example outside that small-defect regime. Two eigenvalues then lie at the threshold $1/2$, and including them changes the rank from three to four.

The spectral cut examples use eigenvalues $0,1/4,1/4,1/2,1$ for the weight $S$. The integrals are finite sums over intervals between successive eigenvalues of $S^2$. They check the mass and weighted norm identities, the ordered leakage sum with coefficients $(s_j^2-s_i^2)_+$, the commutator estimate and a compressed product relation. Dropping the intermediate projection changes that relation.

The common dilation uses local dimension 2, 3 or 5 and two to four answers. It checks the joint probabilities before and after replacing two POVMs by projective measurements, with $\widehat T=\sqrt m\,e_{11}\otimes T$ for $m$ outcomes. It checks the matching-error and commutator estimates. Omitting the square root leaves total mass $1/m$.

For the one-coordinate alternating game the script gives each player an abort outcome and uses three independent copies. It sums the joint distribution of the first ordinary answers, with a fixed fallback. It compares this actual score with the contribution of disjoint events in which both players first answer on the same winning copy. It also computes the limiting bound using zero for a term with zero participation. The sampled noncommuting effects satisfy the stronger matrix comparison $W\le\sqrt{3/4}\,(A^{1/2}\otimes B^{1/2})$, where $W$ is the winning operator and $A,B$ are average local participation effects.

## Separators, regular masks and ordered selection

```sh
python -B -W error checks/selector.py
```

```text
Square game gave classical 34/36 over 262144 Alice strategies and tracial 36/36
14 parity kernels for 1, 2 and 3 coordinates, with exact saturation
1540 cyclic masks with regular rows, regular columns and active diagonals
73924 marginal comparisons across all 8 ordered partitions
Selector checked on 25 deterministic and 4 adaptive no-signaling strategies
Constant tags attain 15/16 and 1 on the two sides of the last boundary
Negative controls detected irregular masks and correlated questions
PASS (integer and rational arithmetic)
```

For the six-context square game the script optimizes Bob's deterministic answer at each of his questions for every deterministic Alice strategy. It independently constructs the joint spectral projections of the six contexts, multiplied by four to keep all entries integral. The resulting trace probabilities have denominator 64. The script checks every outcome pair, including the diagonal equality rule.

For $k=1,2,3$ the alternating game uses the pairing $x_1 y_2+x_2 y_1$ over the binary field in each coordinate. Every answer shift is a permutation, giving uniform no-signaling marginals and agreement on the diagonal. The script verifies the parity expansion and the row Gram matrix of every subset kernel. The normalized kernel for a subset $I$ has norm $2^{-|I|}$. The resulting bound $(3/4)^k$ is attained by the deterministic local answers $x_1x_2$ and $y_1y_2$ in each coordinate.

The mask grid takes even sizes from 2 to 40, every positive even number of active differences and every compatible even count of automatic differences. The selection grid takes every partition of the four ordered models into consecutive blocks and all pairs of marginal distributions with denominator seven on those blocks. With zero-based block labels $j$ and $l$ blocks, the test uses $a_j=(2j+1)/(2l)$ and $b_j=(2j+2)/(2l)$. It compares the sum of the lower-tag and higher-tag bounds with the completion penalty in each model. Zero and unit marginals are included.

A concrete two-tag game has $32\cdot64=2048$ questions per player. The first tag has one answer and accepts all differences modulo 32 except $\pm1$. The second uses three alternating coordinates. Here $2(3/4)^3\le(15/16)^2$. The script checks 25 deterministic tag pairs and four local tag choices depending on both the question and a no-signaling answer. The constant tags realize scores $15/16$ and one. The general selection argument supplies the upper bounds against arbitrary strategies.

Two failures illustrate the hypotheses. An irregular upper mask accepts a five-by-five square and three other diagonal entries out of 64 pairs. Switching to an independent regular lower mask of density $3/8$ when both local indices are outside the square gives $(25+9\cdot3/8)/64>28/64$. For correlated uniform questions $x=y$ on four symbols, let only $(0,0)$ win and participate only at zero. The value, win mass and both participation probabilities are $1/4$, violating the free-question abstention bound.

## Tensor and tracial squares

```sh
python -B -W error checks/squares.py
```

```text
2970 trace comparisons and 30 tensor and single-square evaluations
3 simultaneous reflections and 3108 mixed word moments checked
Negative controls detected strict trace loss for effects and a wrong row phase
Separate exceptional blocks and omitted right adjoints changed the word tests
PASS (absolute tolerance 3e-11, negative-control gap above 1e-4)
```

Each example has three questions, one to five answers and matrix dimension 2, 3 or 5. The script uses both general unitaries and reflections coming from projective measurements. It checks the sequential effect resolution, the tensor operator on the normalized trace vector, and the following comparison for every pair of effects $E,F$.

$$
 \tau((FE)^*FE)\le\tau(EFE)\le\tau(FE).
$$

Both inequalities are equalities for projections. The sum of the squares over every answer pair at fixed questions is bounded by the identity. The winning column uses entries $FE/3$. The script combines these entries with a coisometric row, checking equality of squared moduli at each chosen evaluation. The cases include a zero column and a common kernel. Reversing the phase of the second row coefficient can destroy equality.

The two-generator test uses six positions at powers of two on a cycle of length 128. It computes diagonal blocks of the commutators and multiplies all cyclic translates. Three reflection assignments are reproduced simultaneously. For arbitrary unitaries it tests every signed word of lengths one through four on three symbols with auxiliary cycles of lengths three and five. Each normalized trace discrepancy is at most $2/k$ for cycle length $k$. Moving the exceptional blocks independently can give discrepancy $4/k$ on a length-two word. A separate vectorization test detects omitted adjoints in the right action.

## Scope

These are finite arithmetic and matrix checks. They supplement the mathematical arguments for the compiler, the simultaneous value ranges and the transfer to a single square. They do not establish the formal compression input, the limiting arguments for general tracial algebras, the existence of the finite-to-commuting separator or the classifications of infinite families of values and norms.
