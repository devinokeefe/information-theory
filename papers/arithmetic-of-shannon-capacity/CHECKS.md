# Reproducing the checks

Run from the repository root with Python 3.10 or later. The reference run used CPython 3.12.10. The test scripts import only the standard library and require normal Python assertions. All assertions use exact arithmetic. Two approximate decimal values are printed for convenience. There are no numerical tolerances, random inputs, external datasets or downloads. A successful run exits with code 0 and prints the lines shown below.

~~~sh
python -B -W error checks/verify.py
python -B -W error checks/check_arithmetic.py
python -B -W error checks/independent_graphs.py
python -B -W error checks/independent_arithmetic.py
python -B -W error checks/poly.py
~~~

## Graph certificates and finite examples

[verify.py](checks/verify.py) checks the explicit graph and polynomial data. The [reference output](checks/verify.txt) is

```text
Petersen: rank 5 for K-J, stars and binomial bound through n=80
Binary pair: exact PSD rank for X minus J = 25
Binary pair: exact PSD rank for Y minus J = 6
Sign graph: independence 4 by exhaustion, paths through n=4
Quintic: 552 trial divisions mod 23, irreducible (2,3) factors mod 13
Three length sets through n=89, rational denominators through d=120,
and the strict finite cubic bound at multiples of 3 through n=60
All finite checks passed.
```

| Part of the paper | What the script verifies |
| --- | --- |
| Proposition 1.1 | Constructs the ten two-subsets and the Petersen adjacency matrix. Checks degree, the square of the matrix, all five stars, positive semidefiniteness of $4I+2A-J$, and the contribution of the summands with at least as many Petersen as complement positions for $1\le n\le80$. |
| Lemma 2.2 | Enumerates the 32 odd-weight vectors, checks the two displayed independent sets, verifies the dot-product-preserving transformations, checks the character matrix square, and tests the diagonals and required zeros of both real handle matrices. Exact Schur complements give the ranks of $K_X-J$ and $K_Y-J$. These ranks refer to the real Gram matrices, separately from the fractional binary rank costs. |
| Section 4.3 | Exhausts the five-subsets of the 25-vertex sign graph to exclude size five. Checks the indicated independent four-set and each difference class. Enumerates the path codes of lengths one through four and tests every pair of codewords for distinguishability. |
| Section 5.5 | Tests the signs at six and eight for $g(z)=4z^5+z^2-31424$. Divides by all 23 monic linear and 529 monic quadratic polynomials modulo 23. Checks the stated factorization modulo 13 and the absence of roots of either factor. The Galois-group conclusion uses the argument in the paper. |
| Sections 4.2, 5.1 and 6 | For generators $(3)$, $(4,7)$ and $(6,10,15)$, checks the code-size identity and compares attainable sums with the lengths admitting a zero count difference through 89. Checks every crossing and its value for $2\le d\le120$ and $1\le r<d$. Evaluates the join-free mixed-power sum for $X^{\boxtimes 2}\sqcup(20Y)$ at all positive multiples of three through 60 and compares with the capacity raised to that length. |

The code-size checks use the proved mixed-power formula. They do not run a maximum independent set search on the large graph powers. The matrix checks verify the inputs to the weighted bound. Its validity for arbitrary expressions and lengths requires the proof.

## Degree choices and the progression construction

[check_arithmetic.py](checks/check_arithmetic.py) checks multiplicities and the simultaneous value and derivative conditions. The [reference output](checks/check_arithmetic.txt) is

```text
Degree schedules: 12 generator-set and divisor pairs
Quadratic field: two signed integral targets, eight allowed exponents
Positive representation: eight positive multiplicities and zero derivative
Progression: 6 value and derivative identities including both residue endpoints
All arithmetic checks passed.
```

**Degree choices.** For generator lists $(1)$, $(3)$, $(4,7)$, $(6,10,15)$, $(4,8)$ and $(6,12)$, use each divisor $d$ of the gcd, with $\gamma=2^{1/d}$. The script picks the first positive integer $q$ satisfying $2\cdot6^d<q^d<2\cdot8^d$. It checks that each graph multiplicity is integral and that each proposed length-$k$ code has size $(C\gamma)^k$. These identities eliminate radicals using $d\mid k$.

**A number-field test.** Use the data

$$
K=\mathbb Q(\sqrt{65}),\qquad a=1+\sqrt{65}/3,\qquad b=-1/5,\qquad y=-1+\sqrt{65}.
$$

The script represents each field element by its two rational coordinates. It uses exact comparison of squares at the chosen embedding. Each column stores the coordinates of the two entries of $v_j(x)=(h_j(x),j h_j(x))$ in Section 5.2.

1. Solve for $(a,0)$ and $(b,0)$ in both four-column bases at $y$. Let $B$ be the least common multiple of 64 and the resulting denominators. At $x=(B+1)y/B$, check the two embedding conditions.
2. Solve again and verify that the clearing denominators for positive and negative indices divide $(B+1)^4$ and $B^5$, respectively. Combine the coprime clearings with Bézout coefficients, and evaluate the resulting integer lists $u,w$ against the original target vectors.
3. Reserve $10^{-6}$ on each of the eight signed columns. Search four-column subsets for a nonnegative rational representation of the residual for $(a,0)$. Add back the reserved weights and clear denominators. The resulting positive integer list $p$ gives $(La,0)$ for a positive integer $L$.
4. Choose $m_0$ using the two endpoints of $0\le r<L$. For $m=m_0,m_0+1$ and $r=0,\lfloor L/2\rfloor,L-1$, check positivity of the multiplicities $mp+ru+w$ and evaluate the two coordinates. They must give $((mL+r)a+b,0)$.

This is a fixed example. It tests the arithmetic of the construction without building large graphs. It does not verify the cone lemma for arbitrary number fields, establish priority, or replace any proof for unbounded lengths.

## Checks written from the statements alone

The second AI reader wrote [independent_graphs.py](checks/independent_graphs.py), [independent_arithmetic.py](checks/independent_arithmetic.py) and their polynomial helper [poly.py](checks/poly.py) without seeing the manuscript's proofs or the earlier verification code. The files are presented with minor formatting, documentation and assertion safeguards. Their outputs match those of the original independent runs.

### Graphs, degrees and the quintic

The [graph output](checks/independent_graphs.txt) is

```text
X,Y: alpha 6 4 handle Gram ranks 26 7 Y rank certificate clique count 32 distinct cliques 32
P, complement: alpha 4 2 handle Gram ranks 6 5
C5 sign construction n / size 1 4
C5 sign construction n / size 2 20
C5 sign construction n / size 3 100
C5 sign construction n / size 4 500
cyclic sign functions tested (orders 1 through 9) 61
semigroup / degree parameter pairs 13
rational templates tested 19900
quintic reductions mod 3, 5 [[2, 1], [2, 2, 1, 1, 1]] [[2, 1, 1], [2, 4, 4, 1]] quartic remainders [[2, 1], [1], [0, 2]]
quintic root approx 6.010911971071293 capacity approx 6539.2902917587535
```

- A search over bit masks computes the two one-use independence numbers for each complementary pair. A separate family of 32 transformations gives 32 six-element cliques of $Y$. Each vertex lies in six of them. Exact row sums, zeros and positive semidefiniteness test the **whole** Gram matrices. In the first script, subtracting the common handle contribution $J$ lowers each reported rank by one.
- For cyclic groups of orders one through nine, the script checks the one-use formula for each of the 61 even sign functions vanishing exactly at zero. For the specified order-five graph it constructs the path codes through length four and compares every pair of words.
- For seven choices of generators, the script compares sums of generators against the zero count-difference condition through length 60. Thirteen combinations of generators and degrees pass the divisibility tests for an alternative choice of the interior parameter. In degree $d>1$ that parameter is $(6^d+2)^{1/d}$. It then checks every rational template of Section 5.1 through $d=200$.
- For the quintic in Section 5.5, the script tests reductions modulo 3 and 5, independently of the manuscript's primes 23 and 13. The factor degrees $(1,4)$ and $(2,3)$ permit no common proper factor degree, and the second reduction supplies the cycle type $(2,3)$. The quartic test uses the three monic irreducible quadratics over the field of three elements. Only the two displayed decimal approximations use floating point, after 65 steps of exact rational bisection.

### Two translations in one field

The [arithmetic output](checks/independent_arithmetic.txt) is

```text
quadratic example common denominator 6300371517440000 N 75604458209280000 cone support after reserving slack (1, -1, 2, 10)
verified signed targets 3 residue period digits 331 threshold digits 797 translated checks 8
```

This example uses $\mathbb Q(\sqrt2)$, with $y=-1+5\sqrt2$, $a=\sqrt2/5$ and translations $-3+2\sqrt2/7$ and $7/11-\sqrt2/13$. The script clears both bases at one rescaled point, verifies the three signed representations and reserves positive coefficients on their common support. It searches for four additional columns with $1\le |j|\le10$. The printed support is for the residual after reserving the positive coefficients. It verifies the value and derivative for four indices per translation, including the two end remainders. The indicated threshold is sufficient for this construction and need not be minimal.

### Polynomial helper

The graph script imports [poly.py](checks/poly.py). Its optional standalone run prints the [factor list](checks/poly.txt) for 18 primes. Each line gives the prime, factor degrees and coefficients of the monic factors in increasing degree order. Repeated factors are retained. The table by itself makes no Galois-group assertion at a prime of repeated reduction.

```text
3 [1, 4] [[2, 1], [2, 2, 1, 1, 1]]
5 [2, 3] [[2, 1, 1], [2, 4, 4, 1]]
7 [1, 4] [[4, 1], [3, 1, 2, 3, 1]]
11 [1, 1, 3] [[1, 1], [2, 1], [10, 7, 8, 1]]
13 [2, 3] [[5, 8, 1], [7, 7, 5, 1]]
17 [1, 1, 1, 2] [[6, 1], [6, 1], [10, 1], [5, 12, 1]]
19 [1, 1, 1, 2] [[9, 1], [11, 1], [12, 1], [1, 6, 1]]
23 [5] [[10, 0, 6, 0, 0, 1]]
29 [5] [[3, 0, 22, 0, 0, 1]]
31 [1, 1, 1, 2] [[13, 1], [14, 1], [20, 1], [30, 15, 1]]
37 [1, 2, 2] [[30, 1], [5, 30, 1], [31, 14, 1]]
41 [1, 1, 3] [[22, 1], [33, 1], [26, 3, 27, 1]]
43 [5] [[13, 0, 11, 0, 0, 1]]
47 [1, 1, 3] [[8, 1], [18, 1], [29, 15, 21, 1]]
53 [5] [[41, 0, 40, 0, 0, 1]]
59 [1, 4] [[32, 1], [20, 51, 21, 27, 1]]
61 [5] [[13, 0, 46, 0, 0, 1]]
67 [2, 3] [[15, 6, 1], [48, 21, 61, 1]]
```

## Optional figure regeneration

The PDFs used by the LaTeX source are included. To redraw them, install ReportLab for your Python environment if needed. The reference run used ReportLab 5.1.3. From the repository root run

~~~sh
python -B -W error src/figures.py
~~~

[figures.py](src/figures.py) uses standard PDF fonts. It checks the vertex labels and both edge counts, writes [petersen.pdf](src/petersen.pdf) and [envelopes.pdf](src/envelopes.pdf), and exits with code 0 without printing any text. Rebuild the paper after regenerating the figures. The plotted curves use floating-point samples for illustration. None of the test scripts reads them.
