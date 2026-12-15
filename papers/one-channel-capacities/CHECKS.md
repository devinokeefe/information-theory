# Reproducing the finite checks

Run these commands from the directory containing [the paper](one-channel-capacities.pdf) and [the scripts](checks). Each of the sixteen command blocks includes the reference output. A leading `$` marks the shell prompt. A successful run exits with status zero. Run each command in a fresh process with assertions enabled.

The reference environment used **CPython 3.12.10** and **NumPy 2.4.6**. The seeded tests use NumPy’s default generator. The four commands marked `-I` need only the Python standard library. For the other commands, install NumPy in a Python environment with `python -m pip install numpy==2.4.6`. The scripts read no data files and need no network connection. The flag `-B` suppresses bytecode files, `-W error` treats warnings as failures and `-I` isolates the standard-library checks from user packages. Omit both `-O` and `-OO`.

**Scope.** Exhaustive counts cover the stated finite sets. Seeded matrix trials and small quantum systems check selected identities. The controls explicitly include cases outside the hypotheses. These tests give no dimension threshold for the alternating forms, no uniform bound over arbitrary inputs or blocklengths, and no estimate of a noncomputable capacity. The uniform and computability statements depend on the proofs and on the external inputs in §1.

## Scalar certificates and finite actions

[verify.py](checks/verify.py) runs [pencils.py](checks/pencils.py) on all 172 required ordered tests from §31, using integer determinants modulo seven. It skips the four prescribed exceptions. Labels 6 and 7 denote $c=-1$ and $\infty$. Each list records where the first scalar substitution fails and gives the determinant for the second substitution.

[observable.py](checks/observable.py) implements the 63 permutations and 38 colour bits of §36 and Appendix A. [witness.py](checks/witness.py) compares the counter program with direct evaluation through program 982. The test runs every local rule on a 5,376-vertex truncation and detects three deliberate corruptions. A separate accepting history has length 206 and omits duration packing, so it does not constitute a complete action.

~~~text
$ python -I -B -W error checks/verify.py
0: 64 tests, 0 prescribed exceptions
  Missed by (5,1): (first label, second label, determinant at (0,0))
  [(1, 1, 1), (2, 2, 6), (2, 4, 1), (3, 0, 5), (3, 4, 6), (5, 0, 1), (5, 3, 5), (7, 2, 4)]
1: 54 tests, 2 prescribed exceptions
  Missed by (5,1): (first label, second label, determinant at (0,0))
  [(0, 3, 2), (3, 0, 2), (3, 4, 4), (4, 3, 4)]
2: 54 tests, 2 prescribed exceptions
  Missed by (5,1): (first label, second label, determinant at (0,0))
  [(3, 7, 2), (7, 3, 2)]
All 172 required ordered tests passed.
Local rule uses 63 permutations and 38 colour bits.
Counter outputs match direct programs 1 through 982
All local checks pass at each of 5376 truncation vertices
Three corruptions detected and an isolated accepting history checked
~~~

[orbit_check.py](checks/orbit_check.py) folds two-slot parity rows at a repeated question for widths zero through four. It compares every assignment with the original predicate on two copies of the answer and checks malformed rows. On four points it tries every triple of permutations for one bit each of $x,y,z$, with two sign involutions. It imposes equality on $xy$, inequality on $xz$, and a unary restriction on $x$ after replacing a loop by a dummy question. It reuses one measurement for $x$ and evaluates traces with integers after doubling the projectors. The test starts with decoded constraints and omits the external machine-to-game algorithm.

~~~text
$ python -I -B -W error checks/orbit_check.py
loop assignments 9362 and malformed rows passed
odd dimension 2: 13824 actions, 15 with a passing point
odd dimension 1: 13824 actions, 8 with a passing point
~~~

## Rank formulas, finite actions and the derivative

[compile_check.py](checks/compile_check.py) checks the rank formulas in [§11](src/design.tex) and the penalties and offsets in [§13](src/compile.tex) using the standard library. For a matrix $S$ of all retained generators and the map $D$ taking each edge to $B_{v,P_vx}-\eta_{v,x}A_{v,x}$, direct elimination computes $\operatorname{rank} S-\operatorname{rank}(DS)$ over $\mathbb F_7$. The test expands the quadratic field in the basis $1,u$ with $u^2=-1$. It takes $a=4,6$ and $k=1,2$ independently. On one coincident triangle it checks all 64 settings of the six full-retention bits, four first-arm statuses and both values of the initial plane indicator on each of the other two arms, with a triangle probe. The 310 seeded masks on one to four positions include 179 where a bridge enters a successor carrying another probe. Extra controls isolate the gain from a bridge combined with a probe and check that adding an already retained bridge or probe leaves the rank unchanged.

The script averages the rank expressions with exact rational arithmetic on 126 source positions across seven requests, including repeated names. It checks conditional probe probabilities, the signed terms and the compiled deficit including the affine offset. A separate calculation holds the outer choices fixed and compares direct ranks under every subset of three activations for each of 34 schedules, counting a shared monomial line once. For one triangle the script checks every choice of four copy and three representative permutations on one to three points. A second exhaustive permutation check uses the identity, two generators, their inverses and the names for $GG$ and $HGG$. It compares the corrected and penalized scores on seeded local tables for all 14 sign strings at those lengths.

~~~text
$ python -I -B -W error checks/compile_check.py
GF(7) coincident triangle cases 1024
sampled direct ranks 155 over GF(7), 155 over GF(49), 179 forced overlaps
exact rank means 3402 terms, 126 pointwise compiled deficits, 1008 conditional laws
exact separate affinity 272 masks in 34 schedules
penalty test counts 280065 link corrections, 560900 name corrections, 14 sign strings
bridge transmission and two redundancy controls passed
~~~

[differential_check.py](checks/differential_check.py) uses NumPy to test the six nonzero modes of [§13](src/compile.tex), including both square-root choices and both Bell signs. A four-qutrit model of [§12](src/switch.tex) checks separate convexity, endpoint equality on Bell products and the full-retention entropy term with an untouched two-level system. For [§15](src/transfer.tex) it tests the weighted Schatten derivative in complex directions, the copied flags, and the unrestricted and environment-restricted Hölder inequalities. The numerical examples use two isometry families and their tensor product at $\theta=1/16,1/4,1/2$, including singular marginals. A separate diagonal example uses 260-digit decimal arithmetic at $\theta=256^{-40}$ with a tangent direction that changes rank. These finite models check identities and inequalities. They do not establish the calibration dimension, the uniform estimates over blocklengths or any capacity formula.

~~~text
$ python -B -W error checks/differential_check.py
prime Weyl mode checks 1176 Bell transports 1176 common lines 36
toy endpoint tests 8 Bell cases, 7 mixed and decomposed states, 162 retained comparisons, charge 0.005843
finite differences 576 within 2e-7, Holder checks 576 reference stationarity checks 9
decimal tangent at k=256 within 1e-30 times theta
~~~

## Stabilizer inputs and controls

For a pure stabilizer with label Lagrangian $L$ on $n$ pairs, let $S$ be the labels retained by the masks in [§9](src/stability.tex). The masked state is flat of rank $7^{4akn-\dim_7(L\cap S)}$. Put $D=\dim_7(L\cap S)-akn$. The benchmark is $R^n=7^{3akn}$. The entropy margin in nats and the moment gap for [§14](src/annulus.tex) are

$$
\mathbb E S_{\rm out}-n\log R=-(\log 7)\mathbb E D,
\qquad F^p-1=\mathbb E\big[7^{\theta D}-1\big],
\quad \theta=k^{-40},\quad p=2+2\theta .
$$

### Exact two-pair counts

[mask_check.py](checks/mask_check.py) uses two constructions which work for every nondegenerate local form. Let $h=a/2$, $q=7^k$ and let $r,s$ be the intersection dimensions of the two row masks and the two column masks over $\mathbb F_q$. For these two codes the reduced excess $d=D/k$ counts extension-field dimensions.

* **Same side.** For opposite signs of one arm, take a diagonal between the two $A$ slots and a separate diagonal between the two $B$ slots. The retained dimensions add, giving $d=4r+as-2a$.
* **Dense graph.** Mix the slots on a common arm by a two-by-two prime-field isometry of their diagonal sign form with all four entries nonzero. The $r$ shared row directions contribute $4r$ dimensions. Each of the other $2(h-r)$ directions must use the column intersection. Thus $d=-2(h-r)(2-s)$.

For a fixed allowed row half, the script counts its intersections with a second half disjoint from $Z$. After choosing the intersection, project the second half onto a complement containing $Z$. The graph map on the projected space must be injective on its intersection with $Z$ after taking the quotient by the chosen row intersection. The script checks the total by a Gaussian binomial count and the first moment by double-counting nonzero vectors. The column multiplicities for $s=0,1,2$ are $q^4,q(q+1)^2,1$.

The displayed magnitudes use 220-digit decimal arithmetic. The positive tail is the contribution to the gap from $d>0$. The signs are checked separately. At $k=1$ the moment is rational. For the three choices $k=a^4$, write $c_d$ for the exact counts, $M_j=\sum_d c_d d^j$ and $\tau=(\log 7)/k^{39}$. The integer tests $2\max|d|\le k^{39}$ and $k^{39}M_1+2M_2<0$ imply a strictly negative gap by $e^x-1\le x+x^2$ for $|x|\le1$, applied at $x=\tau d$. Indeed, the absolute Taylor tail from degree two is at most $(e-2)x^2$ and $\log 7<2$. At each of these three sizes the two gaps agree to the printed precision.

~~~text
$ python -I -B -W error checks/mask_check.py
a k | same side (entropy margin, positive tail, moment gap) | dense moment gap
4 1 | 1.30869378E+1 1.13426423E+0 1.60283070E-1 | -9.98608495E-1
4 256 | 3.98522399E+3 3.51045091E-1175 -1.86575289E-93 | -1.86575289E-93
6 1296 | 3.02627946E+4 2.75663764E-5597 -9.47783119E-121 | -9.47783119E-121
8 4096 | 1.27527168E+5 2.51933147E-17448 -4.08511978E-140 | -4.08511978E-140
~~~

The first data row deliberately takes $a=4,k=1$, outside $k=a^4$. Its same-side moment gap is positive even though the entropy margin is positive. This separates the two diagnostics. All matrix examples in the next two commands use this small parameter choice.

### Direct ranks and a form outside the hypotheses

[slot_check.py](checks/slot_check.py) enumerates 2,401 allowed row planes and 2,850 column planes over $\mathbb F_7$. It compares the counts above with direct constraint ranks in each intersection class for every two-slot isometry and both relative signs. It also tests eleven incidence patterns for $z=r\otimes v$ with $f=z^\top J=e\otimes t$ and $f(z)=0$. The graph of $I+zf$ and the Lagrangian $\{(x,x+bz):f(x)=0,\ b\in\mathbb F_7\}$ give the two rank-one gaps. It counts masks by the four conditions $r\in U$, $U\subseteq\ker e$, $v\in V$ and $V\subseteq\ker t$. It checks a representative of every attained class by direct rank.

**Excluded form.** Use the product of the symmetric hyperbolic row form and the standard alternating column form, each of size four. It is symplectic on the full 16-dimensional space. The column space using the first two columns has radical dimension eight. Extending the construction to general $a,k$ by taking the field trace of a symmetric hyperbolic row form times an alternating column form makes the radical the whole column half, of dimension $2ak$. This violates the $o(k)$ requirement in [Proposition 19.2(a)](src/inverse.tex). Take all rows on those two columns on $A$, and the first two rows on all columns on $B$. Each half retains dimension four for every mask. The script checks the two halves separately, covering all $2{,}401\cdot2{,}850$ combinations. The excess $D=4$ gives a negative entropy margin and a positive moment gap. A second control uses $W=r\otimes\mathbb F_7^4$ for the first row direction and $\{(x,x+w):x\in W^\perp,\ w\in W\}$. Every common invertible column change preserves this subspace, so one column plane suffices for the row histogram.

**Sampled constructions.** With seed 15031902 the script generates two forms passing the four local invertibility tests in §30. It constructs reciprocal graphs using a shared 12-dimensional summand and checks the congruence for each choice of target and relative sign. It reports 4,096 paired mask draws per case. A half-list rotation makes the two directions independent within one pair, and examples reuse draws across the list. At each indicated $n$, 96 further trials use the slot reflection $I-2\mathbf{1}\mathbf{1}^\top/n$. The low-dimensional rank calculation is compared with direct block matrices on eight draws at each of $n=2,4$. The samples test these constructions only.

~~~text
$ python -B -W error checks/slot_check.py
two slots, relative sign 1 isometries 16 dense 8
two slots, relative sign -1 isometries 12 dense 8
direct two-slot graph cases 252
same-side counts {-8: 4840416, -4: 1825152, 0: 176449, 4: 832, 8: 1}
rank-one patterns 11 incidence classes 91
largest moment gaps (transvection, quotient) -376/475 -2514/3325
excluded product form, rank 16 column radical 8
positive excess 4 on all 6842850 masks, moment gap 2400
quotient excess for that form by row mask {0: 2310, 2: 84, 4: 7}
sampled reciprocal graphs (sign, rank from identity, max excess, mean)
other arm 1 4 -2 -13913/2048
other arm -1 10 -4 -3899/512
same arm -1 8 -4 -15623/2048
sampled reflections, pairs and maximum excess [(2, 0), (4, -12), (8, -16), (16, -16), (32, -16), (64, -16), (128, -16), (256, -16)]
~~~

### Three pairs

[three_slot_check.py](checks/three_slot_check.py) enumerates scalar self-dual three-pair codes over $\mathbb F_7$ that have a nonzero one-sided kernel. For each displayed sign pattern, each side has eight isotropic lines. There are two choices on the residual one-dimensional quotients for every line pair. The script checks rank, isotropy and distinctness for all $8\cdot8\cdot2=128$ codes per sign pattern.

The support sizes count the nonzero slots of the two lines. For each side let $p_i$ be the intersection dimension and $s_i$ the codimension of the sum of the masks on the support. The one-sided line contributes $4p_i$ dimensions. On the quotient there are $2+s_i-p_i$ directions, since the three planes have total dimension six and the relation on the support has rank $4-s_i$. Thus the joint excess is

$$
4p_A+4p_B+(2+s_A-p_A)(2+s_B-p_B)-12 .
$$

The first mask can be fixed by symmetry. For the first two masks the intersection dimension specifies their orbit. On the row side this follows by writing the planes as graphs, translating the first graph to zero and reducing the difference by row and column changes. On the column side it follows by choosing bases adapted to the intersection. The script enumerates third masks and checks the displayed formula by direct rank for every code and every attained pair of dimension classes. The positive gap for support sizes $(2,2)$ agrees exactly with the two-pair control.

~~~text
$ python -B -W error checks/three_slot_check.py
signs | support sizes | codes | exact moment gap
+++ | 3 3 | 128 | -185811521968/185811889375
++- | 2 2 | 32 | 132000/823543
++- | 2 3 | 32 | -185528093104/185811889375
++- | 3 2 | 32 | -40293984/40353607
++- | 3 3 | 32 | -185811521968/185811889375
direct rank comparisons 5248
~~~

## Transport and terminal measurements

The transport, mixed-angle and readout scripts share the modular row reduction and basis operations in [field7.py](checks/field7.py). The graph and Fourier tests below also use floating-point arithmetic.

### Path and graph tests

[transport_check.py](checks/transport_check.py) checks the 35 possible dimension triples for the wire decomposition of [§23](src/adjacent.tex). It counts surviving doubled-line paths after the local restrictions of [§27](src/eliminate.tex) have been imposed. The four short paths end with excursions $\infty,0,1,\sigma_E$ in that order. The last two counts use the long path without and with the additional step to infinity.

With seed 261272 it checks [§26](src/transport.tex) on isotropic subspaces, including degenerate restrictions and one-sided kernels. The projection tests use the two prescribed nilpotent differences and both orientations. A separate control takes $C=\operatorname{diag}(2,1,\ldots,1)$ and $F_*=\operatorname{diag}(C,C^{-\top})$ at the centre. With $R=R_{c,\infty}$, the conjugate $R^{-1}F_*R$ has rank distance two from the identity and a symplectic defect of rank two. This illustrates why the exact symplectic graph in Corollary 27.2 is allowed to differ from the conjugate. The seven graph characters are checked numerically with absolute tolerance $3\cdot10^{-14}$ for the matrices and $10^{-13}$ for the overlap inequality.

~~~text
$ python -B -W error checks/transport_check.py
wire dimensions 35
surviving paths per site [1, 1, 7, 2, 2, 2]
orthogonal graph characters 7
special projection and perturbation trials 180
direct conjugates with nonzero symplectic defect 164
rank-two conjugation controls at infinity 90
isotropic direction trials 450
degenerate restricted graphs 227
nonzero pure-coordinate kernels 290
~~~

### A singular difference of angles

[mixed_check.py](checks/mixed_check.py) tests the polynomial used for the mixed excursion. In [§30](src/forms.tex) take the standard alternating matrix $\mathsf T$ with $\mathsf T^2=-I$, and put $\mathsf K=3\mathsf T,\ \mathsf S=0$. The four invertibility tests on $\mathsf K,I-B,B_1,B_1+4I$ pass. Yet $M_{c,0}-M_{c,\infty}$ has Schur complement $I-2\mathsf T\mathsf K=0$ and rank $\ell$ in dimension $2\ell$. These data illustrate the four local tests alone. They do not establish the further genericity requirements.

The polynomial $p(z)=3(z-1)^2-2(z-1)^3$ still gives $p(M_{c,\infty})=0$ and $p(M_{c,0})=I$. In size $\ell=2$ the script enumerates every nonsingular alternating $\mathsf T,\mathsf K$ and symmetric $\mathsf S$. It also tests two-site comparisons in sizes $2,4,6,8$ with seed 2702026. For $E=FM_B-M_AF$, it checks that the columns of $Fp(M_B)-p(M_A)F$ lie in the span of the columns of $E,M_AE,M_A^2E$. This gives the factor three in the rank estimate.

~~~text
$ python -B -W error checks/mixed_check.py
T standard, K = 3T, S = 0, ell = 2, 4, 6, 8
Four local tests pass. Angle difference has rank ell in size 2 ell.
angle pairs 36
triples 12348
passed four tests 7392
passed with singular difference 1050
mixed comparisons 512
comparisons with angle defect <= 3 80
~~~

### Boolean alignment and terminal readout

[readout_check.py](checks/readout_check.py) evaluates the Fourier rounding inequalities of [§28](src/refine.tex) on every map of two bits to two bits and on 270 further sampled maps of three to five bits. It enumerates all signed permutations on one to five sites. A shear demonstrates that control of good output rows alone can miss an input column. The script checks both transpose identities on perturbed invertible matrices.

An independent sampling calculation takes different site row spaces to be independent lines. With $b$ sampled rows per site each surviving line contributes rank one with probability $1-7^{-b}$. The script compares exact binomial tails at rational thresholds to the bound in the proof. This covers the indicated line model. The general adaptive estimate uses the argument of §28.

For [§29](src/readout.tex) the script forms the two complementary graph spaces on a small system. Equal signs give one singular value one and all others zero. Opposite signs give all singular values $1/7$. The absolute tolerances are $10^{-13}$ for matrix and singular-value checks and $10^{-12}$ for undoing a measurement by Fourier expansion. The random tests use seed 281291.

~~~text
$ python -B -W error checks/readout_check.py
Boolean maps 526 including all 256 two-bit maps, exact across all sizes 5
signed relative permutations 4282
shear with zero good-row rank and good-column rank one
good-column transpose trials 250
exact sampled-rank tails with rational thresholds 2850
complementary terminal graph pairs 4
joint branches and sign choices 4802
~~~

## Local forms and rank estimates

### Reduced blocks and doubled lines

[row_check.py](checks/row_check.py) provides a second implementation of the scalar matrices of [§31](src/pencils.tex). It tests all 112 ordered pencils with distinct labels on a $5\times5$ grid until a witness is found or the grid is exhausted. The determinant has degree at most four in each variable. With seed $133+\ell$ it also performs 24 modular pullback tests at each listed size, including sizes outside the asymptotic construction.

~~~text
$ python -B -W error checks/row_check.py
ordered pencils 112
pullbacks 2 24
pullbacks 4 24
pullbacks 8 24
pullbacks 12 24
~~~

[doubled_check.py](checks/doubled_check.py) uses the same scalar matrices. With $G$ the block matrix for labels zero and infinity and $C=A\otimes I_2$, it finds a nonsingular evaluation of $C^\top G+(I-C)^\top G C$ for each nonzero singular $2\times2$ matrix $A$ over $\mathbb F_7$. This is an optional diagnostic.

~~~text
$ python -B -W error checks/doubled_check.py
Verified 384 singular nonzero matrices.
~~~

### Congruences, radicals and perturbations

[form_check.py](checks/form_check.py) checks the negative-species basis change, the central formulas, projection products and pencil nullities, including both orientations of the prescribed exceptional pairs. The [§32](src/generic.tex) checks compare the dimensions of the centralizer and the spaces of solutions to the two signed congruence equations. They include all $7^4$ matrices of size two, including singular matrices, and 68 selected or sampled matrices of sizes four and six. Further trials compare primal and dual pairing defects, identify the projected radical of the four-coordinate form, and check the rank change at a fixed centre even when the original or changed graph is degenerate. The seed is 20261215.

~~~text
$ python -B -W error checks/form_check.py
negative species 32 central graph tests 224
angle and pencil comparisons 2876
nilpotent tests in both orientations 128
dual deficiency and projected radical pairs 1790
centralizer and congruence dimensions 2469
fixed-centre changes 150 involving a degenerate graph 45
~~~

[switching_check.py](checks/switching_check.py) tests the update factorization from [§33](src/switching.tex) with seed 20261215. It reports the one-parameter families satisfying the support and surjectivity conditions tested in the script. For each it tries every admissible parameter, checks no rank loss and finds at least two strict gains. It also checks the rank-one pencil nullity bound of [§34](src/planes.tex) for a fixed sampled alternating form and all 384 rank-one index maps. The [§35](src/assembly.tex) checks find transverse repairs of 192 sampled complementary pairs and bound the changes of both pencil ranks by the total subspace distance. They test distances at most $16g$, or $6g$ with a nondegenerate first half held fixed, where $g$ is the largest initial deficiency of the two restrictions and their cross pairing. These trials concern finite rank inequalities. They leave the stationary tail estimate and the uniform existence statement to the proof.

~~~text
$ python -B -W error checks/switching_check.py
h 2 admissible changes 681 families 111 rectangular 81
h 4 admissible changes 784 families 127 rectangular 0
rank-one pencils by cross deficiency {0: 318, 1: 60, 2: 6}
repair pairs 192 first half singular 28 pairs changed 75
~~~

### Additional four-coordinate diagnostic

[plane_check.py](checks/plane_check.py) enumerates projective coefficient matrices and prime-field two-planes by reduced row echelon bases. Starting from the four reduced blocks in §31 for labels zero and infinity, negate the second row of each block. Put $u=4h+2s$ and $v=4h-2s$ for the two scalar substitutions $h,s$. This gives the matrix

$$
D(u,v)=\begin{pmatrix}
-2&3&1&u\\
3&0&1&2\\
1&1&0&2\\
v&2&2&u+v
\end{pmatrix},\qquad u,v\in\mathbb F_7 .
$$

For a coefficient matrix $(c_{ij})$ the direct test uses the determinant of $\sum c_{ij}D_{ij}$ on the two-by-two blocks. The inverse test uses the blocks of $D^{-1}$ where it exists. For the listed coefficient choices, the resulting block combinations are singular at every applicable specialization. For each displayed outer matrix $M$ the script also compresses $M\otimes D$ by $U\otimes I_2$, where the rows of $U$ span a plane. It classifies the planes whose determinant vanishes at every scalar setting. In the output, “isotropic” means the plane has a fixed outer direction isotropic for $M$. A “secant” plane contains exactly two projective rank-one points under the identification with two-by-two matrices. These are scalar diagnostics. The manuscript handles the growing family of column spaces by the estimates in §§31–35.

~~~text
$ python -B -W error checks/plane_check.py
400 coefficient lines, 2850 planes, 49 scalar settings
direct exceptional coefficients [[[1, 0], [2, 1]], [[1, 2], [0, 1]]]
inverse exceptional coefficients [[[1, 0], [0, 4]]]
outer matrix [[1, 1], [1, 0]] isotropic 2 secant 12
outer matrix [[3, 1], [1, -1]] isotropic 2 secant 12
outer matrix [[4, 1], [1, -1]] isotropic 0 secant 16
~~~

## State calculations

[state_check.py](checks/state_check.py) constructs the symmetric isometry on all 49 Weyl labels in each of six modes of [§41](src/joint.tex). A pure input with a three-dimensional reference gives perfectly anticorrelated output bits. The script tests independence after discarding $Y$ and $Z_d$, and the product reference after averaging fresh Weyls on $Z_d$. For [§45](src/twoway.tex) it forms the retain-or-erase state, keeping both coherent labels. Alice has $1+49$ basis states and Bob has $2\cdot7$. The script diagonalizes the $700\times700$ Hermitian partial transpose on all of Bob’s space. It uses seed 417 and absolute tolerance $2\cdot10^{-11}$.

~~~text
$ python -B -W error checks/state_check.py
mode 1: marginals pass, 700 x 700 transpose norm 5.000000000
mode 2: marginals pass, 700 x 700 transpose norm 5.000000000
mode 3: marginals pass, 700 x 700 transpose norm 5.000000000
mode 4: marginals pass, 700 x 700 transpose norm 5.000000000
mode 5: marginals pass, 700 x 700 transpose norm 5.000000000
mode 6: marginals pass, 700 x 700 transpose norm 5.000000000
~~~

