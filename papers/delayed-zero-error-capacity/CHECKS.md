# Reproducing the finite checks

Run from the repository root with normal assertions enabled. The reference environment was CPython 3.12.10 with NumPy 2.4.6. Only `path_checks.py` and `replication/stress.py` require NumPy. All scripts run offline. Every command below should exit with status zero. The exact tests are deterministic. Only the last set uses floating-point tolerances.

## Matrix layout

- [helper.json](checks/helper.json) is an object with a `layout` description and a `W` array of size $15\times6$. Each entry is a string representing a rational number. With indices starting at zero, rows $3i,3i+1,3i+2$ are the rows of $W_{i+1}$ in the paper. Read the three entries in column $j$ as $a,b,c$. Put the block $\left(\begin{smallmatrix}a&b\\b&c\end{smallmatrix}\right)$ at rows and columns $2i,2i+1$ of a $10\times10$ zero matrix. Repeat for all five flags. Flatten in row-major order to obtain column $j$ of the isometry into the receiver and environment, in that order.
- [D6.json](checks/replication/D6.json) is the same matrix as a bare array. [D15.json](checks/replication/D15.json) is the full $45\times15$ rational matrix for the second example. Use the same layout with 15 flags and a $30\times30$ matrix per column. The $3\times15$ modular block at seven is $r_i\otimes I_3$ before normalization, where $r_i$ is a row.
- The 60 generators of the larger graph have rank **59 modulo 241**. Only the rank-one tests from that image are needed there. The rank is 60 modulo 7, which proves rank 60 over the rationals and justifies lifting the full orthogonal complement at that prime. Section 7.3 and the independent calculation use these two primes for different purposes.

## 1. Projection, resonance and partial fractions

The program checks two- and three-role contractions, the signs in the three prime profiles and a projection identity for the channel realization. It exhausts all squarefree partial-fraction moments for $1\le n\le13$ and tests the scalar compression on selected grids. It does not compute the obstruction polynomial.

```sh
python -B checks/checks.py
```

Expected output

```text
PASS  Projection sum-of-squares identity, 32 signed coordinate pairs
PASS  8 two- and three-role matrix-product examples
PASS  All partial-fraction moments and integer shift factorizations, n = 1 through 13
PASS  504 weighted compressions of nonempty products of lattice tests
These finite examples do not replace the dimension-independent proofs.
```

## 2. Path matrices

NumPy holds arrays of exact fractions. The path tests take $m=2$ and $k=2,3,4$, checking valuations, intertwiner lifts and the transpose convention.

```sh
python -B checks/path_checks.py
```

Expected output

```text
m=2, k=2 passed
m=2, k=3 passed
m=2, k=4 passed
1120 intertwiner lifts passed
```

## 3. The six-input channel

This reconstructs the two frames over the prime fields, checks both determinants and all 210 six-row minors, lifts the frames by six rational reflections, and compares the exact physical Kraus products with the data in [helper.json](checks/helper.json).

```sh
python -B checks/helper.py
```

Expected output

```text
PASS  Integral coefficient determinant 8, Gram determinant 18575
PASS  Reversal Gram matrix, all 210 Vandermonde minors
PASS  6 rational reflections
PASS  Exact 100 by 6 symmetric isometry, both reductions, graph rank 20
PASS  Coefficients match helper.json
```

## 4. An alternative fifteen-input channel

This reconstructs the second matrix by rational reflections and checks both specializations. It also compares the smaller raw array with the six-input channel data.

```sh
python -B checks/frame15.py
```

Expected output

```text
PASS  18 rational reflections
PASS  Exact D15 frame, Gram identity and both reductions
PASS  D6 and D15 match the independent input arrays
```

## 5. Independent algebraic replication

The [replication report](checks/replication/report.md) explains the separate implementation. It takes only the rational matrices as input. Integer and finite-field calculations check both isometries, all matrix units, graph and kernel ranks, coefficient-span certificates, and Bell contractions. The digests are for canonical JSON, independent of file formatting.

```sh
python -B checks/replication/exact.py
```

Expected output

```text
D=6 f=5 canonical SHA-256 d45c0808524ceebf40a878cf7efdbab5f04129cbc33c9e8fc5c9109955424962
  V*V=I, equal marginals on 36 matrix units, graph dimension 20
  p=241  generator rank 20, 10 subsets of 3, minimum row rank 6/6
  p=7    generator rank 20, coefficient equations 70x36, nullity 1, both coefficient ranks 6, 220 zero coefficients
  T-perp dimension 16 (6 symmetric, 10 skew), rank mod 7 = 16
  Bell   320 exact zero contractions, identity factor 1, matrix units checked at logical sizes 1,2,3,5
D=15 f=15 canonical SHA-256 a2dd5b88446ff24792bea56236a984a99c7cc0b179803d42bf41a399917383e0
  V*V=I, equal marginals on 225 matrix units, graph dimension 60
  p=241  generator rank 59, 6435 subsets of 8, minimum row rank 15/15
  p=7    generator rank 60, coefficient equations 120x45, nullity 5, both coefficient ranks 15, 1740 zero coefficients
  T-perp dimension 165 (75 symmetric, 90 skew), rank mod 7 = 165
  Bell   9900 exact zero contractions, identity factor 1, matrix units checked at logical sizes 1,2,3,5
PASS  All exact checks completed.
```

## 6. One explicit main channel at delay one

The [matrix interface](checks/h1.md) gives the exact nonzero entries of all 676 rational Kraus maps without allocating dense matrices. The checks cover the full Kraus products, mixing of the pairs, the Bell code and every compression of the indicated lattice bases. They also check the integer recurrence for 256 steps. Its unbounded growth is an induction in §7.6.

```sh
python -B checks/h1.py
```

Expected output

```text
Dimensions: T=20, Tperp=16, lift=84, G=26
Graph: 165 symmetric + 161 skew = 326, 12 zero pads
Kraus: 676 operators, 1504776 x 21, 62790 nonzero entries
Products: trace preserving, graph recovered, orthogonal after pair mixing
Bell: 1680 scalar compressions, code dimension 2
Lattice: 26 and 676 compressions, code dimensions 4 and 16
Iteration: 256 steps, first dimensions [4, 16, 80, 416, 2208, 11776]
```

## 7. A near miss for the six-input graph

The search found a real unit vector very close to a failure of transitivity. A reproducible example is $x_0=v/\|v\|_2$, with

$$
 v=(4869811440,6600216759,2790508655,-4825107595,910620362,-907878834)^\top .
$$

Solving the exact Gram equations for the projection of the rational matrix $x_0x_0^\top$ onto $T$ gives a Frobenius distance about $2.90388\times10^{-4}$. The script bounds its square $\delta$ by rational inequalities and checks orthogonality to all 20 generators. For the product vector $x_0^{\otimes n}$ on both sides, the squared projection onto $(T^\perp)^{\otimes n}$ is exactly $\delta^n$. It is already near $7.11\times10^{-15}$ at two uses. A floating-point search at $n\ge2$ cannot reliably exclude zero, especially if the computation subtracts nearly equal quantities. The proof for every power of $T^\perp$ rests on the **modulo-seven certificate and its exact lifting argument**. There is no numerical lower bound from these searches.

```sh
python -B checks/near_miss.py
```

Expected output

```text
PASS  residual orthogonal to all 20 graph generators over Q
PASS  8.43252900e-8 < dist(x0 x0^T,T)^2 < 8.43252902e-8
n=1  squared product residual 8.432529007E-8
n=2  squared product residual 7.110754545E-15
n=3  squared product residual 5.996164396E-22
```

## 8. Independent numerical stress tests

This script uses complex and real starts, including product controls, and evaluates the final overlaps directly. The observed minima are upper bounds on the true minima. The full sample output follows. A tiny-square warning is intentional. Rounding and the local minima can vary with the linear algebra library. The physical partner channel tested here is the simpler graph in the [independent report](checks/replication/report.md). The 21-input channel has its own exact checker above.

```sh
python -B checks/replication/stress.py
```

Expected output in the reference environment

```text
NumPy 2.4.6, PCG64 seed=20261215, tol=1e-10, alert=1e-12
D=6 f=5
  helper  s_min=3.783302316e-02  condition=23.053108  trace error=1.110e-16
  m=2     partner Kraus count=12, joint count=120, TP error=2.220e-16, Gram error=2.776e-17
          KL residual=3.469e-18, trace error=0.000e+00, min eigenvalue=2.247553e-03
  M_3     four basis recoveries, 12 complex combinations, max error=2.095e-15
  mixed   squared Bell overlap (absolute roundoff)=2.337e-17
  T       n=1  starts=48  sweeps=50  smallest norm=1.185297281e-01  square=1.404929644e-02
  T       n=2  starts=12  sweeps=40  smallest norm=1.404929644e-02  square=1.973827306e-04
  T       n=3  starts= 6  sweeps=30  smallest norm=1.665259288e-03  square=2.773088495e-06
  T-perp  n=1  starts=48  sweeps=50  smallest norm=2.903881714e-04  square=8.432529007e-08
  T-perp  n=2  starts=12  sweeps=40  smallest norm=8.432529007e-08  square=7.110754545e-15  tiny square
  T-perp  n=3  starts= 6  sweeps=30  smallest norm=2.448706665e-11  square=5.996164332e-22  tiny square
  P_2     n=1  starts=24  sweeps=40  smallest norm=2.903881714e-04  square=8.432529007e-08
  P_2     n=2  starts= 6  sweeps=30  smallest norm=8.432529007e-08  square=7.110754545e-15  tiny square
D=15 f=15
  helper  s_min=5.666848761e-02  condition=14.065201  trace error=2.220e-16
  m=2     partner Kraus count=37, joint count=1110, TP error=6.661e-16, Gram error=1.388e-17
          KL residual=4.337e-19, trace error=0.000e+00, min eigenvalue=2.303074e-04
  M_3     four basis recoveries, 12 complex combinations, max error=2.701e-15
  mixed   squared Bell overlap (absolute roundoff)=1.344e-18
  T       n=1  starts=48  sweeps=50  smallest norm=3.346165932e-02  square=1.119682645e-03
  T       n=2  starts= 6  sweeps=30  smallest norm=1.119682645e-03  square=1.253689225e-06
  T-perp  n=1  starts=48  sweeps=50  smallest norm=9.618907925e-02  square=9.252338968e-03
  T-perp  n=2  starts= 6  sweeps=30  smallest norm=9.252338968e-03  square=8.560577637e-05
  P_2     n=1  starts=24  sweeps=40  smallest norm=9.618907925e-02  square=9.252338968e-03
PASS  All numerical controls completed. Search minima are upper bounds only.
```
