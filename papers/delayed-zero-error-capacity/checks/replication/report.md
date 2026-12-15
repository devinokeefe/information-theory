# Independent replication of the block-isometry helper

Both rational witnesses passed the exact checks. The one caveat about
specialization is that the 60 generators for $D=15$ have rank **59 modulo
241**. The smaller image still contains the necessary rank-one tests. The rank
calculation modulo 7 gives the full dimension over the rationals.

This replication used the two rational arrays and the stated construction.
[Run instructions](README.md), [exact output](expected-exact.txt) and
[numerical output](example-stress.txt) accompany the code.

## Exact results

| Quantity | $D=6$, $f=5$ | $D=15$, $f=15$ |
|---|---|---|
| Size of $W$ | 15 × 6 | 45 × 15 |
| Output dimensions | 10 × 10 | 30 × 30 |
| Input matrix units with equal marginals | 36/36 | 225/225 |
| $\dim T$ over $\mathbb Q$ and modulo 7 | 20 | 60 |
| $\dim T^\perp$ over $\mathbb Q$ and modulo 7 | 16 | 165 |
| Symmetric and skew dimensions of $T^\perp$ | 6 and 10 | 75 and 90 |
| Rank of the generator image modulo 241 | 20 | 59 |
| Subsets checked modulo 241 | 10 of size 3 | 6,435 of size 8 |
| Least stacked row rank on those subsets | 6 | 15 |
| Polynomial equations modulo 7 | 70 × 36 | 120 × 45 |
| Nullity of that system | 1 | 5 |
| Vanishing coefficients checked modulo 7 | 220 | 1,740 |
| Vanishing rational Bell contractions | 320 | 9,900 |

The exact script uses integer and prime-field arithmetic throughout. It clears
one denominator $L$ per array and checks that $L$ is coprime to 7 and 241.
With $Z=LW$, it constructs the amplitudes of $LV$ and verifies
the Gram matrix $L^2 I$. Swap symmetry and partial traces on all matrix units
give equal channels to the two outputs. Kraus products between distinct blocks
vanish. The remaining $4f$ products are closed under transpose and their
diagonal sum is $L^2 I$. Rank $4f$ modulo 7 therefore proves the asserted
dimension in characteristic zero.

For the bilinear pairing $\langle A,H\rangle_b=\sum_{rs} A_{rs}H_{rs}$, the
script solves the symmetric and skew parts of the kernel separately by integer
elimination. It checks that the resulting traceless matrices remain independent
modulo 7 and checks every contraction against every original product over the
integers. Their count proves they form a basis on both sides of this reduction.

## Rank-one certificates

The rank-one tests use ordinary transpose. A family of
rank-one tests $uv^t$ is transitive if every nonzero pair $x,y$ has a test with
$(x^tu)(v^ty)\ne0$.

**For the helper graph modulo 241**, the third row in every triple vanishes.
Writing the remaining rows as $a^t,b^t$, the four products in that block are
$aa^t+bb^t,ab^t,ba^t,bb^t$. Thus all four rank-one products of the two
vectors belong to the image. For a pair to annul every test, at each block
either $x$ or $y$ must annihilate both rows. One vector would then annihilate
at least $\lceil f/2\rceil$ pairs. Every such stack has rank $D$, including
after extension of scalars. This forces that vector to vanish.

**For the orthogonal complement modulo 7**, write $a_i,b_i,c_i$ for rows of
the $i$-th triple. Solve the coefficient equations

$$
(b_i-t a_i)X(t)=0,\qquad (c_i-t b_i)X(t)=0
$$

for vector polynomials of degree at most $e$, taking $e=5$ for $D=6$ and
$e=2$ for $D=15$. For a basis $X_0,\ldots,X_{k-1}$ of this solution space,
set

$$
u(t)=\sum_{j=0}^{k-1}t^{j(e+1)}X_j(t),\qquad
v(t)=t^{D-1}u(-1/t).
$$

Here $k(e+1)=D$. The coefficient matrices of $u$ and $v$ both have rank
$D$. Every local amplitude for $u(t)$ is a scalar times
$(1,t)^\top(1,t)$. For $t\ne0$ the corresponding direction for $v(t)$ is
$(t,-1)^\top$, orthogonal to $(1,t)^\top$. The script independently checks
every coefficient of $u(t)^\top H v(t)$ for each
graph generator $H$, including the constant term. They all vanish. The
coefficient matrices of the outer product span dimension $2D-1$.

Over the algebraic closure, if $x,y$ are nonzero then $x^tu(t)$ and
$v(t)^ty$ are nonzero polynomials by the ranks just checked. Their product
can vanish at only finitely many points. Thus some rank-one test
$u(t)v(t)^t\in T^\perp$ detects the pair. Evaluating only at the seven base
field elements would be insufficient for this argument.

## From these certificates to every tensor length

Suppose $U$ contains a transitive family of rank-one tests and $R$ is
transitive. For nonzero vectors in a tensor product, choose a nonzero slice
of each along the second factor. One test $uv^t$ in $U$ detects those two
slices. Contracting the first factors by $u^t$ and $v^t$ therefore leaves
two nonzero vectors. An element of $R$ detects them, giving a test in
$U\otimes R$. Induction applies separately to the two specialized spaces.

To lift, fix **any** positive tensor length. Use the original integer
generators for $T$ at 241 and the verified integer kernel basis for $T^\perp$
at 7. If the corresponding bilinear equations had a nonzero complex pair,
normalize one coordinate of each vector to 1. The resulting polynomial system
over $\mathbb Q$ has an algebraic solution by the Nullstellensatz. In a
number field containing its coordinates, take a prime above the relevant
rational prime. Divide each vector by a coordinate of minimum valuation so
that it is integral there and some coordinate is a unit. Reduction preserves
both nonzero vectors and all the homogeneous equations. This contradicts
transitivity over the residue field's algebraic closure. The argument needs
only the image of the chosen generators at that prime. It works when the
dimension drops at 241.

This proves tensor transitivity for each space separately. The two arguments
use different primes, so they imply no transitivity statement about the mixed
product $T^\perp\otimes T$.

## Capacities and Bell compression

The helper's two marginal channels coincide on every input, hence also for
every tensor power. The environment can run the receiver's decoder, ruling
out private communication. Reliable quantum transmission would give two
arbitrarily accurate copies by decoding each output, contradicting
no-cloning. These conclusions concern ordinary unassisted $P$ and $Q$.

Perfect classical distinguishability of two pure inputs would give
$x^*H y=0$ for every Kraus product at that length, by orthogonality of the
two output supports. Complex conjugation of the first vector converts this
to the bilinear test. Mixed inputs cannot improve it, since one can choose a
pure component of each. The helper thus has zero classical zero-error
capacity. The same holds for the partner
$P_m=\mathbb C I_{mD}+M_m\otimes T^\perp$. Its powers contain
$M_{m^n}\otimes (T^\perp)^{\otimes n}$ after grouping the factors, which is
transitive by the slice argument.

For a direct channel realization, take a real Frobenius-orthonormal basis
$R_1,\ldots,R_r$ for the traceless summand of $P_m$ and choose $q$ with
$q(q-1)/2\ge r$. Start from a block identity, put each
$R_j/(2\sqrt{2r})$ in a distinct strictly upper block and its transpose in
the reflected block, then divide by $q$. The perturbation before division
has Frobenius norm $1/2$, so the result is positive definite. Its diagonal
blocks sum to $I$, and its blocks span $P_m$. Factoring this Gram matrix
gives trace-preserving Kraus operators with the specified graph.

Let $Jz=z\otimes D^{-1/2}\sum_r |r,r\rangle$. Direct expansion gives

$$
J^*(B\otimes A\otimes H)J
= B\,\frac{\sum_{rs}A_{rs}H_{rs}}{D}.
$$

All terms with $A\in T^\perp$ and $H\in T$ vanish. In $P_m\otimes T$ the
remaining terms compress to scalar multiples of $I_m$. This is the
Knill–Laflamme condition for perfect transmission of $m$ levels in one joint
use. For any operator system $S\subseteq M_d$, the compression of
$(S\otimes M_D+M_d\otimes T^\perp)\otimes T$ lies in $S$. Taking
$A=H=I_D$ recovers every $B\in S$, proving equality. The exact script also
checks the matrix-unit placement of $J$ at logical sizes 1, 2, 3 and 5.

## Numerical stress tests and warnings

The numerical script reconstructs the arrays in double precision. The
smallest singular values of the unscaled, nonzero helper product arrays
were $0.0378330$ and $0.0566685$. For $m=2$ the partner channels had 12 and
37 Kraus operators. The script compressed all pairs of the 120 and 1,110
joint errors. The largest entrywise deviations from the scalar condition
were $3.47\times10^{-18}$ and $4.34\times10^{-19}$. The least eigenvalues
of the scalar error matrices were $0.00224755$ and $0.000230307$.
Four Hermitian generators of a noncommutative system in $M_3$ and 12 random
complex combinations per witness gave maximum compression error
$2.71\times10^{-15}$ or less.

For a real Frobenius-orthonormal basis $\mathcal B$ of a tested space $U$, the search
minimized the norm of $(x^t B y)_{B\in\mathcal B^{\otimes n}}$ over unit
vectors $x,y$. It alternated smallest-eigenvector updates with real and
complex starts. For $T,T^\perp$ it refined one-use candidates by tangent
least squares with backtracking. Higher powers included a tensor product of
the best one-use candidate. The partner also used candidates from $T^\perp$
with distinct logical labels on each side. Full counts of starts and sweeps
appear in the numerical transcript.

| Space | $D$ | One use | Two uses | Three uses |
|---|---|---|---|---|
| $T$ | 6 | 0.118530 | 0.0140493 | 0.00166526 |
| $T^\perp$ | 6 | 0.000290388 | $8.433\times10^{-8}$ | $2.449\times10^{-11}$ |
| $P_2$ | 6 | 0.000290388 | $8.433\times10^{-8}$ | untested |
| $T$ | 15 | 0.0334617 | 0.00111968 | untested |
| $T^\perp$ | 15 | 0.0961891 | 0.00925234 | untested |
| $P_2$ | 15 | 0.0961891 | untested | untested |

These are upper bounds on minima. The seed was 20261215 with PCG64. The
absolute consistency tolerance was $10^{-10}$. The one-use correction stops
at step norm below $10^{-13}$, a failed backtracking step or 30 iterations.
The first exploratory run flagged the two-use $D=6$ orthogonal complement
at a squared overlap below $10^{-12}$. Recomputing the final projected
coefficients directly before squaring gave about $7.11\times10^{-15}$ at
two uses and $6.00\times10^{-22}$ at three. The two-use partner reached
the same warning region. Squared overlaps that small are unreliable when
read from a subtractive eigenvalue calculation. The script preserves the
warnings and reports direct norms. The known mixed-product Bell zero gave
an absolute squared-overlap roundoff of at most $2.34\times10^{-17}$.
No exact identity failed. Only the algebraic argument above establishes
the statements for every tensor length.
