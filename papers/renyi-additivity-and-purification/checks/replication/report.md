# Numerical checks of three Rényi-information examples

The numerical searches used **2,704 L-BFGS-B starts** across four experiments. They tested the one-copy endpoint (96), one-copy signed flags (1,224), two-copy signed flags (81) and biased Bell mixtures (1,303). All returned successful optimizer status in the reference run. The count excludes scalar searches and direct matrix evaluations. A successful fit supplies a candidate value. Comparing two such values cannot establish a gap between global optima. All logarithms are natural.

[Theorem A.1](../../src/axial.tex) gives the analytic one-copy optimum for the biased Bell mixtures. [Section 6](../../src/half.tex) proves the one-copy bound for the dimension-18 endpoint. The numerical searches below are independent checks of these results. The signed-flag argument in [Section 5](../../src/twocopy.tex) proves existence for sufficiently large registers and leaves the sufficient size implicit.

## Reproduce

Run from the directory containing this report in a Python 3.12 virtual environment. The [reference output](expected.txt) uses Python 3.12.10, NumPy 2.4.6 and SciPy 1.18.1. The endpoint enclosure needs only the Python standard library.

~~~sh
python -m pip install numpy==2.4.6 scipy==1.18.1
python -B -X utf8 run_all.py
~~~

Run the enclosure alone with `python -B -X utf8 -S endpoint_exact.py`. Keep assertions enabled. The combined runner requests one thread per BLAS library before importing NumPy and SciPy. The scripts fix the random seeds. Optimizer termination flags, last digits and choices between local maxima can vary across platforms or library versions. The [reproduction guide](../../CHECKS.md) lists the commands for the other checks.

Selected values from the reference run are shown below.

| File | Check | Observed result |
|---|---|---|
| endpoint_exact.py | Midpoint of the enclosure for trial squared fidelity at $t=1/4$ minus $g_0^2$ | $+1.661798217391899662\times10^{-25}$ |
| endpoint_search.py | One-copy search | 96 starts, 0 status failures |
| interior.py | Smallest fixed-witness gain over $G^2$ | $+3.26257824752\times10^{-7}$ |
| finite_flags.py | One-copy searches | 1,224 starts, 0 status failures |
| finite_flags.py | Dense two-copy searches at $N=2$ | 81 starts, 0 status failures |
| biased.py | Smallest fitted information gap per copy | $+1.3131666049\times10^{-4}$ |
| shells.py | Largest final information-gap estimate per copy | $2.975532629\times10^{-5}$ |

## Biased binary Bell mixtures

For $p=(p_0,1-p_0)$ the nonzero support of $n$ copies is spanned by $|x,x\rangle$. The state on that support is $H\operatorname{diag}(p^{\otimes n})H^*$ with normalized Walsh matrix $H$. The reference rate from [Theorem 1.2](../../src/intro.tex) is

$$
R=\frac{\alpha\log2-(3\alpha-1)\log(p_0^\gamma+(1-p_0)^\gamma)}{1-\alpha},
\qquad \gamma=\frac{\alpha}{3\alpha-1}.
$$

**Direct searches.** For $p_0=.75$, the runs cover $n=1,\ldots,5$ at
$\alpha=.501,.51,.525,.55,.575,.60,.625,.65,.66,.666$.
Additional cases use $p_0=.55,.90,.99$, $\alpha=.525,.60,.66$ and $n=1,2,3$. There were 77 instances and 1,303 starts with no optimizer status failures. Each laboratory has its own complex $2^n\times2^n$ factor $X$, with density $(XX^*)^{1/\beta}/\operatorname{Tr}(XX^*)^{1/\beta}$ and $\beta=(1-\alpha)/\alpha$. This allows joint, entangled and rank-deficient local tests. The solver uses L-BFGS-B on real and imaginary entries.

The main calculation uses the singular values of the support square root times the matrix with rows $X_i\otimes Y_i$, including trace normalization. An independent calculation takes the power trace after the Hadamard product of the two local matrix powers. Values and gradients were cross-checked at each instance. The maximum directional derivative discrepancy against finite differences was $1.99\times10^{-10}$.

Every best sampled value gave $-\log F_{\rm trial}/[n(1-\alpha)]>R$. The smallest gap was $3.7610909458\times10^{-4}$ for the main bias at $\alpha=.666$, and $1.3131666049\times10^{-4}$ across all cases at $p_0=.55,\alpha=.66$. At $p_0=.75,\alpha=.55$, the fitted gap fell from $0.04468317$ at one copy to $0.02891985$ at five. At $\alpha=.60$ the fitted gap stayed at $0.03174020$ through five copies.

**What the fits establish.** Each feasible $F_{\rm trial}$ gives $I_\alpha(\rho_p^{\otimes n})/n\le -\log F_{\rm trial}/[n(1-\alpha)]$. A positive fitted gap therefore cannot establish strictness of the true gap. Theorem 1.2 proves strict excess over the limiting rate at every finite length. This conclusion alone does not locate the first improvement over the product of one-copy optimizers.

**One copy.** For $p_0>p_1=1-p_0>0$ and $1/2<\alpha<2/3$, Theorem A.1 proves that the tracial pair is optimal exactly when

$$
(p_1/p_0)^\alpha\ge (2-3\alpha)/\alpha .
$$

Otherwise the theorem specifies the optimum by a unique scalar root. The 19 one-copy entries in the reference output agree with the theorem to the ten decimal places printed for `bestF`. At $\alpha=3/5$, for instance, the tracial pair is optimal at $p_0=.75$ and suboptimal at $p_0=.90$. The [rational checks](../axial_exact.py) verify the scalar bounds for these laws. The [matrix checks](../axial_matrix.py) evaluate the predicted optimizer and sample other inputs in double precision. Neither search determines unrestricted optima for $n>1$.

### Finite-binomial diagnostic for larger powers

This is a one-sided check on a restricted family. For $D=2^n$, split the Walsh rows into Hamming weights $k$ with sizes $M_k=\binom nk$. Randomly partition the computational columns into matching sizes. Both local densities are diagonal, giving each column in cell $k$ mass $\eta_k/M_k$, where the cell masses sum to one. Put $w_k=p_0^{n-k}(1-p_0)^k$.

The following details specify the finite estimate in **shells.py** so that its numerical meaning can be checked independently.

1. The trial Schatten matrix is $\operatorname{diag}\sqrt{p^{\otimes n}}\,H\operatorname{diag}(P^\beta)$, with $P$ the column probabilities. Keeping just matching row and column cells can only decrease the Schatten norm. This operation averages conjugate row and column signs assigned to the cells.
2. For an unnormalized $M\times M$ Walsh block $U$ with entries $\pm1$, $\operatorname{Tr}UU^*=M^2$. Distinct full rows are orthogonal, so sampling $M$ columns without replacement gives expected squared inner product $M(D-M)/(D-1)$. Thus $\mathbb E\operatorname{Tr}[(UU^*)^2]=M^3\mu$, where $\mu=1+(1-1/M)(D-M)/(D-1)$.
3. For squared singular values $x_i$, Hölder gives $\sum x_i^\alpha\ge(\sum x_i)^{2-\alpha}/(\sum x_i^2)^{1-\alpha}$. Averaging the right side and using convexity of the inverse power gives a lower estimate $M^{1+\alpha}\mu^{-(1-\alpha)}$ for the mean block trace power.
4. Including the block weights gives a lower estimate $D^{-\alpha}\sum_k c_k\eta_k^{2(1-\alpha)}$, where $c_k=w_k^\alpha M_k^{3\alpha-1}\mu_k^{-(1-\alpha)}$. Taking masses proportional to $c_k^{1/(2\alpha-1)}$ gives

$$
L_n=D^{-\alpha}\left(\sum_k c_k^{1/(2\alpha-1)}\right)^{2\alpha-1}.
$$

This estimates the mean from below, hence some partition reaches at least this value. An individual random draw need not do so. The script computes $\log L_n$ from these finite sums before comparing to the reference rate. It enumerates 11,826 block subsets for $n\le4$ to check the moment formula, and tests full matrices against their pinched and moment estimates for $n=3,5,8,10$ at orders $.51,.55,.60,.66$.

For the ten main orders and $p_0=.75$, the large-power check uses $n=60\cdot2^j$ for $j=0,\ldots,13$. Put $E_n=-\log L_n/(1-\alpha)-nR$. At $n=491{,}520$, the largest $E_n/n$ was $2.976\times10^{-5}$. The largest discrepancy of $(E_n-E_{n/2})/\log2$ from $\alpha/[2(1-\alpha)]$ was $7.95\times10^{-7}$ or less. These are double-precision finite sums. They test the approach and the logarithmic coefficient on the lower estimate for $F$. They do not provide a matching upper estimate on the full optimum, test all binary laws or settle the general higher-dimensional statement.

## Endpoint with local dimension 18

The endpoint uses **squared** fidelity. The script checks all 81 flag blocks, multiplicities and both partial traces of $Z$ and $Z^2$ in exact rational arithmetic. It obtains the tracial value $g_0=0.1111111114066666667$ to the digits shown.

For two copies, the script compresses each pair of blocks to products of their nonzero eigenvectors. Unnormalized integer columns give a rational matrix similar to the positive sandwich. Each connected component has size one or two. For a $2\times2$ component the trace of its square root is $\sqrt{\operatorname{Tr}M+2\sqrt{\det M}}$. Integer square roots bound every radical between rational endpoints. The enclosures at 75 fractional decimal places were nested inside the 45-place enclosures. The final squared-fidelity excess enclosures had width at most $2.007\times10^{-95}$. Values in the table are rounded.

| $t$ | Trial squared fidelity minus $g_0^2$ |
|---|---:|
| $0$ | $0$ exactly |
| $\pm 1/1000$ | $+1.134010775523\times10^{-29}$ |
| $1/100$ | $+1.132652615861\times10^{-27}$ |
| $1/10$ | $+9.965699244969\times10^{-26}$ |
| $1/4$ | $+1.661798217392\times10^{-25}$ |
| $1/2$ | $-6.200034511710\times10^{-24}$ |
| $1$ | $-1.677668174887\times10^{-22}$ |

The sign reverses at larger $t$. The enclosures establish the signs for these particular trials relative to the tracial benchmark. The analytic proof in [Section 6](../../src/half.tex) and the [alternative certificate](../endpoint.md) establish that this benchmark is the one-copy optimum.

**One-copy stress test.** Dephasing each flag is averaging over local flag phases. The target is invariant under those phases and root fidelity is concave in each local test, so this averaging cannot reduce the objective. The search allowed independent complex qubit blocks and independent flag weights on the two sides. The optimizer keeps positive amplitudes and stops $10^{-6}$ radians short of the coherence angle endpoints to avoid singular derivatives. The separate dense tests include singular states.

If $x,y$ are the vectors of square roots of diagonal probabilities, the contribution of the $L$-weighted terms to the loss is $(L/2)\sum_{(i,j)}(x_i-y_j)^2$. This avoids subtracting two terms of size $2L$. The 72 real coordinates include two redundant norm directions. The smallest remaining numerical loss curvature at the tracial point was about $0.00020202$ in the scaled coordinates.

All 96 starts ended within $10^{-9}$ of the tracial unnormalized root objective, with no detected improvement. The separate dense SVD test sampled 24 complex factor pairs, including inter-flag coherence. Their smallest squared-fidelity shortfall was $0.0032836898$. The search lacks the precision to resolve an improvement on the scale of the two-copy excess. The conclusion of strict supermultiplicativity relies on the analytic one-copy bound.

## Interior signed-flag examples

Take $\rho_+=u\Phi_++(1-u)\Phi_-$ and interchange the two weights for $\rho_-$. The state $\Omega_N$ of [Section 5](../../src/twocopy.tex) selects the sign $(-1)^{i\cdot j}$ using two uniform binary strings $i,j$, each with $N$ possible values. Write $G=2^{-2(1-\alpha)}(u^\alpha+(1-u)^\alpha)$ for the tracial one-copy value. The two-copy value $W(t)$ uses the parity trial $(I+tZ\otimes Z)/4$ in both laboratories, with $Z=\operatorname{diag}(1,-1)$ and tracial register factors.

The 17 orders were $.500001,.5001,.501,.505,.51,.525,.55,.575,.59,.60,.625,.64,.65,.66,.666,.6665,.666665$.

**Transition.** For diagonal local probabilities, replacing both by their arithmetic mean weakly increases each coordinate product. Thus a single bias $t$ suffices for the diagonal comparison. Expanding the corresponding two-dimensional trace power at $t=0$ gives the local transition candidate

$$
2\beta\,\frac{u^\alpha-(1-u)^\alpha}{u^\alpha+(1-u)^\alpha}=2u-1,
\qquad u>1/2.
$$

Bisection for this candidate and the witness calculations were repeated with 50 and 78 decimal digits. A separate diagonal scan tested 65 values from $1/2$ to the candidate and 4,155 biases per $(\alpha,u)$ pair, for 4,591,275 comparisons in all. The largest improvement on the tested grid was $2.22\times10^{-16}$. At small nonzero bias the high-precision checks gave opposite signs on the two sides of the transition. The scan cannot rule out an earlier global transition. [Lemma 5.1](../../src/twocopy.tex) obtains a transition by maximizing over the full interval of diagonal biases and does not require this numerical identification. Theorem A.1 treats arbitrary qubit densities for an unflagged mixture, a different optimization.

**Pair witness.** At $t=.95$, all 17 explicit two-copy values $W$ exceeded $G^2$, the smallest gain being $3.26257824752\times10^{-7}$ at $\alpha=.500001$. The calculation groups Bell labels into $00,11$ and $01,10$ pairs. An independent SVD on the four-dimensional support agreed for all four sign choices. For example, at $\alpha=.60$ the candidate was $u=0.92514387602$, $G=0.66941127580$ and the gain was $0.014414538889$. The fitted single-parameter pair bias there was about $0.9808493$.

**Finite flags.** At orders $.501,.505,.51,.525,.55,.60,.64,.66,.666$, the search used $N=1,2,4,8,16,32$. $N=1$ is a control. All sizes used independent complex flag blocks and arbitrary local flag weights. At $N=2,4$ the additional dense searches allow coherences across flags. Independent full-space checks test marginal normalization and direct objective values, including the full two-copy witness at $N=2$. The optimizer uses the same complex factor representation as the biased tests, with the trace taken across all flag blocks. A relative $10^{-14}$ eigenvalue floor is applied only in the derivative. No optimizer status failures occurred over 1,224 starts. The maximum directional derivative discrepancy was $4.51\times10^{-10}$.

Let $b$ be the larger of $G$ and the best one-copy value found at that $N$. The notation `g_alpha` in the output denotes the maximum $F_\alpha(\Omega_N)$ in [Section 5](../../src/twocopy.tex).

| $\alpha$ | $N$ | $b-G$ | $W(.95)-b^2$ |
|---:|---:|---:|---:|
| .501 | 2 | $2.72369\times10^{-4}$ | $-6.07234\times10^{-5}$ |
| .501 | 4 | $1.20382\times10^{-4}$ | $+1.54212\times10^{-4}$ |
| .501 | 32 | $5.46229\times10^{-6}$ | $+3.16697\times10^{-4}$ |
| .51 | 2 | $1.42588\times10^{-3}$ | $+1.06930\times10^{-3}$ |
| .51 | 4 | $3.81798\times10^{-4}$ | $+2.54288\times10^{-3}$ |
| .666 | 32 | below $10^{-14}$ | $+2.69365\times10^{-4}$ |

At $N=32$, all nine fitted comparisons were positive, with smallest margin $2.69365088\times10^{-4}$. For exact feasible inputs, $b\le F_\alpha(\Omega_N)$ and hence

$$
W(.95)-F_\alpha(\Omega_N)^2\le W(.95)-b^2.
$$

A positive right side leaves the sign on the left unresolved. A rigorously negative right side would rule out this specific witness at that size. The fitted comparisons use floating-point arithmetic.

**Joint two-copy search.** At $N=2$ an additional test gave each laboratory its own complex $16\times16$ factor covering both flags and both qubits. It used the direct SVD objective, eight generic starts and one start at the fixed witness for each of the nine orders. All 81 starts returned successful optimizer status. The largest directional derivative discrepancy was $1.08\times10^{-10}$ or less.

**Why the witness matters at $N=2$, $\alpha=.501$.** The fixed trial beat $G^2$ but fell short of $b^2$ by about $6.07234\times10^{-5}$. The dense two-copy search improved the fixed trial by $7.80759\times10^{-5}$, putting the fitted two-copy value about $1.73525\times10^{-5}$ above $b^2$. This was the smallest positive fitted difference among the nine orders. The change of sign concerns the sampled witnesses. These searches determine neither the sign of the true optimal gap at $N=2$ nor a sufficient register size.
