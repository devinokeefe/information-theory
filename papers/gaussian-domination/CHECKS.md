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

The examples test finite matrix identities and numerical inequalities.
They do not certify limits in the number of modes, copies or photon levels,
or the optimization over quantum memories. For the first four scripts, comparison tolerances
are absolute, with zero relative tolerance. Matrix equality tests apply to
individual entries. Positivity tests use the least Hermitian eigenvalue.

## Matrix measures and Gaussian realization

The first example uses two signal modes and one memory. The signal covariance
has a pure symplectic direction. At seven interior parameters the script
compares the inverse integrated kernel with the Schur complement of
\(W-ivJ/2\). Reversing the pencil sign changes an entry by more than \(0.1\)
even though the determinant would miss the error.

A positive mass at zero adds covariance slack without changing the profile.
For both choices of covariance, affine splitting onto grids of 5, 13 and 39
intervals preserves the two matrix moments and reflection. The grids omit
zero. The finest profile error on the probes must be less than a tenth of
the coarsest. For the original measure and all six grid measures the script
constructs a symplectic completion, checks the signal covariance and verifies
the Schur formula. The integrated log determinant is compared with the
difference of two entropies computed from symplectic eigenvalues.

Matrix tolerance is \(2\cdot10^{-10}\), with \(2\cdot10^{-11}\) for
positivity of the masses. Spectral factors of weight at most \(10^{-12}\)
are discarded in the realization. Here and in the thermal examples, a
180-point Gauss–Legendre rule on \([-1,1]\) uses \(v=\tanh(11z)\) to
resolve the integrable endpoint singularities. The entropy tolerance of
\(2\cdot10^{-7}\) allows for quadrature and the omitted tails.

```sh
python -B -W error checks/atomic_profiles.py
```

Expected output

```text
Both matrix moments, reflection and zero-atom padding passed.
7 Gaussian realizations passed the covariance, Schur and entropy checks.
The reversed pencil sign failed the matrix comparison as expected.
```

## Geometric midpoints and channel transfer

Two pairs of Gaussian extensions at 17 parameters give 34 matrix examples.
Balanced mixing with the other port discarded or retained gives the
arithmetic or harmonic mean. Eight iterations of the two means are compared
with the geometric midpoint from a positive square root. The script also
checks the defining matrix equation and the determinant identity.

Six channels test the block positivity, geometric mean order and log
determinant bound after transfer. They include passive and active mixing,
a noisy channel, a joint quantum and homodyne output, heterodyne detection
and a single measured quadrature. Matrix and inequality tolerance is
\(3\cdot10^{-10}\). The examples include a commutator of Frobenius norm
above \(0.01\), a strict log determinant gap above \(0.001\) and a violation
above \(0.001\) if the arithmetic mean replaces the geometric midpoint.

```sh
python -B -W error checks/midpoints.py
```

Expected output

```text
34 non-scalar midpoints passed the iteration and determinant checks.
102 quantum, hybrid and classical channel comparisons passed.
An arithmetic midpoint violated the log bound as expected.
```

## Thermal channels and heat

Six signal–memory covariances, including vacuum, a pure squeezed pair and
both correlation signs, are sent through six channels. The matrix transfer
rule is checked at seven points with tolerance \(3\cdot10^{-10}\).
The scalar entropy integral at \(u=(1+v)/2\) is compared with the
conditional entropy from the output covariance. For gain \(a>1\) and
environment occupation \(n\) the noise term is \((a-1)(n+1-u)\).
Replacing \(1-u\) by \(u\) gives an error above \(0.01\) nat in at least
one case.

```sh
python -B -W error checks/thermal_channels.py
```

Expected output

```text
36 thermal and heat cases passed both conditional entropy calculations.
A scalar amplifier with the attenuator sign failed as expected.
```

## Last output with the other modes retained

For \(m=2,3,6\) copies of a one-photon state and three values of \(v\),
bounded Weyl tests have zero mean and identity displacement response.
The common shift has variance \(t/m\) in each input and the independent
preheating has variance \(\delta\). The code compares the exact classical
Grams with the Hermite sum through degree 22, checks the higher-degree
contraction factor \([t/(m\delta+t)]^2\) for squared norms, and evaluates
the lifted Gram directly from the joint characteristic function. The Gram
bound fails by more than \(10^{-5}\) if all terms above degree one are
dropped. These calculations use no photon truncation.

A separate test builds the spectral measure from a density matrix and the
physical displacement generators. For a squeezed pair after pure loss, the
inverse information agrees with the Gaussian Schur complement to \(10^{-8}\)
at five points. For two one-photon inputs the script builds the heated
balanced output in a Fock basis and checks both matrix bounds with the
other output retained. The smallest tested slack exceeds \(10^{-5}\).
Tracing out that output violates the upper bound by more than \(0.01\)
in at least one eigenvalue.

The default tolerance is \(3\cdot10^{-10}\). The density matrices have
trace error below \(2\cdot10^{-9}\). Negative eigenvalues must exceed
\(-10^{-12}\) before clipping to zero. The spectral sums include an extra
zero-weight signal level for the action of the creation operator.
The inverse information matrices for 14 and 18 retained levels per mode
are compared to \(2\cdot10^{-7}\). Agreement of the two cutoffs is a
numerical stability check.

```sh
python -B -W error checks/last_output.py
```

Expected output

```text
9 bounded Weyl tests passed the Hermite and lifted Gram comparisons.
The direct spectral profile matched a Gaussian Schur complement.
Two Fock cutoffs passed the inverse information bounds at 3 parameters.
Dropping higher degrees or discarding the other output failed as expected.
```

## Squashing channels at unbounded energy

The script compares the column rank of the environmental gain with the rank condition for the noise. For each full-column example it checks both corrected outputs of the tap, the displacement residual with a deliberately incorrect gain, the covariance majorant and the entropy estimate at three finite settings. The high-energy limit and the bound for arbitrary inputs use the proof.

```sh
python -B -W error checks/taps.py
```

Expected output

```text
Rank agreement on 12 full-column and 8 deficient environment gains.
72 tap tests passed, including displacement cancellation and its negative control.
36 residual covariance and entropy bounds passed.
```

## Weighted rational compression

All matrix comparisons use absolute
tolerance \(3\cdot10^{-10}\) with zero relative tolerance. The spectral
tests use \(10^{-10}\) to separate eigenvalue blocks and zero, and
\(10^{-12}\) to threshold singular values of the mass matrices.

### A noncommuting example

One signal mode gives \(d=2\) and \(L=-iJ_1\). The ten masses come in
conjugate pairs. Factoring each as \(C_j^\dagger C_j\) gives an ordinary
Euclidean representation with constant vectors \(C=\operatorname{col}(C_j)\)
and diagonal multiplication \(X\). QR orthogonalization of the weighted
columns \(X^kP(X)^{-1}C\), \(0\le k\le4\), gives the compressed \(T,E\).
The example uses \(\ln(1/\varepsilon)=1\).

The checks cover both moments, spectral reflection and the two relative
information bounds at 23 points, including \(v=\pm(1-2^{-12})\).
All four interpolation nodes give equality. Replacing the rational space
by polynomials of the same degree makes the Frobenius error exceed
\(10^{-6}\) at the largest node. A second check passes the two profiles
through heterodyne detection, a real \(9\times2\) gain and independent
standard noise. The log determinant increase is at most \(2\ell(v)\),
using the two input coordinates. Five positive atoms of rank one each
use one signal and four memory modes.

### Why positive atom ranks matter

For \(n=1\) take mass \(I\) at zero and \((I\pm L)/2\) at \(\pm1\).
The total mass is \(2I\). Splitting the zero mass equally between
\(\pm\delta\), \(0<\delta<1\), preserves both moments but adds two
positive rank dimensions. That would use three modes in all, over
the budget of one signal and one memory.

In coordinates adapted to the constants, the perturbation from the
proof takes the form
\[
 E=\sqrt2\binom{I}{0},\qquad
 T_\tau=K_\tau\otimes L,\qquad
 K_\tau=\tfrac12\begin{pmatrix}1&\tau-1\\ \tau-1&1-3\tau\end{pmatrix}.
\]
At zero this gives the stated masses. At one it gives the direct sum
\(L/2\oplus iJ_1\). The determinant of \(K_\tau\) is
\(-\tau(1+\tau)/4\) and the trace is \(1-3\tau/2\).
For \(0<\tau<1\) both eigenvectors have nonzero first component.
The eigenvalues have opposite signs and agree in magnitude exactly at
\(\tau=2/3\). Hence the two positive ranks are \(1,1\) except at
\(2/3\), where a single atom has rank two. At \(\tau=1\) the eigenvalue
\(1\) contributes zero mass and only the positive atom at \(1/2\)
remains. The tests include \(\tau=2^{-20}\) and \(1-2^{-12}\).

The script also checks the interpolation segment toward the endpoint
measure. At segment fraction \(u\) the masses are \((1-u)I\) at zero
and \(((1+u)I\pm L)/2\) at \(\pm1\). In the normalized constant and
linear basis the compression again has the form \(K\otimes L\), with
\[
 K=\begin{pmatrix}
 1/2&-\sqrt{1+2u}/2\\
 -\sqrt{1+2u}/2&(1/4-u)/(1/2+u)
 \end{pmatrix}.
\]
Indeed the linear vectors are \(-(xI-L/2)L/\sqrt{1/2+u}\).
Here \(\det K=-u(2+u)/(1+2u)\) and \(\operatorname{Tr}K=(1-u)/(1+2u)\).
There are exactly two positive rank-one atoms for \(0<u<1\).
At \(u=1\) they coincide at \(1\) with rank two. Separately the
positive endpoint mass \(((1+\lambda)I+L)/2\) has rank one at
\(\lambda=0\) and rank two for every \(\lambda>0\), tested at \(2^{-30}\).

These examples check matrix identities and the mode count. Choosing a
sufficiently small perturbation after the entropy interpolation and
restoring the entropy by attenuation use the continuity arguments in
the proof.

```sh
python -B -W error checks/weighted_compression.py
```

Expected output

```text
23 matrix and output bounds and four interpolation nodes passed.
Five positive rank-one atoms use one signal and four memory modes.
Omitting the rational denominator broke interpolation as expected.
Zero removal, a repeated positive eigenvalue and endpoint ranks passed.
Directly splitting the zero atom requires two memory modes, over budget.
```

## Bounds on the compression error

The numerical constants in the grid estimate are checked with exact fractions, using the analytic series bounds in the proof.

```sh
python -B -W error checks/constants.py
```

Expected output

```text
n=1   relative cost bounded by 421117/451980 < 15/16
n=2   relative cost bounded by 1037/1152 < 15/16
n=3   relative cost bounded by 671/864 < 15/16
n>=4   slope at least 216/133 > 3/2
Interior and tail cost bounds and final error budget passed.
```

## Sharp energy and memory cost

The script recovers the determinant polynomial by Fourier interpolation on a complex circle. It checks evenness in \(v\), degree, leading coefficient, the closed left half-plane condition and the negative sum of all roots with multiplicity. The product example has no real roots. Independent real probes compare the determinant ratio with the Schur complement. Replacing the signal projection by the full identity gives a discrepancy above \(10^{-5}\) in each example with memory.

For \(s_j=\operatorname{arsinh}(j)\), \(-m\le j\le m\), phase bisection gives \(m\) interior poles and the parity selects one endpoint. Each positive frequency has a rank-one mass. The script reconstructs a covariance and checks the thermal mean, the two profile eigenvalues, the predicted polynomial and zero input conditional entropy. The product of the eigenvalues is \((1-v^2)/4\), whose log integrates to \(-4\) on \([-1,1]\).

Symplectic spectra give an independent check on both log-determinant formulas for the channel gap, including a noncommuting two-signal case. The script checks a pointwise minorant on \(|s|<6\) and the stated mode lower bound on all eight examples. Integration uses six 32-point Gauss–Legendre panels on \([-12,12]\) in \(s\), with absolute and relative tolerances of \(5\times10^{-8}\) for entropy and gap comparisons. These are finite floating-point checks. The uniform estimates and asymptotics rely on the proofs.

```sh
python -B -W error checks/mode_cost.py
```

Expected output

```text
Product and coupled covariances passed
Thermal node tests passed for m = 0 through 5
Wrong projection detected in all seven memory examples
```
