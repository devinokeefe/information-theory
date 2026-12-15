# Reproducing the checks

Run from this directory with Python 3.12 and NumPy. The reference run used CPython 3.12.10 and NumPy 2.4.6. The scripts set common BLAS thread counts to one and require normal Python assertions. They exit with code 0 on success. Integer identities should agree across platforms. Last digits of floating-point diagnostics can depend on the linear algebra library.

~~~sh
python -B -W error checks/check_two_uses.py
python -B -W error checks/check_fixed.py
python -B -W error checks/check_qubits.py
~~~

The complete reference outputs are [two_uses.txt](checks/two_uses.txt), [fixed.txt](checks/fixed.txt) and [qubits.txt](checks/qubits.txt). These are finite tests of the constructions and inequalities. None of the scripts optimizes over all block lengths, computes the entire capacity region, or simulates a vanishing-error code.

The 15 December 2026 rerun of this revision used the commands above with CPython 3.12.10 and NumPy 2.4.6. All three scripts exited with code 0, wrote nothing to standard error and matched the reference outputs byte for byte. The [Neon review](README.md#how-this-work-was-produced) covered an earlier version.

## Finite comparisons at a specified angle

The [two-use check](checks/check_two_uses.py) imports the other two scripts and evaluates the explicit examples at $\theta=\arctan(1/8)$. It uses Python fractions to check the rational inequalities following the analytic logarithm estimates. It also contracts the complete isometry for the qubit family and all conditional Kraus maps for the companion.

| Quantity | Reference result |
| --- | ---: |
| Maximum first rate for one use of $\mathcal M_8$ | 0.0573377527 |
| First rate permitted by the two-use repetition choice, per use | 0.0698925446 |
| First-rate gain for this input | 0.0125547919 |
| Mixed first rate for $\mathcal N$ | 0.0333333333 |
| Mixed second rate for $\mathcal N$ | 0.2520268023 |
| First rate per unit of sum rate lost, mixed example | 0.1168114574 |
| One-use upper bound on this ratio for $\mathcal N$ | 0.1030981782 |

For $\mathcal M_8$, the pair $(1/15,1/4)$ satisfies all three two-use bounds strictly. For $\mathcal N$, equal weights on the one-use and normalized two-use triples give a point on the mixed sum constraint. The calculations do not assert optimality of either two-use input.

## Fixed channel

The [fixed-channel script](checks/check_fixed.py) builds the 24 Kraus maps in the basis ordered by $A,Y,D$. Each has a separate two-dimensional sector at the receiver. The five local input operations of Lemma 4.1 are tested against all 24 outcome labels.

| Test | Method and result |
| --- | --- |
| Trace preservation | Integer real and imaginary parts of the scaled completeness matrix give exactly $10400 I_{12}$ and zero. The three squared Kraus denominators divide 10400. |
| Covariance | All 120 signed permutation identities agree entrywise. The small Gaussian integers are exact in binary64. |
| Input averaging | For lengths one and two the script generates five independent pairs of complex purification matrices per length using seed 4141. Direct contractions over all labels test that none of the three entropies decreases under the replacement in Lemma 4.1. |
| Reduced formulas | The phase expression (4.4) and relative-entropy identity (4.5) are evaluated by a separate enumeration of the gate data and compared to the two corresponding direct entropies. The four additional extreme cases use all-zero or all-one tags. The absolute tolerance is $3\times10^{-12}$ bits. |
| Pair estimate | Every call to the reduced formulas checks the first bound in (5.2) and the pair inequality (5.1) for each ordered pair with positive conditioning probability. |
| Eight uses | Exact integer powers check the sign of the real part of $(8+i)^{16}$. A numerical binomial sum gives $f=0.7199812760$. The analytic lower bound exceeds $1/2$ while $4h=0.4587020213$. |

For $b=1$, (7.3) gives an upper bound $th/\lambda$ on the slope, about $0.1030981782$. The eight-use input has $P=8$ and $s=0$. Its $f/(8\lambda)$ gives a lower bound on the full slope, about $0.1618234812$, **after** the limiting argument of Section 7. The input by itself does not achieve a positive rate pair.

### Spreading the tags

The original two-slot example has correlated bits at each sender, with dependence between the second sender's word and its tags. Each position becomes a group of $d$ replicas. For $d=1,\ldots,5$, the script sums over all placement choices, gate sets, gate tags and calibration output words. It verifies conservation of $P=1.109375$, the lower bound $f_d\ge f$ and the upper bound on $\Delta_d$ in (6.2).

| $d$ | $f_d$ | $\Delta_d$ | Upper bound (6.2) |
| ---: | ---: | ---: | ---: |
| 1 | 0.0670787897 | 0.0065109679 | 0.0294427559 |
| 2 | 0.0671039491 | 0.0035243853 | 0.0368034449 |
| 3 | 0.0671140285 | 0.0023725081 | 0.0355766634 |
| 4 | 0.0671188230 | 0.0017778071 | 0.0315896236 |
| 5 | 0.0671214423 | 0.0014186210 | 0.0272038797 |

The convergence proof in Section 6 requires no monotonicity.

## Two qubit inputs

The [independent qubit script](checks/check_qubits.py) uses the angle $\theta_n=\arctan(1/n)$. Its output calls the block bounds $I_A,I_C$ and the sum, denoted $f,g,s$ in the paper.

**Exact small cases.** The six Kraus matrices have Gaussian-integer numerators. The script verifies that $8(n^2+1)$ clears the Choi denominators, the partial trace has the required normalization and the receiver sectors are disjoint. At $k=n=1,2,3,4$ it enumerates all 1,554 branches of the two repetition purifications and checks probabilities and reduced spectra by integer identities within the exact range of binary64.

**Independent contractions.** One routine constructs the full isometry with receiver dimension 8 and environment dimension 6, then takes entropy differences for $k\le2$. Another applies phases and measurements and averages conditional pure-state entropies. The 48 direct comparisons and 15 comparisons with the repetition formula agree to $2\times10^{-12}$ bits. The input seed is 51927. Lengths one through five include entangled, skewed and rank-deficient inputs. In 190 tests with $b=k$ or $k+1$ and $q=b^2\theta_n^2<1/2$, the smallest value of $h_2(q)+kq-f$ was about $8.18\times10^{-7}$.

**One use.** For each $n=2,3,4,8,16,64,256,4096$ the script runs a $72\times72$ grid of biases and complex overlaps, 4,096 random pairs from seed 9301 and two pairs tuned for cancellation of an outcome. In all, 74,256 pairs were checked. The eight equality witnesses use maximally mixed inputs. For the closest other pair the margin is about $3.44\times10^{-13}$ bits. This is smaller than the tolerance for direct contractions. The script checks it separately in decimal arithmetic using $[h_2(p+u(1-2p))-h_2(p)]/2$ for $p=0.499$ and $u=1/(1+n^2)$.

**Long blocks.** The full binomial sum uses 64 decimal digits. The last term in $g-s=2^{-n}h_2(\sin^2(n\theta_n))$ is evaluated directly to avoid cancellation. The printed block margins subtract $1/4,1/4,1/2$ bits from $f,g,s$. The table compares the target first rate $1/(4n)$ with the common short-block ceiling $U=h_2(q)+q$ of Theorem 1.2.

| $n$ | Cutoffs $b$ with $1/(4n)>U$ | Inconclusive cutoffs |
| ---: | --- | --- |
| 32 | None | 1, 2, 4, 8 |
| 128 | 1 | 2, 4, 8 |
| 512 | 1, 2 | 4, 8 |
| 2,048 | 1, 2, 4 | 8 |
| 8,192 and 32,768 | 1, 2, 4, 8 | None |

The 14 positive differences give strict finite comparisons in the reference calculation. The smallest positive difference is about $6.05\times10^{-6}$ bits per use. At $n=32768$ the ratios of the target rate to $U$ are about 252.51, 67.27, 18.00 and 4.84 for $b=1,2,4,8$. A nonpositive difference leaves separation undecided since $U$ is only an upper bound.
