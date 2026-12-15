# One classical bit can halve two-way distillable entanglement

[Manuscript](locking-distillable-entanglement.pdf) · [LaTeX](src/main.tex) · [Prior art](PRIOR_ART.md) · [Checks](CHECKS.md)

**Research manuscript, 15 December 2026.** The arguments and programs were developed during an AI research session. Separate AI readers reconstructed the main estimates and reviewed the combined manuscript. No outside referee report, journal peer review or formal verification is claimed.

## Abstract

Alice and Bob share many copies of a quantum state. If Alice keeps a single fair classical bit, they can distill $r+o(1)$ ebits per copy. If that bit is lost, they can distill only $r/2+O(1)$, even with unrestricted two-way classical communication. The two conditional mixed states differ by a local unitary. The loss on mixing is unbounded while the entropy increase is at most one bit.

For a logarithmic number of basis bits, the ordinary rate after losing any $j$ of them is asymptotic to $r/2^j$. So are the rates for distillable key, for shared randomness with secrecy required only against the public transcript, and for Bell distillation by dually non-entangling operations. Completely PPT-preserving operations still achieve $r-j/2+O(1)$. The converse compares arbitrary separable measurements on the real input and a product reference, using a bound on the total Schmidt rank of certain tests and a moment estimate for joint likelihoods.

## Main results

[Theorem 1.1](src/results.tex) takes any fixed integer $b\ge1$ and sufficiently large powers of two $r$. For each number $0\le t\le b\log_2 r$ of independent classical basis bits at Alice, the estimates hold simultaneously after erasing any $j$ of the $t$ bits. Each of the following rates obeys both bounds below.

* $D_{\leftrightarrow}$ is ordinary two-way LOCC Bell distillation.
* $K_D$ is key distillation with a purifying adversary at the time of distillation.
* $K_{\rm pub}$ requires agreement and uniformity independent of all public messages, including public randomness. The adversary starts without a quantum system.
* $D_{\rm DNE}$ allows channels preserving separable states whose adjoints preserve the separable positive cone.

$$
R=r2^{-j}\left(1+O_b\left(\frac{\log r}{r}\right)\right),\qquad
r2^{-j}-\log_2 5-r^{-3}\le R\le r2^{-j}+O_b\left(\frac{\sqrt{\log r}}{r^{2+b}}\right).
$$

At $j=0$ the sharper lower bound is $r-O(r^{-3})$. The relative estimate is important when $r/2^j$ tends to zero. [Proposition 9.1](src/ppt.tex) gives the separate estimate $D_{\rm PPT}=r-j/2+O(1)$ for the same states. In particular, for $t=j=b\log_2 r$ with $b>1$, the ordinary distillable entanglement is positive at each sufficiently large finite $r$ and tends to zero. The PPT rate tends to infinity.

[Corollary 1.2](src/results.tex) answers the mixed-source question in [Gour](https://arxiv.org/pdf/quant-ph/0703246v1#page=3) and contradicts the mixed-ensemble entropy-increase bound in [Horodecki, Horodecki and Horodecki, Eq. (25)](https://arxiv.org/pdf/quant-ph/0003040v1#page=4). The pure-ensemble case is unaffected. The two-way locking question appears as [Problem 25](https://oqp.iqoqi.oeaw.ac.at/lockable-entanglement-measures).

### Scale and assumptions

The state is an existence construction. The parameter $r$ counts the payload qubits. The sufficient number of qubits per laboratory is $O_b(4^r r^{15+3b})$. No claim of optimality in the total local dimension is made. The proof fixes all matrices before taking the limit of arbitrarily many copies. It uses the standard [hashing inequality](https://arxiv.org/pdf/quant-ph/0306078v1#page=7). No assertion about NPT bound entanglement, computational hardness or the separate construction for locking key on PPT states is a premise.

## Claims and checks

“Reconstructed” below means a separate AI reader derived the indicated assertion from its statement before seeing the corresponding argument. The entire manuscript also received a connected reading. The checks are on finite identities, numerical toy instances and parameter estimates. They do not certify the limiting theorems.

| Claim | Mathematical checks | Executable scope |
| --- | --- | --- |
| Theorem 1.1 and Corollary 1.2 | Separate derivations of the hidden-label comparison, public protocol bound and lower rate. Checked the local-unitary equivalence and the entropy-increase and source normalizations. | [switches.py](checks/switches.py) tests decoding, likelihood and transcript comparisons. [posterior.py](checks/posterior.py) tests scalar lower estimates. |
| Lemmas 3.1 and 3.2 | Reconstructed the permutation Gram bounds, covariance, finite samples and all-sublist estimates. | [moments.py](checks/moments.py) checks three cycle orders, small mask lists and the Pauli covariance. |
| Lemma 4.1 | Independent rank-based proof by exponential moments and direct review of the retained-site Parseval argument. | [moments.py](checks/moments.py) includes a negative control for interchanging products and compressions. |
| Lemma 5.1 | Reconstructed with common tracial outcome weights, arbitrary within-party operations across copies and a single change of switch. | [switches.py](checks/switches.py) evaluates both orientations of each change of switch. |
| Lemma 6.1 and Sections 6–7 | Independent random-list and derivative proofs of the inequality. Checked the subset proof, conditional likelihood, public transcript and separable output test. | [charges.py](checks/charges.py) and [posterior.py](checks/posterior.py) check the subset and derivative arguments separately. [switches.py](checks/switches.py) checks the final information comparison. |
| Lemma 8.1 | Separate first-error protocol and seed accounting. This uses partial breeding from the references. | [charges.py](checks/charges.py) tests first-error indicators. The asymptotic compression and distillation rates rest on the proof. |
| Proposition 9.1 and Lemmas 9.2–9.3 | Independent Gaussian trace estimates and polar comparison. The PPT test and negativity upper bound were checked against the sources. | [charges.py](checks/charges.py) tests small projection words and centered Gaussian pairings. No asymptotic simulation. |

## Reproduction

Run the following from this directory with pdfLaTeX, the AMS packages and Latin Modern installed.

```sh
cd src
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
```

The result is `src/main.pdf`. [CHECKS.md](CHECKS.md) gives exact commands, software versions, expected output and scope for the four scripts.
