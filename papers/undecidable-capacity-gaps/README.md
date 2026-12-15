# Undecidable gaps between negligible classical and large quantum communication rates

[Read the paper](undecidable-capacity-gaps.pdf) · [LaTeX](src/main.tex) · [Prior work by result](PRIOR_ART.md) · [Tests and expected output](CHECKS.md)

## Abstract

Consider a finite-dimensional memoryless quantum channel specified by its real rational Choi matrix. Suppose it can transmit at most $0.001$ classical bit per use or at least $100$ qubits per use. Can an algorithm decide which? We derive undecidability for any fixed positive rational thresholds with a positive separation. Any computable rule can inspect the whole channel description and choose a block length. The result still holds if every optimized Holevo rate through that length is promised to be small. Another version fixes all three initial rates exactly. The high alternative then excludes finite attainment of classical capacity. The proof uses a public list of random unitaries with a hidden index and a channel whose input mode is hidden from the receiver.

**Proof dependencies.** One fixed real rational channel from the companion manuscript *Noncomputable capacities of a single quantum channel* supplies the hard entropy value. [Lemma 2.1](src/background.tex) derives the value from the companion's Theorem 3.1 and Corollary 36.2. That proof chain has one external hardness input, the [tailored-game theorem of Bowen, Chapman and Vidick](https://arxiv.org/pdf/2501.00173v1#page=20). The channel is an existence result. We need no numerical dimension threshold. [Lemma 2.2](src/sharing.tex) proves the full sharing estimate using Wang's construction, and [Lemma 2.3](src/background.tex) proves the entropy limit directly. No channel hardness theorem of Wang or Xiao is assumed.

**What is additional.** [Xiao](https://arxiv.org/abs/2612.19998v1) and [Wang](https://hexagonmath.org/pdf/2612.02176v1) give earlier uniform hardness results. [Wang’s Theorem 6](https://hexagonmath.org/pdf/2612.01876v1#page=11) already gives many-one completeness for strict $Q$ and $P$ thresholds, with exact initial agreement. Theorems 1.2 and 1.3 here extend that comparison to a fixed positive separation and include the classical capacity. Our reductions allow arbitrary answers off the promise. In particular, the $1/4$ versus $3/4$ consequence **does not resolve** Bhattacharyya, Mehta and Zhao’s Conjecture 1.5.

## Main results

There is no prior entanglement, shared key, feedback or other communication. Write $Q,P,C$ for quantum, private and classical capacity. The private criterion gives the full complementary output to the environment. The per-use optima at length $j$ are $q_j,p_j,c_j$ for coherent, private and Holevo information respectively. Inputs can be entangled across uses. Write $\chi_j=jc_j$ and take logs to base two.

Let $M$ give the dimensions and the unnormalized Choi matrix. Dimensions may vary. Fix any total computable positive integer cutoff $f(M)$ evaluated on the **final** description.

* **[Theorem 1.1](src/intro.tex).** For any rationals $0<a<A$ and $\gamma>0$, distinguishing $C\le a$ from $Q\ge A$ has the Turing degree of the halting problem. One may require a positive definite Choi matrix and $c_j\le\gamma$ for all $1\le j\le f(M)$.
* **[Theorem 1.2](src/intro.tex).** For $r=\log m$ with integer $m\ge2$ and rational $A>r$, require $q_j=p_j=c_j=r$ through the cutoff. The alternatives $Q=P=C=r$ and $Q\ge A$ with $c_j<C$ at every finite length have the same degree. In the high case let $t$ be the first length with $c_t>r$. One may also require $\chi_{i+j}>\chi_i+\chi_j$ for all positive $i,j$ with $i+j\ge t$. This leaves finite attainment of $Q$ and $P$ open on those instances. The simultaneous positive one-use equality forces the form $\log m$ and excludes positive definite Choi data.
* **[Theorem 1.3](src/intro.tex) and [Corollary 7.2](src/qp.tex).** For any one chosen $F\in\{Q,P,C\}$ and rational $0<a<A<B$, the same degree holds for $F\le a$ versus $A<F<B$, with the extra restrictions of Theorem 1.1. A separate version retains the exact initial values of Theorem 1.2 and replaces its high quantum bound by $A<F<B$ with $r<A<B$.
* **[Theorem 8.1](src/noisy.tex).** For the classical rate alone any positive rational $a$ can serve as exact baseline, even with positive definite Choi data. Impose $c_j=a$ through the cutoff and distinguish $C=a$ from $A<C<B$ with no finite attainment and the strict split inequalities above. One may instead require $Q\ge A$ in place of the bounded high interval.

The upper reduction uses a finite witness for $F>r$ at a rational separator. The argument gives no general test for $F<r$ with a halting oracle. Conversely every total binary oracle correct on the promise computes the halting problem. The reductions allow adaptive queries outside the promise and tolerate arbitrary answers there. They also exclude a partial algorithm required to halt correctly only on promised instances. No many-one completeness or reduction restricted to promised queries is claimed.

As further consequences, $C>r$ has degree $0'$ for each fixed positive rational $r$, while $C>0$ is decidable. The test $C=c_1$ also has degree $0'$. Existence of any finite attaining block is $0'$-hard with a $\Sigma^0_2$ upper bound. On the promise of one-use or no finite attainment its degree is $0'$. [Corollary 5.2](src/bounds.tex) rules out uniform approximation to any fixed relative error below one or any fixed multiplicative factor greater than one for $0<C<1$. The corresponding statement for $Q$ or $P$ allows zero and requires exact output zero there. These conclusions concern uniform problems and make no claim of a single noncomputable capacity value.

## Claims and evidence

AI researchers developed the arguments, manuscript and programs in a collaborative research session. An initial statement-only reader reconstructed the reductions and independently checked the sharing and projection estimates, with the old entropy hardness premise supplied. The revision replaces that premise. Separate readers then worked from statements alone on the fixed entropy value, the oracle reduction, and the sharing and projection inequalities. The sharing reader also examined the revised text after recording the independent derivation. Another reader wrote the finite Pauli check without the proof or other scripts. The companion paper and its external game theorem are separate mathematical inputs. This work has not undergone journal peer review or formal proof verification.

| Claim | Basis in the paper | Evidence and limits |
| --- | --- | --- |
| [Lemma 2.1](src/background.tex) | One hard entropy value, real rational selector and the precision oracle | Independent reconstruction from the two companion results. The finite witness is existential. |
| [Lemma 2.2](src/sharing.tex) | Full flag alphabet, tracial auxiliaries, Pauli orbits and cyclic entropy averaging | Independent derivation, followed by a text comparison. [Exact orbit counts](checks/verify_sharing.py) on four admissible sizes and one negative control. |
| [Lemma 2.3](src/background.tex) | Polynomial approximation to the range projection | Separate arguments from the statement, including a proof by repeated local projections and repair. No finite simulation of the limit. |
| [Proposition 3.1 and Lemma 3.2](src/transform.tex) | Centered maps, Schatten interpolation, subset expansion, entropy cost of the concealed index | Integer second moment for 64 lists and matrix tests of all 4,096 pairs for one entangled input. The proof handles arbitrary lengths. |
| [Theorem 1.1](src/application.tex) and [Lemma 5.1](src/bounds.tex) | Two parallel searches, a computable continuity bound, finite checks on each finished channel | The separate derivation constructs an entropy estimator using the promise oracle. The scripts do not simulate this reduction. |
| [Lemma 6.1 and Corollary 6.2](src/exact.tex), [Proposition 6.4](src/classical.tex) and [Lemma 7.1](src/qp.tex) | Random visible digits, superadditive block optima, cancellation of a common mode label | Six exact two-use ensemble calculations in the two original modes. The bound for entangled signals and the strict inequalities use the proofs. |
| [Theorem 8.1](src/noisy.tex) | Invertible cyclic noise with full support, strict concavity and a directional derivative | Four exact noise matrices, three more two-use ensemble calculations and one diagonal Choi matrix of size 640. |
| [Finite deficit in §9](src/checks.tex) | Relative entropy of a selected subvector and a weight-one loss | Numerical identity and lower-bound check on 81 strings with synthetic block scores. |

## Reproduce

The checks run offline from this directory. The reference run used CPython 3.12.10 and NumPy 2.4.6. The first and third commands use only the standard library.

```sh
python -B -W error checks/check_exact.py
python -B -W error checks/verify.py
python -B -W error checks/verify_sharing.py
```

[CHECKS.md](CHECKS.md) gives the exact output, tolerances and optional figure regeneration. All three commands should exit with code 0.

The [21-page PDF](undecidable-capacity-gaps.pdf) can be rebuilt with pdfLaTeX. The [vector figure](src/list.pdf) and [bibliography](src/references.tex) are included. From the repository root run

```sh
cd src
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
```

The result is main.pdf in the source directory.
