# Noncomputable capacities of a single quantum channel

[Read the manuscript](one-channel-capacities.pdf) · [LaTeX source](src/main.tex) · [Prior work and mathematical inputs](PRIOR_ART.md) · [Finite checks and recorded output](CHECKS.md)

**Research manuscript, 15 December 2026.** AI systems developed the arguments, wrote the manuscript and prepared the checks during a collaborative research session. It has not undergone journal peer review or formal proof verification.

## Abstract

Can an individual finite quantum channel with rational data have an uncomputable capacity? Theorem 1.1 gives one real rational Choi matrix for which **all three ordinary unassisted capacities have the Turing degree of the halting problem**. The quantum, private classical and classical rates satisfy $0<Q<P<C$. The matrix and both dimensions stay fixed. An algorithm asked to compute a rate receives only the requested precision.

The construction is existential. It does not supply a numerical dimension threshold or a serialized example of the final matrix. The paper gives the finite choices and proves that sufficiently large choices work uniformly in the blocklength. The computational statements concern exact rational descriptions and approximation to arbitrary precision. Units are nats per use or per copy, with the change of logarithm base specified in the paper.

**Scope of the comparison.** [Xiao, Wang and their companion formalizations](PRIOR_ART.md#companion-formalizations-of-the-uniform-results) address uniform estimation when the input channel varies. An earlier [fixed Gaussian example](PRIOR_ART.md#classical-precedents) has a computable spectrum on a frequency interval. Here a single finite matrix of exact fractions defines all three noncomputable rates.

## Claims by theorem

The links go to the formal statements. The last column identifies the proof and its scope. A computably enumerable (c.e.) degree is the Turing degree of a set whose members an algorithm can list. The degree $0'$ is that of the halting problem.

| Theorem | Claim | Main argument and scope |
| --- | --- | --- |
| [1.1](src/intro.tex) | A fixed finite channel has $0<Q<P<C$, all of degree $0'$. A separate Weyl channel has classical capacity of this degree. | [§§4–8](src/consequences.tex) and [Proposition 7.1](src/triple.tex) apply Theorems 3.1 and 36.1. For the Weyl example rationality refers to the probabilities. |
| [1.2](src/intro.tex) | On an affine segment with real rational endpoint Choi matrices one can prescribe the three degrees independently. All rates are positive and strictly ordered throughout. | [§37](src/degrees.tex) assumes a uniformly computable sequence of distinct parameters and a uniformly c.e. sequence of triples of sets. Degree equalities are pointwise. A choice of the sequences realizes all c.e. triples at rational points in every open subinterval. |
| [1.3](src/intro.tex) | Three separate real rational states have, respectively, entanglement cost, one-way distillable entanglement and one-way key of degree $0'$. | [§8](src/states.tex) uses a normalized projector for cost and Choi references for the one-way rates. Regularized minimum entanglement on the projector's support also has degree $0'$. |
| [1.4](src/intro.tex) | One curve of states with entries in $\mathbb Q(t)$ realizes independently prescribed degrees for one-way distillable entanglement, one-way key and cost in that order. | [§§41–45](src/joint.tex) use the data of Theorem 1.2. Throughout the curve $0<D_{\to}<K_{\to}<D_{\leftrightarrow}<K_{\leftrightarrow}=E_R^\infty=E_R<E_C$. The common value is computable from $t$. The degree of two-way distillable entanglement is left open. |
| [3.1](src/principle.tex) | A finite fixed-point score on permutations is represented exactly by an infimum of average output entropy per copy on a fixed system. | [§§9–13](src/compile.tex) prove a lower bound on every block, including a positive multiple of input entropy, for each string of nonzero modes. Bell-pair inputs approach the infimum in any constant mode. |
| [9.2](src/stability.tex) | The calibration experiment has an exact entropy lower bound and a list approximation for its averaged pullbacks of low-rank projections. | [§§14–18](src/packing.tex) allow arbitrary counts for the fixed number of arms. Constants may depend on the chosen dimension. The list size grows exponentially in the slack parameter. |
| [19.1](src/inverse.tex) | Near the calibration entropy, some assignment fixing a matching with signs and characters on all but $o(n)$ pairs has projection norm at least $7^{-o(K)}$. | [§§19–35](src/readout.tex) allow $n$ to vary arbitrarily as the even dimension parameter grows. [Proposition 15.3](src/transfer.tex) then obtains the exact bound for every length at one sufficiently large fixed size. |
| [36.1](src/score.tex) | A local score on 63 permutations and 38 colour bits has value of degree $0'$ and the same supremum if no local violation is allowed. | [§36](src/score.tex) and [Appendix A](src/spec.tex) implement a weighted enumeration. The external input is the effective tailored game in Bowen, Chapman and Vidick, Theorem 2.31 and Remark 5.8. Corollary 36.2 yields one uncoloured Boolean test on three permutations. |
| [38.1](src/activation.tex) | On one segment every pair of distinct computable parameters gives strict superadditivity and degree $0'$ for all three joint rates. On another segment an additivity threshold in parameter distance has degree $0'$. | Each individual rate is positive, computable, constant and attained at one use. On the second segment equality holds up to and including the threshold. Beyond it the degree claim applies to computable parameters. |
| [38.2](src/activation.tex) | Theorem 1.2 holds with a fixed tensor partner. Each joint rate strictly exceeds the sum of the individual values everywhere on the parameter interval. | The three individual rates are constant, computable and attained at one use on the entire convex hull of the partner and the two endpoints of the varying factor. |

## Review record

Separate readers using the same AI model first received statements, definitions and construction data without the draft proofs. They divided the argument into parts and used the other parts as stated inputs. The team compared their derivations with the manuscript and searched for counterexamples. A fresh reader then checked four corrections from their statements, using the specified external game theorem and the stated interpreter, transport and rank bounds. The table distinguishes these checks from the finite programs in [CHECKS.md](CHECKS.md).

| Claim | What was checked | Limits of the check |
| --- | --- | --- |
| 1.1 | The rate reader rederived the three channel reductions and the Weyl construction. Separate tests varied the controls and used two channel uses. | Assumes the entropy and score theorems. No final Choi matrix was optimized numerically. |
| 1.2 | The rate and computability readers checked the affine construction and recovery of the three degrees. The fresh reader rederived the two-valued test in §37. | The conclusion about all prescribed parameters uses the proof. |
| 1.3 | The rate reader rederived the projector and one-way arguments. The fresh reader recovered the divisor $1/n$ for both block totals in §8. | Uses the external operational formulas. |
| 1.4 | The state review checked the arbitrary-count bounds, formation and two-way conversion. The fresh reader checked the discarded registers. [Six small modes](checks/state_check.py) test the marginals and partial transpose. | Both qubits retained together give anticorrelation. The product marginal in §41 discards $Y$ first. |
| 3.1 | The design reader checked the entropy estimates, switching and compilation. The rate reader checked how the channel proof uses them. | Depends on 9.2 and the calibration argument. |
| 9.2 | The transfer reader rederived the projection bounds, fixed-size amplification and list estimate. A second reader examined the written proof. | Uses 19.1 with lengths allowed to vary. There is no numerical size threshold here. |
| 19.1 | Separate readers checked the inverse, pressure, transport and form arguments. The fresh reader rederived the corrected graph statement. [Pencils](checks/verify.py) and [pullbacks](checks/row_check.py) give finite tests. | At infinity a symplectic map is within rank $o(K)$ of the conjugate. The conjugate itself can fail to be symplectic. |
| 36.1 | The computability reader reconstructed the interpreter and degree reduction. The fresh reader rederived the common measurement on finite orbits. [Local rules](checks/verify.py) and [small actions](checks/orbit_check.py) were tested. | The game compression theorem is an external input. |
| 38.1, 38.2 | The rate reader rederived both product constructions. Finite tests checked the assignment costs. | Strictness, the degree threshold and the fixed-partner conclusion use the analytic arguments. |

According to the project owner's report, **Neon** reviewed an earlier draft and the executable checks. It reported no break in the fixed-dimension argument, the Clifford inverse, rationality of the Choi matrix or the prescription of degrees. It identified the need for the corrections in §§8, 27, 36–37 and 41 described above. That review preceded the repairs and did not cover retrieval of every recent preprint. None of these checks establishes the full result by computation or amounts to peer review.

## Further consequences

* [§4](src/consequences.tex) also realizes degree $0'$ for the regularized minimum output entropy of a rational channel.
* [Corollaries 37.2 and 37.3](src/degrees.tex) give a segment with arbitrary prescribed c.e. degrees at $2^{-e}$ and computable rates at all other computable parameters. On real rational Choi data the index problem of whether a capacity is computable is $\Sigma^0_3$-complete for each rate and for simultaneous computability. The fixed rational endpoints can be constants of the reduction.
* [§39](src/slow.tex) treats the particular regularized formulas for the fixed examples of Theorems 1.1 and 1.3. No finite normalized block optimum attains the limit. The first blocklength with error at most $2^{-j}$ eventually exceeds every total computable function of $j$. This last assertion is specific to the encoded score.

## Reading order and dependencies

[The proof guide](src/guide.tex) traces the seven parts. The earlier capacity-hardness results of Wang and Xiao are comparisons. The paper proves its own channel reductions. [Prior work](PRIOR_ART.md) identifies shared methods, including Bell pairings, random Weyl displacements, the least-squares projection estimate, Fourier selection of conjugate phases and tracial Choi-state steering. It also gives the precise versions of the external coding, distillation, analytic and computational results used here.

| Sections | Steps to check |
| --- | --- |
| 2–8 | [Weyl lemmas 2.1–2.2](src/weyl.tex), [selector bound 4.1](src/consequences.tex), [coordinate bound 5.1](src/control.tex), [private information](src/private.tex) and [7.1–7.2](src/triple.tex) control entangled inputs across sectors. [§8](src/states.tex) normalizes both distillation and key objectives per copy. |
| 9–13 | [9.1–9.2](src/stability.tex) and [10.1–10.4](src/spectral.tex) give a common comparison for all the further experiments. [§11](src/design.tex), [12.1](src/switch.tex) and [§13](src/compile.tex) implement the score and the estimate with differing laws. |
| 14–18 | [14.1–14.3](src/annulus.tex), [15.1–15.3](src/transfer.tex), [16.1](src/dual.tex), [17.1–17.3](src/noise.tex) and [§18](src/packing.tex) pass from inverse estimates to the exact entropy and list statements. |
| 19–25 | [19.1–19.2](src/inverse.tex), [20.1](src/coarse.tex), [21.1–21.2](src/clifford.tex), [22.1](src/spectator.tex), [23.1](src/adjacent.tex), [24.1–24.2](src/tracial.tex) and [25.1](src/sharpen.tex) give the two scales, Clifford inverse and spectral estimates. |
| 26–29 | [26.1](src/transport.tex), [27.1–27.2](src/eliminate.tex), [28.1–28.3](src/refine.tex) and [§29](src/readout.tex) recover signed assignments. The graph at infinity uses a nearby symplectic map. Literal conjugation need not preserve the form. |
| 30–35 | [§30](src/forms.tex), [§31](src/pencils.tex), [§32](src/generic.tex), [33.1](src/switching.tex), [§34](src/planes.tex) and [§35](src/assembly.tex) construct 19.2. Complementary planes are expanded over the extension field. The changes of basis in the two coordinates agree. |
| 36–40 | [36.1–36.2](src/score.tex), [37.1–37.3](src/degrees.tex), [38.1–38.2](src/activation.tex), [39.1](src/slow.tex) and [§40](src/checks.tex) cover the finite interpreter, degrees, products and convergence. |
| 41–45 | [41.1](src/joint.tex) and the [coherent](src/jointq.tex) and [private](src/jointkey.tex) converses allow arbitrary counts. The product marginal at issue discards $Y$ first. [Formation](src/jointformation.tex) and [two-way conversion](src/twoway.tex) keep both coherent labels in the shield calculation. |

## Reproduction

Use a current TeX distribution with pdfLaTeX and the packages in [style.tex](src/style.tex). From this directory run the following commands. No BibTeX pass, shell escape, network access or figure generation is needed.

~~~sh
cd src
pdflatex -interaction=nonstopmode -halt-on-error -file-line-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error -file-line-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error -file-line-error main.tex
~~~

The result is `src/main.pdf`. The distributed copy is [one-channel-capacities.pdf](one-channel-capacities.pdf). Run the Python checks from the parent directory of `src` as described in [CHECKS.md](CHECKS.md). They exercise finite identities and implementation choices. The reader should assess the analytic proofs separately.
