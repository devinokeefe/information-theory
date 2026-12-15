# Information theory

Research on classical and quantum information theory, with LaTeX sources and programs for checking finite examples.

## Entropy inequalities

The three manuscripts below were first posted as review copies on 14 December 2026.

**Correction of attribution, 15 December 2026.** The first paper's original version, titled *Undecidability of Linear Information Inequalities and Bag Containment*, omitted earlier public postings by Franks, Chen, EW and a note posted by Jaakkola that report both undecidability results. The revised paper credits them and claims no priority for those results; its [prior-work comparison](papers/linear-information-inequalities/PRIOR_ART.md) gives the details. Revisions of the other two papers are in preparation.

| Paper | Pages | Materials |
| --- | ---: | --- |
| [Arity and Witness Bounds for Information Inequalities and Bag Containment](papers/linear-information-inequalities/undecidability-of-linear-information-inequalities-and-bag-containment.pdf) (revised 15 December) | 16 | [Source, prior work and checks](papers/linear-information-inequalities/) |
| [Unconditional Quantum Entropy Inequalities and the Classical Entropy Cone](papers/quantum-entropy-inequalities/unconditional-quantum-entropy-inequalities.pdf) | 29 | [Source and checks](papers/quantum-entropy-inequalities/) |
| [Universal Sections and Noncomputable Optima for Entropy Inequalities](papers/entropy-optimization/universal-sections-and-noncomputable-optima.pdf) | 15 | [Source and checks](papers/entropy-optimization/) |

### Reading guide

The first two papers can be read independently.

- **Classical validity and databases.** Theorem 2.1 encodes a computation with a uniform bound on the error in the entropy constraints. Theorem 3.1 applies it to weak validity of a single linear information inequality at each fixed arity from 6048, and Proposition 3.2 bounds the size of violations for this implementation. Section 4 translates validity into containment of conjunctive queries under bag semantics. The undecidability results themselves are due to earlier work, credited in the paper.
- **Quantum entropy.** Theorem 6.1 realizes the classical entropy cone as an exposed face and an integer linear retract of a larger quantum entropy cone. For the eight-system inequalities and the three-dimensional sections, the end of Section 1 gives a shorter route to Section 7. The [coefficient table](papers/quantum-entropy-inequalities/eight-system-forms.tsv) specifies the three forms used there.
- **Geometry and optimization.** Section 2 states the inputs from the first two papers. The classical results use the simulation theorem. Their quantum counterparts also use the retraction. Section 4 explains how fixing total quantum entropy or the entropy of one designated classical variable can give noncomputable finite suprema.

## Quantum information and zero-error capacity

Dated 15 December 2026.

| Paper | Pages | Materials |
| --- | ---: | --- |
| [Sharp Schmidt-Rank Margins for Tensor Products of Traceless Projections](papers/sharp-schmidt-rank-margins/sharp-schmidt-rank-margins.pdf) | 11 | [Source, prior work and checks](papers/sharp-schmidt-rank-margins/) |
| [Unbounded Block Lengths for the Quantum Capacity Region of a Degradable Multiple-Access Channel](papers/degradable-multiple-access/degradable-multiple-access.pdf) | 13 | [Source, prior work and checks](papers/degradable-multiple-access/) |
| [Unbounded Block Lengths for the Entanglement-Assisted Classical Capacity Region of a Multiple-Access Channel](papers/entanglement-assisted-multiple-access/entanglement-assisted-multiple-access.pdf) | 12 | [Source, prior work and checks](papers/entanglement-assisted-multiple-access/) |
| [Almost Maximal Quantum Zero-Error Capacity after an Arbitrary Delay](papers/delayed-zero-error-capacity/delayed-zero-error-capacity.pdf) | 23 | [Source, prior work and checks](papers/delayed-zero-error-capacity/) |
| [The Arithmetic of Shannon Capacity and the Powers That Attain It](papers/arithmetic-of-shannon-capacity/arithmetic-of-shannon-capacity.pdf) | 14 | [Source, prior work and checks](papers/arithmetic-of-shannon-capacity/) |

Theorem 1.1 of the Schmidt-rank paper gives the sharp minimum of the squared Frobenius norm after projecting a matrix of rank at most $d$ onto traceless matrices at every tensor factor, for each list of singular values. At rank two this is Conjecture S1 of Das, Bäuml and Horodecki. The paper's [README](papers/sharp-schmidt-rank-margins/README.md) lists which cases were already known, what checked each theorem, and how to run the checks.

The multiple-access paper gives one fixed degradable channel, with input dimensions 2 and 6, for which no finite truncation of the coherent-information formula gives the full quantum capacity region, and a two-qubit family where the gap grows without bound. Its [README](papers/degradable-multiple-access/README.md) states what each check covers.

The entanglement-assisted paper gives a two-sender channel, with input dimensions 2 and 6 and output dimension 4, for which no finite cutoff in the Hsieh–Devetak–Winter formula yields the full entanglement-assisted classical capacity region.

The zero-error paper shows that a channel whose first $h$ uses cannot send one classical bit perfectly can still have quantum zero-error capacity $\log_2 d-o(1)$, uniformly in $h$, answering a question of Shirokov. The delayed-helper statement is an existence result for general $h$, with explicit channels for $h=1$.

The Shannon capacity paper characterizes the sets of powers at which a graph attains its Shannon capacity as exactly the subsets of the positive integers closed under addition, and realizes every sufficiently late term $na+b$, for real algebraic $a>0$ and $b$, as the capacity of a finite connected graph.

## Reproducing the entropy manuscripts

Each of the three entropy papers has its own directory. From that directory, run the following command three times to resolve the contents and cross-references.

```sh
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error main.tex
```

The result is `main.pdf`. The named PDF in the same directory is the review copy. Each paper's README lists its TeX dependencies and explains how to run the optional checks with Python 3.10 or later. The [SHA-256 manifest](SHA256SUMS) covers the files under `papers/`.

The manuscripts disclose the use of AI in developing and reviewing the arguments. The programs test finite instances and identities. The general proofs remain subject to independent review.
