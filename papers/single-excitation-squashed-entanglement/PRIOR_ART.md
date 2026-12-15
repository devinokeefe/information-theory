# Prior art and scope

Search and source comparisons completed on 15 December 2026. Equation and page numbers refer to the linked versions. The comparisons concern the infimum over quantum extensions. A chosen extension gives an upper bound.

## Theorem 1.1 · A mixed excitation with vacuum noise

The upper bound already follows from [Pirandola, Laurenza, Ottaviani and Banchi, v9](https://arxiv.org/abs/1510.08863v9), Supplementary Note 5, pp. 45–47. For a single type, put q = 1−λp and γ = (1−p)/q when q is positive. After interchanging the labels on the reference, their balanced extension gives exactly half the expression in the theorem. The remaining endpoint is a product state. For several types, put the type in a classical flag and use the argument of [Christandl and Winter, Proposition 3](https://arxiv.org/abs/quant-ph/0308088v3). The contribution here is the matching lower bound for every quantum extension with arbitrary finite dimension, including extensions in which the type is not recorded classically.

- [Gu, pp. 1 and 5](https://github.com/gjf-web/Jinfu-Gu-Research/blob/02b37fafa600d1e20256bdeb2435010acf1f29c1/papers/squashed-entanglement-extension-20261215-6.pdf) studies the same two-qubit support with its single product line in the interior. The separation there is between squashed entanglement and the conditional entanglement of mutual information. It does not supply the value used here.
- [Wilde, Theorem 6.1 and Proposition 6.2](https://hexagonmath.org/2612.00097v1) evaluates the normalized antisymmetric state in even dimensions and some mixtures of differences of diagonal basis vectors. At p=1 and λ=1/2 our vectors can be made antisymmetric by a local sign. They all contain one fixed level. For d>1 they span only part of the antisymmetric space. Every nonzero vector in their span has Schmidt rank two. With a vacuum component the support contains a product state.
- The higher-weight branch of [Munro, James, White and Kwiat, Eq. (12)](https://arxiv.org/abs/quant-ph/0103113v1) becomes the single-type family at λ=1/2 and p≥2/3 after a bit flip. [Sharma and Sinha, preprint v1](https://arxiv.org/abs/2103.17075v1), Eqs. (3) and (19), consider its dynamics with an auxiliary qubit initially in product. At time zero that extension gives half the mutual information. For example at p=2/3 the resulting value is h(1/3)/2, whereas the infimum is ln 2 − h(1/6), with h the binary entropy. This comparison refers only to the preprint.

### Proof ingredients

[Tang, Zhu, Bai and Wang, Appendix A, (A.5)–(A.8)](https://arxiv.org/abs/2609.28592v1) already give the equal-trace entropy integral and a closely related Schur reduction of a triangular coefficient matrix. In separate singular bases of the vacuum matrix D, use their three positive matrices (z+x)A₀, |D|² and (z−x)B₀, and change the sign of one block row. See also [OpenAI, Section 2, Lemma 2.2 and Eq. (2.9)](https://github.com/openai/math/blob/fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb/preprints/Classical-capacity-and-entropy-inequalities-for-generalized-amplitude-damping-September-24-2026/paper.pdf) for a scaled reduction with credit to that work. [Frenkel, Sections 3–5](https://arxiv.org/abs/2208.12194v4) uses logarithms of determinants and traces of negative parts for relative entropy and derivatives along affine state lines.

The step used here is an integrated count for the absolute eigenvalues of the Hermitian pencil. Two graph projections control the losses together. This gives a lower bound simultaneously for every even moment and leaves quantitative information when the bound is strict.

## Theorem 1.2 and Propositions 4.1–4.2 · Memory and coherence

The classical flag gives an upper bound of 2d on conditioning dimension. We find the exact minimum ⌈2√d⌉ in the interior, characterize all optimal coefficient matrices and prove the weighted correction for vacuum coherence. Here d counts positive weights. [Ahmed and Smith, Theorem 2](https://arxiv.org/abs/2609.14031v2) give a rank-two partially dephased Bell state for which no finite extension attains the infimum. Their support has two product lines. The one-type interior states here have one. The dimension formula is specific to this family.

## Theorem 1.3 · Amplitude damping

[Pirandola et al., v9, (S221)–(S233)](https://arxiv.org/abs/1510.08863v9) give the balanced isometry, input phase averaging and objective. The older v8 displays the maximization in (S231) but fixes population 1/2 in the next step. [Pirandola, Section IV and footnote 3](https://arxiv.org/abs/2609.31609v1) corrects that simplification, identifies the optimized expression with the quantum capacity at half damping and derives its series. The last paragraph of Section IV leaves optimization over arbitrary squashing channels open. [Khatri, Sharma and Wilde, Proposition 9 and Appendix E](https://arxiv.org/abs/1903.07747v2) use balanced environment maps in their upper bound for generalized damping.

We use the channel convention of [Takeoka, Guha and Wilde, Definition 1](https://arxiv.org/abs/1310.0129v3). The additional step is to prove that the balanced bound is exact at every population cap. At each population a particular diagonal purification achieves it by Theorem 1.1. We make no claim to a new evaluation of the scalar maximum.

[Pirandola, v2, Eqs. (2), (6)–(11) and Appendix F, Proposition 10](https://arxiv.org/abs/2611.29650v2) distinguishes this expression from the optimized squashed entanglement and proves a strictly smaller two-way capacity upper bound in the interior. The last paragraph of the paper draws the resulting separation using that external result. The exact squashed-entanglement identities do not depend on the operational upper bound.

These searches do not establish priority. A different characterization of an optimizing extension could be difficult to locate by title or terminology.
