# Prior work and scope

Comparison checked on 16 December 2026. These notes identify the closest results located and the distinctions relevant to the paper. A search cannot exclude unindexed or concurrent work.

## Theorem 1.1. Unrestricted optimality

[Terhal, Horodecki, Leung and DiVincenzo](https://arxiv.org/pdf/quant-ph/0202044v3) introduced entanglement of purification. [Windt, Jahn, Eisert and Hackl](https://doi.org/10.21468/SciPostPhys.10.3.066), Section 6.1, page 43, set out two distinct conjectures for bosonic and fermionic systems. Their [2020 preprint](https://arxiv.org/pdf/2009.11884v1#page=26) already formulates them. Conjecture 1 asks whether a Gaussian purification always suffices. Section 6.4 studies stationarity to first order at a Gaussian optimum. A finite joint choice of the purifying side can improve the value without contradicting such a stationarity test.

Theorem 1.1 gives strict examples for both statistics, including an even-parity fermionic vector. The bounded mode count in Conjecture 2 concerns optimization *within* the Gaussian class. [Lin](https://github.com/LeoLam233/gaussian-minimum-purification/blob/94a5ad2cc6e1214c56aa097b25535d2d96443e8a/paper/manuscript.pdf), Theorem 2.1, proves that bound and explicitly separates it from unrestricted optimality in Section 6.

Early numerical work includes [Bhattacharyya, Takayanagi and Umemoto](https://arxiv.org/pdf/1802.09545v2), Sections 3.5 and 4.4, and [Bhattacharyya, Jahn, Takayanagi and Umemoto](https://arxiv.org/pdf/1902.02369v2), pages 2–3. [Camargo et al.](https://arxiv.org/pdf/2102.00013v3), page 4 and the supplement at pages 10–11, discuss the size and optimality evidence. Local numerical searches and the Gaussian stationarity argument leave open finite, non-Gaussian changes involving the entire purifying system.

## Theorem 1.2. The Gaussian minimum at all copy counts

The mode decompositions of [Botero and Reznik for bosons](https://arxiv.org/pdf/quant-ph/0209026v4) and [for fermions](https://arxiv.org/pdf/quant-ph/0404176v3) give the normal forms at a fixed cut. Lin's Propositions 4.1 and 4.2 and Appendix A describe the purification orbit and optimization over mode subspaces. Those statements provide the parametrization. They do not evaluate the minimum for the thermal family here.

The log determinant entropy representations are known. See [He](https://doi.org/10.5281/zenodo.23650027), Appendices F and O, [Rubboli et al.](https://arxiv.org/pdf/2611.08254v1#page=65), equation (339), [Fanizza](https://arxiv.org/pdf/2612.06097v1#page=8), Appendix A, and [He on fermionic conditional information](https://doi.org/10.5281/zenodo.25067817), Section 2. [Casini and Huerta](https://arxiv.org/pdf/0707.1300v2), Section 2, discuss earlier shifted correlation matrices and resolvent methods. The new step for this family uses the scalar real part of the matrix logarithm of each two-dimensional Schur block. A fixed compression assigns a common weight to the reference contributions across the entropy integral. This gives an exact linear lower bound between the two endpoint entropies even for joint splits of all copies.

**Corollary 6.1** uses a one-sided version of the mode compression in Lin's Lemma 3.1 and Section 5 to pass to the limit with varying physical covariance. Local Gaussian dilations then transfer the strict comparison to faithful states. The explicit examples in Theorem 1.1 include pure normal modes as in Windt et al., Section 2.6, pages 17–18.

## Why a binary choice can improve the value

[Horodecki and Piani](https://arxiv.org/pdf/quant-ph/0701134v2#page=6), Section VII, describe the finite-dimensional relation to coherent information under processing of a purifying system. [Holevo and Werner](https://arxiv.org/pdf/quant-ph/9912067v1), Sections IV and V, give the thermal channel entropy calculations and the use of quadratic logarithms. [Brádler](https://arxiv.org/pdf/1406.6110v2), Figure 1 and Proposition 1, studies sign changes in coherent information. [Noh, Pirandola and Jiang](https://arxiv.org/pdf/1811.06988v2) use correlated channel inputs. [Mele et al.](https://arxiv.org/pdf/2607.27449v3) establish a non-Gaussian advantage for channel communication. Our comparison requires the complete physical state to stay fixed. The number words in the two branches together reproduce the exact independent thermal input law. We derive the two affine bounds directly.

[Xie](https://doi.org/10.5281/zenodo.23935499), Section 6 after equation (33), gives the coherent two-sided label construction and its entropy price. [Chen and Winter](https://arxiv.org/pdf/1206.1307v1) use an ensemble covering argument for a regularized upper bound. Here one label records the sign of the total occupation fluctuation across all copies. It selects opposite assignments of the remaining purifying system. The saving is calculated at a finite copy count. The different question of unrestricted nonadditivity is treated by Xie and by [Baghali Khanian and Negari](https://arxiv.org/pdf/2610.03630v1).

[Gao and Adesso](https://arxiv.org/pdf/2611.33955v1#page=5) distinguish Gaussian formation from the question of purification. For related fermionic formation and multiple-copy phenomena see [D'Ariano et al.](https://arxiv.org/pdf/1307.7902v2), [Spee et al.](https://arxiv.org/pdf/1712.07560v1) and [Salek et al.](https://arxiv.org/pdf/2610.06758v1). Those results concern other optimizations. A joint transformation of copies within the Gaussian class alone would not separate the two purification values.

## Search scope

The review covered the papers cited in the manuscript, their nearby references, arXiv, public preprint and DOI records, and searchable GitHub descriptions and READMEs. It included searches for both Windt conjectures, non-Gaussian advantages, coherent-information sign changes, thermal beam splitters, fermionic mode splits and collective purification by occupation. We found no previous strict comparison for either example or earlier statement of the full tensor-power formula for this family. The mathematical proofs of the comparison, including the entropy integrals and the arithmetic bounds, are included in the paper.
