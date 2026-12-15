# Prior work on sharp Schmidt-rank margins

This guide separates three questions for $T_d(X)=X-\operatorname{Tr}(X)I_d/d$. How small can the squared Frobenius norm of $T_d^{\otimes n}(X)$ be under a rank constraint? What if the singular values of $X$ are prescribed? Which matrices attain equality? Result numbers without a source refer to *Sharp Schmidt-rank margins for tensor products of traceless projections*.

## The rank minimum and the fixed-spectrum problem

For $d\ge2$, $n\ge1$, $\|X\|_2=1$ and $\operatorname{rank}X\le r\le d$, Theorem 1.1 gives the minimum

$$
m_{n,r}=(1-r/d)(1-1/d)^{n-1}.
$$

At $r=2$ and $d\ge3$ this is Conjecture S1 of [Das, Bäuml and Horodecki, pp. 23–25 and 39](https://arxiv.org/pdf/2612.02372v1#page=24). Their Theorem S12 gives the extremizing example for all $n$, proves the first two values and obtains a recursive lower bound. The conjecture is the first question of their Open Problem S5.

[Mishra and Senthilkumar, §8](https://github.com/anshM123/werner-npt-research/blob/c412831f7315417ff925166564a3caf3ccf46efb/support-and-projector-notes/NOTES.md) prove the weaker bound $(1-r/d)^n$ for $r<d$ by contracting against a fixed family of rank-one matrices. Their work also poses the sharper spectrum-dependent question below.

Several cases already follow from earlier work or short calculations.

- **One copy, rank one, or rank allowance $d$.** For one copy use $|\operatorname{Tr}X|\le\|X\|_1$. At rank one, partial transpose reduces the estimate to the smallest eigenvalue of a product of shifted swap operators. [Pankowski et al., §VI, (109) and Proposition 2](https://arxiv.org/pdf/0711.2613v2#page=9) give this argument and the matching product rays for the four-dimensional Werner endpoint. See [Song and Chen, Proposition 8](https://arxiv.org/pdf/2607.23416v1#page=6) and [Tomar, proof of Theorem 6.3(b)](https://hexagonmath.org/pdf/2611.00466v1#page=13). For $r=d$, the tensor product of one identity and rank-one factors already gives zero.
- **Two copies.** The fixed-spectrum bound follows from [Fraser, Huber, Pozsgay and Vona, §§7–8](https://arxiv.org/pdf/2607.24309v1#page=8). In their balanced factorization, keep $\operatorname{Tr}G=\|X\|_1$ and use $\sum_i G_{ii}^2\ge(\operatorname{Tr}G)^2/r$. [Mishra and Senthilkumar, §5, p. 7](https://github.com/anshM123/werner-npt-research/blob/c412831f7315417ff925166564a3caf3ccf46efb/first-order-bound/paper/main.pdf) state this consequence for every rank and give the full argument in [Proposition 28, (9.4) of their notes](https://github.com/anshM123/werner-npt-research/blob/c412831f7315417ff925166564a3caf3ccf46efb/support-and-projector-notes/NOTES.md). Lemma 3.1 reproduces that estimate for use in the proof. For rank two, [Bharti, Gajjala and Haug, Theorem 7.1](https://arxiv.org/pdf/2607.24479v1#page=13) give the sharp rank bound. [MacCormack and Bao, Appendix A, (A3)](https://github.com/physical-superintelligence/oqp-batch-2026/blob/7049357c42a8fe85262da08fdc10d57b4d9e67a0/oqp02-three-copy-werner/paper/oqp02-three-copy-werner.pdf) give a sum of squares that retains the singular-value difference. See also [Mishra and Senthilkumar, Lemma 3, (5)](https://github.com/anshM123/werner-npt-research/blob/c412831f7315417ff925166564a3caf3ccf46efb/two-copy-thickness/paper/main.pdf).
- **Three copies at rank two.** [MacCormack and Bao, Theorem 1.2, Proposition 3.1 and Remark 3.2(b)](https://github.com/physical-superintelligence/oqp-batch-2026/blob/7049357c42a8fe85262da08fdc10d57b4d9e67a0/oqp02-three-copy-werner/paper/oqp02-three-copy-werner.pdf) give the minimum and interior minimizers in dimensions three and four. The endpoint inputs are the certificates for [dimension three](https://doi.org/10.5281/zenodo.23134454) and [dimension four](https://github.com/GLiuax/d4-three-copy-werner/blob/2ba792faf30ba677b0b61ab319fa049ea002c307/output/pdf/three_copy_d4_werner_manuscript.pdf). Their continuation argument applies whenever the endpoint inequality holds. Combined with [Tomar, Theorem 1.2](https://hexagonmath.org/pdf/2611.00464v1#page=2), it covers $t=1/d$ in every equal dimension $d\ge3$. [Mishra and Senthilkumar, §5, pp. 11–12](https://github.com/anshM123/werner-npt-research/blob/c412831f7315417ff925166564a3caf3ccf46efb/first-order-bound/paper/main.pdf) also derive the rank-two minimum in all dimensions from Tomar’s endpoint result. Nonnegativity at the endpoint $t=1/2$ alone leaves the size of the margin for unequal singular values undetermined. For spectrum-dependent endpoint estimates under additional hypotheses, see MacCormack and Bao, Appendix B, [Wu and Zou, Theorem 1.3](https://arxiv.org/pdf/2608.02647v1#page=4), and [Tomar, Remark 4.4](https://hexagonmath.org/pdf/2611.00466v1#page=9).

Beyond those rank minima, Theorem 1.1 covers $n\ge3$ and $2\le r<d$ except $(n,r)=(3,2)$. It also gives the sharp bound for **every** list of singular values of length at most $d$,

$$
(1-1/d)^{n-1}\left(\|X\|_2^2-\|X\|_1^2/d\right).
$$

[Mishra and Senthilkumar, §5, p. 12](https://github.com/anshM123/werner-npt-research/blob/c412831f7315417ff925166564a3caf3ccf46efb/first-order-bound/paper/main.pdf) propose precisely this formula as a lower bound for arbitrary $X$, along with its common-parameter extension for $0\le t\le1/d$. They give the attaining product family. Their Theorem 1 proves the corresponding first-order inequality at $t=0$. Theorem 1.1 here proves the proposed bound for rank at most $d$ at $t=1/d$. For common $0\le t\le1/d$, Theorem 1.2 covers rank at most $r$ when $rt\le1$. The unrestricted-rank version goes beyond this range.

For $0<r<d$, §4 shows that every minimizer at a prescribed spectrum is, up to phase and permutation, the tensor product of a positive semidefinite matrix carrying that spectrum and rank-one projections in the other slots. At $r=d$ the displayed quantity can still be positive. Section 6 treats the zero case separately for $d\ge3$.

## How the estimate passes through a tensor product

For the unnormalized maximally entangled vector $\Omega_d$, write $R_i=I-t_i|\Omega_{d_i}\rangle\langle\Omega_{d_i}|$. The common-parameter expansion by partial traces appears in [Costa Rico, Theorem 1](https://arxiv.org/pdf/2310.05726v5#page=5) and [Qi, Gupur, Wu and Guo, Theorem V.1](https://arxiv.org/pdf/2402.18037v1#page=6). Expanding with distinct coefficients gives the heterogeneous form directly.

[Dür, Cirac, Lewenstein and Bruß, §III](https://arxiv.org/pdf/quant-ph/9910022v1#page=4) and [DiVincenzo et al., Lemma 4](https://arxiv.org/pdf/quant-ph/9910026v3#page=10) use product contractions preserving a Schmidt-rank bound. The latter also use phase averages. The auxiliary fidelity inequality in §2 is [Miszczak et al., Theorem 1](https://arxiv.org/pdf/0805.2037v2#page=4), with the exterior-square argument of [Wu and Zou, Lemma 5.1](https://arxiv.org/pdf/2608.02647v1#page=9).

Lemma 2.1 chooses the phase decomposition **for the vector being tested**. With $s_j$ its Schmidt coefficients and $H=\max_i t_i/(1-t_i)$, the weighted sum after contraction preserves a lower bound by

$$
\mathcal D_H(v)=\|v\|^2-H\left(\left(\sum_j s_j\right)^2-\sum_j s_j^2\right).
$$

This permits iteration through every slot with $t_i\le1/d_i$. Theorem 1.2 allows $0\le t_i<1$, $t_i\le1/r$ and at most two slots with $t_i>1/d_i$. The bound for the product of $R_i/(1-t_i)$ is sharp at each spectrum when a maximizing slot has dimension at least $r$.

For two slots, [Fu, Gao and Park, Theorem 1.1](https://arxiv.org/pdf/2607.21367v3#page=2) address rank-two nonnegativity, and [Song and Chen, Corollary 7](https://arxiv.org/pdf/2607.23416v1#page=6) include distinct weights. [Mishra and Senthilkumar, Corollary 5 and Remark 6](https://github.com/anshM123/werner-npt-research/blob/c412831f7315417ff925166564a3caf3ccf46efb/copy-amplification/paper/main.pdf) obtain nonnegativity for rank two in mixed dimensions and with different weights, including certain products with more than two indefinite factors. The proof for arbitrary rank uses the two-slot estimate derived from Fraser et al. [Mishra and Senthilkumar, §9, (9.1)](https://github.com/anshM123/werner-npt-research/blob/c412831f7315417ff925166564a3caf3ccf46efb/support-and-projector-notes/NOTES.md) conjecture the common-parameter rank-two estimate on qutrits up to $t=1/2$. Their Proposition 26 proves it with a common product singular vector. Theorem 1.2 here covers arbitrary rank-two matrices on qutrits up to $t=1/3$ for every $n$.

The heterogeneous theorem leaves the arbitrary-copy Werner minimum with three or more indefinite factors open. [Faisal, Theorems 1–2](https://arxiv.org/pdf/2611.34921v2#page=2) addresses all-copy undistillability on selected negative-partial-transpose intervals.

## A finite perturbation interval

[Das, Bäuml and Horodecki, §S7, Proposition S9 and Theorem S13](https://arxiv.org/pdf/2612.02372v1#page=23) supply the channel, the private-information bound and the finite-copy argument. Proposition 5.1 bounds the spectrum separately on the range of $(I-\Phi_d)^{\otimes n}$ and its orthogonal complement, where $\Phi_d=|\Omega_d\rangle\langle\Omega_d|/d$. For the four-dimensional example of Das, Bäuml and Horodecki the sufficient endpoint for $p$ becomes $29\cdot50000^{1-N}/720000$. This is a factor $58N(24/5)^{N-1}$ larger than the prescription in Theorem S13 even after inserting the exact margin there. The guarantee holds up to a chosen finite $N$. It gives no single positive $p$ for every $N$.

## Kernel ranks and noiseless assistance

[DiVincenzo et al., Theorem 3](https://arxiv.org/pdf/quant-ph/9910026v3#page=12) exclude ranks one and two in the kernel for $d\ge3$. The minimum nonzero rank $d$ follows from [Davidson, Marcoux and Radjavi, Corollary 3.4 and Examples 3.8–3.9](https://www.math.uwaterloo.ca/~krdavids/Preprints/DavMarRadTrans2.pdf#page=9). Theorem 6.1 classifies every nonzero kernel element below rank $2d-2$ for $d\ge3$, even with an untouched matrix factor. Each has an identity on one projected slot times a rank-one matrix on the remaining systems. Rank $2d-2$ occurs for $n\ge2$.

The operational definitions follow [Duan, Severini and Winter, §§II–III](https://arxiv.org/pdf/1002.2514v2#page=3). [Duan, Theorem 3 and (8)](https://arxiv.org/pdf/0906.2527v1#page=7) gives the one-slot qubit example with scalar residual graph and Bell-pair encoding. [Park and Heo, Theorems 12 and 15](https://arxiv.org/pdf/1806.03808v1#page=4) use a shifted construction for classical messages.

For the product graphs of §7 with $d\ge3$, Theorem 7.1 proves matching upper bounds. With a noiseless $k$-dimensional channel both code sizes equal $k$ below $d$. For $d\le k<2d-2$ the classical size is $k-d+\max\{d,a_C\}$ and the quantum size is $\max\{k,a_Q\}$, where $a_C,a_Q$ maximize the respective code sizes after replacing one graph factor by its residual graph. The upper bounds use the form of every low-rank cross matrix from Theorem 6.1. These are one-use code sizes with a parallel noiseless channel.
