# Almost maximal quantum zero-error capacity after an arbitrary delay

[Read the paper](delayed-zero-error-capacity.pdf) · [LaTeX source](src/main.tex) · [Prior work by result](PRIOR_ART.md) · [Checks and expected output](CHECKS.md)

## Abstract

For each prescribed delay $h$, Zixuan He constructed channels with arbitrarily large quantum zero-error capacity that cannot transmit a qubit perfectly in $h$ uses. A separate construction by He delays perfect qubit transmission with a qutrit input. Both allow a perfect classical bit in one use. We require that no block of at most $h$ uses can transmit even a classical bit perfectly. For every sufficiently large input dimension $d$ we obtain $\log_2 d-o(1)$ qubits per use, uniformly in $h$. The channel can be degradable with a real rational Choi matrix and output dimension bounded in terms of $d$ alone. A code based on partial fractions makes the initial delay a one-time cost. Two channels with zero classical zero-error capacity individually can jointly approach $2\log_2 d$ qubits per pair with the same delay on all mixed words. With one use of a fixed self-complementary helper on six inputs, a channel of zero classical zero-error capacity can achieve $\log_2 d-o(1)$ qubits per main use under the same delay condition. This last result is existential for general $h$, with a direct construction for $h=1$. We also prescribe which coalitions can transmit perfectly. In fixed dimensions over one computable ordered field, distinguishing zero capacity from almost maximal capacity has the degree of the halting problem.

## Main results

All channels are finite dimensional and memoryless. There is no shared resource unless a particular additional channel use is stated. $C_0$ and $Q_0$ are the classical and quantum rates with zero error. A positive ordinary capacity need not give a positive zero-error rate.

- **Arbitrary delay.** For every sufficiently large input dimension $d$ and every finite delay $h\ge1$, a channel can fail to send even one bit perfectly through $h$ uses and still satisfy
  $Q_0\ge\log_2 d-O(\log\log d/\log d)$.
  The constant is uniform in $h$. The channel can have a real rational Choi matrix, be degradable and lie arbitrarily close to an isometry. Its output dimension can be bounded in terms of $d$ alone.
- **Joint communication.** Two channels with $C_0=0$ individually can have a joint rate within $o(1)$ of $2\log_2d$ per pair, while all words of total length at most $h$ fail to transmit a perfect bit.
- **One helper use.** The same six-input, ten-output channel works in all instances. Its outputs to the receiver and environment agree. It can enable $m$ quantum levels with a $6m$-input partner in one joint use. With a different partner, a single use suffices for an entire block at a rate approaching $\log_2 d$. The two channels in this assertion have zero classical zero-error capacity separately.
- **Exact first lengths and coalitions.** A path of channels permits transmission by the full group, with every proper subset failing at every length. This gives prescribed first successful lengths, specified increasing families of successful coalitions, and examples with complementary channels.
- **Computation.** On one computably presented ordered field, every fixed-length coding test is decidable, but positivity of either rate on a specified sequence has the degree of the halting problem. The negative instances use transcendental parameters. Decidability for lists of rational matrices remains open here. The final theorem gives the exact Baire class and the separate complexity result for channels described by fast approximations.

### Earlier results on the delay

[Shirokov, (16)–(17)](https://arxiv.org/pdf/1407.8524v5#page=7) asked how high the rate can be if $h$ uses cannot send a perfect **qubit**. [Zixuan He, 10 December 2026, Theorem 1](https://doi.org/10.5281/zenodo.25029575) proved unboundedness for every $h$. On $2^{2k}$ inputs a perfect $k$-qubit code at $10h$ uses guarantees a rate of $k/(10h)$. [He, 13 December 2026, Theorem 1](https://doi.org/10.5281/zenodo.25146030) also obtained delayed perfect qubit transmission with input dimension three and Choi rank two.

Both constructions allow perfect **classical** transmission in one use. [Section 2](src/setup.tex) gives $2^k$ distinguishable messages for the first construction and two for the second. Here Theorem 1.1 forbids even two messages through $h$ uses and bounds the loss from $\log_2 d$ independently of $h$. The channel may vary with $h$ at fixed $d$. [The comparison by result](PRIOR_ART.md) also covers mixed channel words, the one-use helper and the decision problems.

### What is explicit

[The six-input matrix](checks/helper.json) contains 90 rational entries, and [the alternative fifteen-input matrix](checks/replication/D15.json) contains 675. [CHECKS.md](CHECKS.md) gives the row layout, the rank drop at 241, and an exact calculation of the numerical near miss.

**Theorem 1.3(ii) is existential for general delay.** The proof gives a terminating search by homogeneous elimination. It supplies no numerical degree bound for $P_h$ and gives no evaluated parameters $N,j$ for $h>1$. For $h=1$, §7.6 bypasses this search. In particular the [explicit 21-input channel](checks/h1.md) has a rate of at least $\tfrac12\log_2(16/3)$ qubits per main use with one helper. Its entire rational Kraus representation is available as [a sparse iterator](checks/h1.py). The concrete example and the growing-dimension assertion have different bounds.

## How the work was produced

AI researchers developed the constructions, proofs, manuscript and code in a collaborative research session. Separate readers in the same model family were given statements and construction data, without the draft proofs, to rederive the seed, rate, path, coalition, helper and decision arguments. A further reader rederived the three-letter obstruction, the combination of roles with fixed helper positions and the delay-one example. Independent programmers used raw rational inputs and specifications to write the [helper replication](checks/replication/report.md) and the [delay-one check](checks/h1.md). Full cited texts and close comparisons were reviewed. The work has not undergone formal verification or journal peer review.

The project owner reports two separate outside-model reviews of earlier material. Gemini 4 Neon read the earlier draft’s LaTeX files and `helper.py` in full and reported no flaw in the arguments for the five theorems in that draft, including the delay result and the six-input, ten-output helper. This was a mathematical check of those files. It did not assess priority or cover this revision.

Claude used separate code for the finite checks listed below and read the rank-one and prime-reduction arguments. The Claude report also describes an independent one-shot certificate for $T$ and $T^\perp$ over the complex numbers using the prime $1{,}000{,}003$. This does not check all powers. Neither outside review covers the §7.6 example. Outside code is not included.

## Claims and evidence

The statements use the hypotheses specified in the paper. The mathematical reviews are informal. For compactness the last column lists specific Claude checks. A dash means no specific outside check reported.

| Claim | Internal mathematical review | Reproducible finite checks | Outside model |
| --- | --- | --- | --- |
| Theorem 1.1 · arbitrary delay | Independent seed, recycling and dimension derivation | Resonance and shift identities | Partial fractions for $n=2,\ldots,11$ |
| Theorem 1.2 · two channels | Independent derivation of individual and mixed tests | Product signs and lattice moments | — |
| Theorem 1.3(i) · fixed helper | Bell compression and all-power argument rederived | Both exact matrices, 10,220 vanishing contractions | Six-input channel, ranks, both primes, larger modular frame |
| Theorem 1.3(ii) · one use for a stream | Independent three-letter elimination and fixed-helper role proof | Explicit $h=1$ example, all 676 Kraus maps. General $h$ by proof | — |
| Lemmas 2.1–2.5, including Corollary 2.4 | Rank-one tests, joins, channels, degradation and lifting | Projection identities and modular tests | Rank-one and reduction arguments read |
| Lemmas 3.1–3.3 and 4.1 | Independent derivation of the cycle, determinants and code | Eight transfer examples, all moments through 13 and 504 weighted compressions | Partial fractions through 11 |
| Theorem 5.1 · path | Independent derivation of transfers and missing-site test | $m=2$, $k=2,3,4$, with 1,120 lifts | — |
| Corollaries 6.1–6.4 and 7.1 | Independent proofs of lengths, complementary outputs and coalitions | Component identities only | — |
| Proposition 8.1 · curve | Valuations, density and exceptional set rederived | Sample valuation identities | — |
| Theorem 8.2 · ordered field | Independent sign algorithm and exact fixed-block argument | Proof only | — |
| Theorem 8.3 · approximation names | Independent upper bounds and continuous and effective reductions | Proof only | — |

## Reproduce

From this directory run the following commands in CPython 3.12 with NumPy. The tested versions were Python 3.12.10 and NumPy 2.4.6. Keep assertions enabled.

```sh
python -B checks/checks.py
python -B checks/path_checks.py
python -B checks/helper.py
python -B checks/frame15.py
python -B checks/replication/exact.py
python -B checks/h1.py
python -B checks/near_miss.py
python -B checks/replication/stress.py
```

All eight commands should exit successfully. [Full expected output](CHECKS.md) distinguishes exact checks from searches. The small numerical overlaps in the last command are expected.

Rebuild the manuscript with pdfLaTeX using the AMS classes, Latin Modern, mathtools, geometry, enumitem, booktabs, needspace, xcolor, microtype, hyperref and bookmark. The bibliography is in [references.tex](src/references.tex). From this directory run

```sh
cd src
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
```

The resulting file is `src/main.pdf`. The checked build has 24 pages and no unresolved references.
